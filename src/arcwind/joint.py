"""
Joint fit of one wind to several datasets (lines, epochs, configurations).

Two lines of the same molecule (e.g. CO 2-1 and 3-2), or two observations of
one line, see the same wind if they come from the same gas. A joint fit
describes all of them with **one** geometry and velocity field. Each dataset keeps
its own traces, viewing geometry (Vsys, disk center, beam, inclination if
needed), position error and cut weights; the model curve of every cut is
evaluated with its own dataset's geometry, and the normalized orthogonal
distances (:func:`~arcwind.fitting.odr_distances`) of all points are minimized
together. Parameters listed in ``split`` get one value per dataset (for example
the axis offset ``xoff_au`` when the disk centers of two epochs are not tied to
the same frame); all others are shared.

The joint fit is also a test: if the datasets trace the same surface, the joint
chi2 is close to the sum of the separate chi2 values
(:meth:`JointFitResult.tension`).

Examples
--------
>>> from arcwind import joint_fit
>>> r21 = wa21.fit("broken-power-law")                       # doctest: +SKIP
>>> r32 = wa32.fit("broken-power-law")                       # doctest: +SKIP
>>> jres = joint_fit([r21, r32], labels=["2-1", "3-2"], n_boot=30)   # doctest: +SKIP
>>> print(jres.summary())                                    # doctest: +SKIP
>>> print(jres.tension())                                    # doctest: +SKIP
>>> wa32.plot_cuts(jres.result_for("3-2"), others=(r32,))    # doctest: +SKIP

:meth:`JointFitResult.result_for` returns an ordinary
:class:`~arcwind.FitResult` for one dataset (its traces and geometry, the joint
parameters, errors and bootstrap samples), so every figure, the derived
quantities and :func:`~arcwind.rotation_per_cut` work on it unchanged.
"""
from __future__ import annotations

import json
import warnings

import numpy as np
from scipy.optimize import least_squares

from .fitting import (FitResult, GlobalFitter, _jsonable, _parallel_map, _start_method,
                      _WORKER, odr_distances)
from .geometry import ViewGeometry
from .model import ConicalWindModel
from .trace import Trace

__all__ = ["JointDataset", "JointFitter", "JointFitResult", "joint_fit"]


class JointDataset:
    """One dataset of a joint fit.

    Parameters
    ----------
    traces : dict
        ``{y0: Trace}`` of the main lobe.
    geometry : ViewGeometry
        The viewing geometry of this dataset (its Vsys, center, inclination,
        distance).
    sig_x : float
        Position uncertainty of the trace points (arcsec), usually from this
        dataset's beam.
    label : str, optional
        Name used in tables and parameter labels (default ``"dataset <i>"``).
    counter_traces : dict, optional
        ``{y0: Trace}`` of the opposite lobe (two-lobe fits; see
        :class:`~arcwind.GlobalFitter`).
    equal_cut_weight : bool
        Weight the cuts of this dataset equally (as in a separate fit).
    result : FitResult, optional
        The separate fit of this dataset: a starting point of the joint fit and the
        reference of :meth:`JointFitResult.tension`.

    Examples
    --------
    >>> d = JointDataset.from_result(r32, label="3-2")       # doctest: +SKIP
    >>> d = JointDataset(traces, cube.geometry, sig_x=0.03, label="3-2")   # doctest: +SKIP
    """

    def __init__(self, traces, geometry, sig_x, label=None, counter_traces=None,
                 equal_cut_weight=True, result=None):
        self.traces = {float(k): v for k, v in sorted(traces.items())}
        self.counter_traces = {float(k): v for k, v in sorted((counter_traces or {}).items())}
        if not self.traces and not self.counter_traces:
            raise ValueError("a dataset needs traces")
        self.geometry = geometry
        self.sig_x = float(sig_x)
        self.label = label
        self.equal_cut_weight = bool(equal_cut_weight)
        self.result = result

    @classmethod
    def from_result(cls, result, label=None, traces=None, counter_traces=None):
        """A dataset with the traces, geometry, position error and cut weighting of
        a separate fit (``result``), which is kept as its reference.

        ``traces`` (and ``counter_traces``) replace the result's traces, e.g. to
        drop some cuts. ``result`` must be in the main lobe's frame."""
        if result.frame != "main":
            raise ValueError("use the result in the main lobe's frame (result.view('main'))")
        return cls(result.traces if traces is None else traces, result.geometry, result.sig_x,
                   label=label, equal_cut_weight=result.settings.get("equal_cut_weight", False),
                   counter_traces=result.other_traces if counter_traces is None else counter_traces,
                   result=result)

    @property
    def n(self):
        """Number of trace points."""
        return (sum(t.n for t in self.traces.values())
                + sum(t.n for t in self.counter_traces.values()))

    @property
    def n_cuts(self):
        return len(self.traces) + len(self.counter_traces)

    def __repr__(self):
        return (f"JointDataset({self.label!r}: {self.n_cuts} cuts, {self.n} points, "
                f"sig_x = {self.sig_x:.3f}\")")


class JointFitter:
    """Fits one :class:`ConicalWindModel` to several :class:`JointDataset` at once.

    Parameters
    ----------
    model : ConicalWindModel
        The model (velocity, radial-velocity and rotation laws, fixed parameters,
        bounds); not modified.
    datasets : list of JointDataset
    split : sequence of str
        Free parameters that get one value per dataset (e.g. ``("xoff_au",
        "xslope")``); the others are shared.
    weights : 'natural', 'equal' or sequence of float
        Weight of each dataset in the total chi2. ``'natural'``: every point
        counts the same (a dataset with more points weighs more). ``'equal'``:
        every dataset has the same total weight. A sequence multiplies the squared
        distances of each dataset.
    loss : str
        ``least_squares`` loss ('linear', 'soft_l1', ...); default: that of the
        first dataset's separate fit, else 'linear'.
    nphi, max_nfev : int
        Azimuths per model curve; evaluations per start.
    scale_errors_by_chi2 : bool
        Scale covariance errors by chi2_red when > 1.
    n_jobs : int
        Processes for the starts and bootstrap refits (-1: all cores, 1: serial).
    n_refine : int
        Starts refined to full tolerance after a coarse first pass.
    resample_tol : float
        Tolerance of the bootstrap refits.
    seed : int
    verbose : bool
    """

    def __init__(self, model, datasets, split=(), weights="natural", loss=None, nphi=181,
                 max_nfev=3000, scale_errors_by_chi2=True, n_jobs=-1, n_refine=3,
                 resample_tol=1e-6, seed=42, verbose=True):
        if len(datasets) < 2:
            raise ValueError("a joint fit needs at least two datasets")
        self.datasets = list(datasets)
        for i, d in enumerate(self.datasets):
            if d.label is None:
                d.label = f"dataset {i}"
        labs = [d.label for d in self.datasets]
        if len(set(labs)) != len(labs):
            raise ValueError(f"dataset labels must differ: {labs}")
        self.model = model.copy()
        self.names = list(self.model.names)
        self.split = list(split)
        for k in self.split:
            if k not in self.names:
                raise ValueError(f"split parameter {k!r} is not a parameter of {self.model!r}")
            if k in self.model.fixed:
                raise ValueError(f"split parameter {k!r} is fixed")
        if loss is None:
            r0 = self.datasets[0].result
            loss = (r0.settings.get("loss", "linear") if r0 is not None else "linear")
        self.loss = loss
        self.nphi = int(nphi)
        self.max_nfev = int(max_nfev)
        self.scale = bool(scale_errors_by_chi2)
        self.n_jobs = n_jobs
        self.n_refine = max(1, int(n_refine))
        self.resample_tol = float(resample_tol)
        self.seed = seed
        self.rng = np.random.default_rng(seed)
        self.verbose = verbose
        self.error_method = "bootstrap"
        self.fitters = [GlobalFitter(self.model, d.geometry, d.traces, d.sig_x, loss=loss,
                                     equal_cut_weight=d.equal_cut_weight, nphi=self.nphi,
                                     counter_traces=d.counter_traces or None, verbose=False,
                                     n_jobs=1)
                        for d in self.datasets]
        # dataset weights
        nn = np.array([d.n for d in self.datasets], float)
        if isinstance(weights, str):
            if weights == "natural":
                w = np.ones(len(nn))
            elif weights == "equal":
                w = nn.mean() / nn
            else:
                raise ValueError("weights must be 'natural', 'equal' or a sequence")
        else:
            w = np.asarray(weights, float)
            if w.shape != nn.shape or np.any(w <= 0):
                raise ValueError("one positive weight per dataset")
        self.weights = w
        self.weights_mode = weights if isinstance(weights, str) else "custom"
        # free-parameter layout: shared free parameters, then the split ones of
        # datasets 1, 2, ...
        self.free = np.array([k not in self.model.fixed for k in self.names])
        self.ix = {k: self.names.index(k) for k in self.split}
        lo = np.min([f.lo for f in self.fitters], axis=0)
        hi = np.max([f.hi for f in self.fitters], axis=0)
        self.lo_full, self.hi_full = lo, hi
        ext_lo = [lo[self.ix[k]] for _ in self.datasets[1:] for k in self.split]
        ext_hi = [hi[self.ix[k]] for _ in self.datasets[1:] for k in self.split]
        self.lo = np.r_[lo[self.free], ext_lo]
        self.hi = np.r_[hi[self.free], ext_hi]
        self.base = self.model.vector()
        for i, k in enumerate(self.names):
            if k in self.model.fixed:
                self.base[i] = self.model.fixed[k]

    # ------------------------------------------------------------ layout
    @property
    def labels(self):
        """Names of the joint free parameters (split ones as ``name[label]``)."""
        lab = [k if k not in self.split else f"{k}[{self.datasets[0].label}]"
               for k, f in zip(self.names, self.free) if f]
        for d in self.datasets[1:]:
            lab += [f"{k}[{d.label}]" for k in self.split]
        return lab

    def params_for(self, q, i):
        """Full model vector (``model.names`` order) of dataset ``i``."""
        p = self.base.copy()
        nf = int(self.free.sum())
        p[self.free] = q[:nf]
        if i > 0 and self.split:
            off = nf + (i - 1) * len(self.split)
            for j, k in enumerate(self.split):
                p[self.ix[k]] = q[off + j]
        return p

    def index_for(self, i):
        """For dataset ``i``: position in ``q`` of each free model parameter
        (``{name: index}``)."""
        out, nf = {}, int(self.free.sum())
        free_names = [k for k, f in zip(self.names, self.free) if f]
        for j, k in enumerate(free_names):
            out[k] = j
        if i > 0:
            off = nf + (i - 1) * len(self.split)
            for j, k in enumerate(self.split):
                out[k] = off + j
        return out

    def _amp_indices(self):
        """Positions in ``q`` of the velocity amplitude (one if shared)."""
        amp = self.model.law.amplitude
        return sorted({self.index_for(i)[amp] for i in range(len(self.datasets))})

    def q_from(self, values):
        """Joint free vector from ``{name: value}`` (missing names: the model's
        values; ``name[label]`` sets a split parameter of one dataset)."""
        p = self.base.copy()
        for i, k in enumerate(self.names):
            if k in values and k not in self.model.fixed:
                p[i] = values[k]
        q = list(p[self.free])
        for k in self.split:
            key = f"{k}[{self.datasets[0].label}]"
            if key in values:
                q[int(self.free[:self.ix[k]].sum())] = values[key]
        for d in self.datasets[1:]:
            for k in self.split:
                q.append(values.get(f"{k}[{d.label}]", p[self.ix[k]]))
        q = np.asarray(q, float)
        eps = 1e-6 * np.maximum(self.hi - self.lo, 1e-9)
        return np.clip(q, self.lo + eps, self.hi - eps)

    # --------------------------------------------------------- residuals
    def _resid(self, q, cuts=None):
        out = []
        for i, f in enumerate(self.fitters):
            ent = f.entries if cuts is None else [f.entries[c] for c in cuts[i]]
            out.append(np.sqrt(self.weights[i]) * f._resid(self.params_for(q, i), ent))
        return np.concatenate(out)

    def residuals(self, q):
        """Weighted distances of all points of all datasets."""
        return self._resid(q)

    def _lsq(self, q0, cuts, tol, nfev):
        eps = 1e-6 * np.maximum(self.hi - self.lo, 1e-9)
        q0 = np.clip(np.asarray(q0, float), self.lo + eps, self.hi - eps)
        try:
            return least_squares(lambda q: self._resid(q, cuts), q0, bounds=(self.lo, self.hi),
                                 loss=self.loss, x_scale="jac", ftol=tol, xtol=tol, gtol=tol,
                                 max_nfev=nfev)
        except ValueError:
            return None

    def _log(self, msg):
        if self.verbose:
            print(f"[joint] {msg}")

    def _nproc(self, n):
        import os
        k = self.n_jobs if self.n_jobs and self.n_jobs > 0 else (os.cpu_count() or 1)
        return max(1, min(k, n))

    def _map(self, method, arglist, progress=None):
        """``[self.<method>(*a) for a in arglist]``, in parallel when possible."""
        nproc = self._nproc(len(arglist))
        if nproc > 1 and not _WORKER and (_start_method() == "fork" or progress):
            try:
                done = _parallel_map(self, method, arglist, nproc, progress=progress)
                return [done[i] for i in range(len(arglist))]
            except Exception as e:
                self._log(f"parallel run failed ({type(e).__name__}: {e}); running serially")
        out = []
        for k, a in enumerate(arglist):
            out.append(getattr(self, method)(*a))
            if progress and (k + 1) % 10 == 0:
                self._log(f"{progress} {k + 1}/{len(arglist)}")
        return out

    # ------------------------------------------------------------ starts
    def _start_dicts(self, starts):
        """Starting values ``{name: value}`` from results, models or dicts."""
        g = self.datasets[0].geometry
        zc = np.concatenate([f.z_cuts for f in self.fitters])
        out = []
        for s in starts:
            if isinstance(s, dict):
                out.append(dict(s))
            else:                                # FitResult or ConicalWindModel
                out += self.model.starts(g, zc, 0.0, 0.0, previous=s)
        return out

    def _separate_starts(self):
        """The separate fits of the datasets (fitted here if not given)."""
        res = []
        for d in self.datasets:
            if d.result is not None:
                res.append(d.result)
            else:
                self._log(f"separate fit of {d.label} (starting point)")
                ff = GlobalFitter(self.model, d.geometry, d.traces, d.sig_x, loss=self.loss,
                                  equal_cut_weight=d.equal_cut_weight, nphi=self.nphi,
                                  counter_traces=d.counter_traces or None, verbose=False,
                                  n_jobs=self.n_jobs)
                r = ff.fit()
                d.result = r
                res.append(r)
        return res

    # --------------------------------------------------------------- fit
    def fit(self, starts=None, n_boot=0):
        """Fit the model to all datasets.

        Parameters
        ----------
        starts : list, optional
            Starting points: :class:`~arcwind.FitResult` or
            :class:`ConicalWindModel` (converted to this model's velocity law, as
            ``start_from`` in :meth:`GlobalFitter.fit`) or ``{name: value}``.
            Default: the separate fit of every dataset (``JointDataset.result``;
            fitted here if missing). To these are added their mean and, if ``j``
            is free, copies without rotation (j = 0).
        n_boot : int
            Bootstrap resamplings (cuts drawn with replacement within each
            dataset); 0: covariance errors only.

        Returns
        -------
        JointFitResult
        """
        dicts = self._start_dicts(starts if starts is not None else self._separate_starts())
        qs = [self.q_from(s) for s in dicts]
        if len(qs) > 1:
            qs.append(np.mean(qs, axis=0))
        if "j" in self.names and "j" not in self.model.fixed:
            for s in dicts:
                s0 = dict(s, j=0.0)
                if "qj" in self.names and "qj" not in self.model.fixed:
                    s0["qj"] = 0.0
                qs.append(self.q_from(s0))
        npts = sum(d.n for d in self.datasets)
        self._log(f"{self.model!r}: {len(self.datasets)} datasets ("
                  + ", ".join(f"{d.label}: {d.n_cuts} cuts, {d.n} points" for d in self.datasets)
                  + f"), {npts} points, {len(self.lo)} free parameters"
                  + (f" ({', '.join(self.split)} per dataset)" if self.split else "")
                  + f", {len(qs)} starts")
        if len(qs) > 1:
            coarse = self._map("_lsq", [(q, None, 1e-5, min(600, self.max_nfev)) for q in qs])
            coarse = sorted([r for r in coarse if r is not None], key=lambda r: r.cost)
            qs = [r.x for r in coarse[:self.n_refine]]
        fine = self._map("_lsq", [(q, None, 1e-8, self.max_nfev) for q in qs])
        best = None
        for r in fine:
            if r is not None and (best is None or r.cost < best.cost):
                best = r
        if best is None:
            raise RuntimeError("the optimizer failed for every starting point")
        res = self._result(best)
        self._log(f"chi2 = {res.chi2:.1f} for {res.n} points (chi2_red = {res.chi2r:.2f})")
        if n_boot:
            self.bootstrap(res, n_boot)
        return res

    def _result(self, best):
        q = best.x
        r = self._resid(q)
        n, k = len(r), len(q)
        chi2 = float(np.sum(r ** 2))
        chi2r = chi2 / max(n - k, 1)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            cov = np.linalg.pinv(best.jac.T @ best.jac)
        if self.scale and chi2r > 1:
            cov = cov * chi2r
        err = np.sqrt(np.clip(np.diag(cov), 0, None))
        # Vsys uncertainty on the velocity amplitude (the best-determined Vsys)
        amp = self.model.law.amplitude
        ev = [d.geometry.vsys_err / d.geometry.cosi for d in self.datasets
              if not d.geometry.edge_on]
        if ev and amp not in self.model.fixed:
            for j in self._amp_indices():
                err[j] = np.hypot(err[j], min(ev))
        per = []
        for i, f in enumerate(self.fitters):
            p = self.params_for(q, i)
            rr = f._resid(p, f.entries)
            pc, pcc = {}, {}
            for gi, y0, tr in f.entries:
                dd = odr_distances(f._curve(gi, y0, p), tr, f.sig_x)
                (pc if gi == 0 else pcc)[y0] = float(np.mean(dd ** 2)) if dd is not None else np.nan
            per.append(dict(label=self.datasets[i].label, chi2=float(np.sum(rr ** 2)),
                            n=len(rr), per_cut_d2=pc, other_per_cut_d2=pcc))
        m = self.model.copy()
        p0 = self.params_for(q, 0)
        m.set(**{kk: v for kk, v in zip(self.names, p0) if kk not in m.fixed})
        settings = dict(loss=self.loss, weights=self.weights.tolist(), lo=self.lo.tolist(),
                        hi=self.hi.tolist(),
                        weights_mode=self.weights_mode, nphi=self.nphi,
                        error_method=self.error_method)
        return JointFitResult(model=m, datasets=self.datasets, split=self.split, q=q, err=err,
                              cov=cov, labels=self.labels, chi2=chi2, chi2r=chi2r, n=n,
                              per_dataset=per, settings=settings)

    def bootstrap(self, result, n_boot):
        """Refit ``n_boot`` times to cuts resampled (with replacement) within each
        dataset, starting from the best fit; fills ``result.boot`` in place."""
        if any(len(f.entries) < 3 for f in self.fitters):
            self._log("resampling needs >= 3 cuts per dataset; skipped")
            return result
        samples = [[self.rng.integers(0, len(f.entries), len(f.entries)) for f in self.fitters]
                   for _ in range(int(n_boot))]
        out = self._map("_refit", [(result.q, s) for s in samples], progress="bootstrap")
        bs = np.array([r for r in out if r is not None])
        amp = self.model.law.amplitude
        ev = [d.geometry.vsys_err / d.geometry.cosi for d in self.datasets
              if not d.geometry.edge_on]
        if len(bs) and ev and amp not in self.model.fixed:
            for j in self._amp_indices():
                bs[:, j] += self.rng.normal(0, min(ev), len(bs))
        result.boot = bs
        self._log(f"bootstrap: {len(bs)} of {n_boot} refits converged")
        return result

    def _refit(self, q, cuts):
        r = self._lsq(q, cuts, self.resample_tol, 800)
        return None if r is None else r.x


class JointFitResult:
    """Result of a joint fit.

    Attributes
    ----------
    model : ConicalWindModel
        The model at the best-fit values of the first dataset (all parameters but
        the split ones are shared).
    datasets : list of JointDataset
    split : list of str
        Parameters fitted per dataset.
    labels : list of str
        Names of the free parameters, in ``q`` order (split ones as ``name[label]``).
    q, err : ndarray
        Best-fit free parameters and their covariance errors.
    cov : ndarray
        Covariance matrix of ``q``.
    boot : ndarray or None
        Bootstrap samples of ``q``, shape (n_boot, k).
    chi2, chi2r, n : float, float, int
        Weighted chi2 of all points, per degree of freedom, number of points.
    per_dataset : list of dict
        For each dataset: ``label, chi2, n, per_cut_d2`` (chi2 without the dataset
        weight).
    settings : dict
    """

    def __init__(self, model, datasets, split, q, err, cov, labels, chi2, chi2r, n,
                 per_dataset, settings, boot=None):
        self.model = model
        self.datasets = list(datasets)
        self.split = list(split)
        self.q = np.asarray(q, float)
        self.err = np.asarray(err, float)
        self.cov = None if cov is None else np.asarray(cov, float)
        self.labels = list(labels)
        self.chi2 = float(chi2)
        self.chi2r = float(chi2r)
        self.n = int(n)
        self.per_dataset = per_dataset
        self.settings = dict(settings)
        self.boot = boot

    # ------------------------------------------------------------ values
    @property
    def k(self):
        """Number of free parameters."""
        return len(self.q)

    @property
    def bic(self):
        return self.chi2 + self.k * np.log(max(self.n, 1))

    @property
    def params(self):
        """Best-fit free parameters ``{label: value}``."""
        return dict(zip(self.labels, self.q.tolist()))

    @property
    def boot_err(self):
        if self.boot is None or not len(self.boot):
            return None
        return dict(zip(self.labels, np.std(self.boot, axis=0).tolist()))

    def errors(self, kind="max"):
        """Uncertainties ``{label: err}``: 'cov', 'boot' or 'max' (the larger)."""
        ce = dict(zip(self.labels, self.err.tolist()))
        be = self.boot_err
        if kind == "cov" or be is None:
            return ce
        if kind == "boot":
            return be
        return {k: max(ce[k], be[k]) for k in self.labels}

    @property
    def theta_deg(self):
        """Cone half-opening angle and its uncertainty (deg)."""
        T = self.params["tan_theta"]
        e = self.errors()["tan_theta"]
        return float(np.degrees(np.arctan(T))), float(np.degrees(e / (1 + T ** 2)))

    def draws(self, n=400, seed=42):
        """Samples of ``q`` (n, k): the bootstrap if available, else draws from the
        covariance matrix, kept within the parameter bounds."""
        if self.boot is not None and len(self.boot):
            return np.asarray(self.boot)
        rng = np.random.default_rng(seed)
        cov = self.cov if self.cov is not None else np.diag(self.err ** 2)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            D = rng.multivariate_normal(self.q, cov, n)
        lo, hi = self.settings.get("lo"), self.settings.get("hi")
        if lo is not None and hi is not None:
            D = np.clip(D, lo, hi)
        return D

    def profiles(self, z, which=0, band=(16, 84)):
        """Model quantities along the flow for one dataset (``which``: index or
        label; only split parameters differ), with ``<name>_lo`` / ``<name>_hi``
        percentiles over :meth:`draws` (see :meth:`FitResult.profiles`)."""
        i = self._index(which)
        z = np.asarray(z, float)
        m = self.model.copy()
        names = list(m.names)
        m.set(**{k: v for k, v in zip(names, self.vector_for(i)) if k not in m.fixed})
        best = m.profiles(z)
        D = m.profiles(z, np.array([self.vector_for(i, q) for q in self.draws()]))
        out = dict(best)
        for k, v in D.items():
            if k == "z":
                continue
            lo, hi = np.nanpercentile(v, band, axis=0)
            out[k + "_lo"], out[k + "_hi"] = lo, hi
        return out

    def _index(self, which):
        if isinstance(which, (int, np.integer)):
            return int(which)
        labs = [d.label for d in self.datasets]
        if which not in labs:
            raise KeyError(f"no dataset {which!r}; datasets: {labs}")
        return labs.index(which)

    def _layout(self, i):
        """(full parameter vector of dataset i from q, {name: q index})."""
        names = list(self.model.names)
        free = [k not in self.model.fixed for k in names]
        nf = sum(free)
        idx, j = {}, 0
        for k, f in zip(names, free):
            if f:
                idx[k] = j
                j += 1
        if i > 0:
            off = nf + (i - 1) * len(self.split)
            for jj, k in enumerate(self.split):
                idx[k] = off + jj
        return names, idx

    def vector_for(self, i, q=None):
        """Full model vector of dataset ``i`` (index or label) for joint free
        vector ``q`` (default: the best fit)."""
        i = self._index(i)
        q = self.q if q is None else np.asarray(q, float)
        names, idx = self._layout(i)
        p = self.model.vector()
        for kk, v in self.model.fixed.items():
            p[names.index(kk)] = v
        for kk, j in idx.items():
            p[names.index(kk)] = q[j]
        return p

    def result_for(self, which):
        """This fit as an ordinary :class:`~arcwind.FitResult` for one dataset.

        The result has the dataset's traces, geometry and position error, the
        joint parameters (with this dataset's split parameters), their errors,
        covariance and bootstrap samples. Its ``chi2`` is this dataset's share;
        ``chi2r`` that of the joint fit. Use it for figures
        (``wa.plot_cuts(jres.result_for("3-2"))``), derived quantities and
        :func:`~arcwind.rotation_per_cut`.

        Parameters
        ----------
        which : int or str
            Dataset index or label.
        """
        i = self._index(which)
        d = self.datasets[i]
        names, idx = self._layout(i)
        m = self.model.copy()
        p = self.vector_for(i)
        m.set(**{k: v for k, v in zip(names, p) if k not in m.fixed})
        err = {k: (float(self.err[idx[k]]) if k in idx else 0.0) for k in names}
        free = [k for k in names if k in idx]
        sel = [idx[k] for k in free]
        cov = None if self.cov is None else self.cov[np.ix_(sel, sel)]
        boot = None
        if self.boot is not None and len(self.boot):
            boot = np.array([self.vector_for(i, b) for b in self.boot])
        pd = self.per_dataset[i]
        st = dict(loss=self.settings.get("loss"), equal_cut_weight=d.equal_cut_weight,
                  error_method="bootstrap", nphi=self.settings.get("nphi", 181),
                  joint=[x.label for x in self.datasets], joint_split=self.split)
        lab = (d.result.label if d.result is not None else m.law.name) + "-joint"
        return FitResult(model=m, geometry=d.geometry, err=err, free=free, chi2=pd["chi2"],
                         chi2r=self.chi2r, n=pd["n"], cov=cov, boot=boot, traces=d.traces,
                         sig_x=d.sig_x, per_cut_d2=pd["per_cut_d2"],
                         other_traces=d.counter_traces,
                         other_per_cut_d2=pd.get("other_per_cut_d2", {}), settings=st,
                         label=lab)

    # ----------------------------------------------------------- tension
    def tension(self, separate=None):
        """Compare the joint fit with separate fits of the datasets.

        If all datasets trace the same wind, the joint fit costs little:
        ``dchi2 = chi2_joint - sum(chi2_separate)`` is small compared with the
        number of parameters the separate fits have in addition, ``dk``. The
        separate chi2 values are evaluated on the same traces, cut weights and
        position errors as the joint fit (without the dataset weights).

        Parameters
        ----------
        separate : list of FitResult, optional
            One separate fit per dataset (default: ``JointDataset.result``).

        Returns
        -------
        dict
            ``chi2_joint`` (sum over datasets, without dataset weights),
            ``chi2_separate`` (list), ``dchi2``, ``k_joint``, ``k_separate``, ``dk``,
            ``n``, ``dbic`` (BIC joint - BIC separate; < 0 favors the joint fit)
            and ``per_dataset`` (``label, chi2_joint, chi2_separate``).

        Notes
        -----
        Trace points are about two per beam, so chi2 differences are overestimated
        by about that factor (as in :meth:`FitResult.summary`).
        """
        sep = separate if separate is not None else [d.result for d in self.datasets]
        if any(s is None for s in sep):
            raise ValueError("a separate fit is needed for every dataset")
        rows, cs = [], []
        for d, s, pd in zip(self.datasets, sep, self.per_dataset):
            c = s.chi2_on(d.traces, equal_cut_weight=d.equal_cut_weight,
                          other_traces=d.counter_traces or None)
            cs.append(c)
            rows.append(dict(label=d.label, chi2_joint=pd["chi2"], chi2_separate=c))
        cj = float(sum(pd["chi2"] for pd in self.per_dataset))
        n = int(sum(pd["n"] for pd in self.per_dataset))
        ks = int(sum(s.k for s in sep))
        bj = cj + self.k * np.log(n)
        bs = sum(cs) + ks * np.log(n)
        return dict(chi2_joint=cj, chi2_separate=cs, dchi2=cj - sum(cs), k_joint=self.k,
                    k_separate=ks, dk=ks - self.k, n=n, dbic=float(bj - bs), per_dataset=rows)

    # ------------------------------------------------------------ report
    def summary(self):
        """Text summary: parameters, per-dataset chi2 and per-cut fit quality."""
        e, be = dict(zip(self.labels, self.err)), self.boot_err
        w = self.settings.get("weights")
        L = [f"# joint fit: {self.model!r}; {len(self.datasets)} datasets, "
             f"weights {self.settings.get('weights_mode')}"
             + (f" {np.round(w, 3).tolist()}" if self.settings.get("weights_mode") != "natural"
                else ""),
             f"# {self.n} points; chi2 = {self.chi2:.1f}, chi2_red = {self.chi2r:.2f}, "
             f"BIC = {self.bic:.1f} (k = {self.k}); loss {self.settings.get('loss')}"]
        if self.split:
            L.append(f"# per dataset: {', '.join(self.split)}; all other parameters shared")
        for d, pd in zip(self.datasets, self.per_dataset):
            g = d.geometry
            L.append(f"#   {d.label}: {d.n_cuts} cuts, {pd['n']} points, chi2 = {pd['chi2']:.1f}; "
                     f"i = {g.inclination_deg:.1f} deg, Vsys = {g.vsys:.3f} km/s, "
                     f"sig_x = {d.sig_x:.3f}\"")
        for k in self.model.names:
            if k in self.model.fixed:
                L.append(f"{k:16s} = {self.model.fixed[k]:10.4g}   (fixed)")
        for k, v in zip(self.labels, self.q):
            s = f"{k:16s} = {v:10.4g}   cov +/-{e[k]:.3g}"
            if be is not None:
                s += f"   boot +/-{be[k]:.3g}"
            L.append(s)
        th, eth = self.theta_deg
        L.append(f"theta            = {th:.2f} +/- {eth:.2f} deg")
        for d, pd in zip(self.datasets, self.per_dataset):
            L.append(f"# <d^2> per cut, {d.label}: " + " ".join(
                f"{y:.2f}:{v:.2f}" for y, v in sorted(pd["per_cut_d2"].items())))
        if all(d.result is not None for d in self.datasets):
            t = self.tension()
            L.append(f"# tension: chi2_joint - sum(chi2_separate) = {t['dchi2']:.1f} for "
                     f"{t['dk']} fewer parameters; dBIC (joint - separate) = {t['dbic']:.1f}")
        L.append("NB: trace points are ~2 per beam (trace.dx_arcsec): chi2/BIC differences "
                 "are overestimated by about that factor.")
        return "\n".join(L)

    def table(self, fmt="text", kind="max"):
        """Parameter table: 'text', 'markdown' or 'latex' rows."""
        err = self.errors(kind)
        rows = [(k, f"{v:.4g}", f"{err[k]:.3g}") for k, v in zip(self.labels, self.q)]
        rows += [(k, f"{v:.4g}", "fixed") for k, v in self.model.fixed.items()]
        if fmt == "markdown":
            return "\n".join(["| parameter | value | error |", "|---|---|---|"] +
                             [f"| {a} | {b} | {c} |" for a, b, c in rows])
        if fmt == "latex":
            return "\n".join(f"{a.replace('_', chr(92) + '_')} & {b} & {c} \\\\"
                             for a, b, c in rows)
        return "\n".join(f"{a:16s} {b:>12s} {c:>10s}" for a, b, c in rows)

    def __repr__(self):
        th, eth = self.theta_deg
        return (f"JointFitResult({self.model.law.name}, "
                f"{'+'.join(d.label for d in self.datasets)}: theta={th:.1f}+/-{eth:.1f} deg, "
                f"chi2_red={self.chi2r:.2f}, n={self.n}, "
                f"boot={0 if self.boot is None else len(self.boot)})")

    # --------------------------------------------------------------- I/O
    def to_dict(self):
        m = self.model

        def trs(t):
            return {f"{y:.4f}": {k: np.asarray(getattr(tr, k)).tolist() for k in Trace.FIELDS}
                    for y, tr in t.items()}
        ds = [dict(label=d.label, geometry=d.geometry.as_dict(), sig_x=d.sig_x,
                   equal_cut_weight=d.equal_cut_weight, traces=trs(d.traces),
                   counter_traces=trs(d.counter_traces)) for d in self.datasets]
        return dict(format="arcwind.JointFitResult/1",
                    model=dict(velocity_law=m.law.name, radial=m.radial, rotation=m.rotation,
                               zref_au=m.zref_au, bpl_delta=m.law.delta, values=m.values,
                               fixed=m.fixed, bounds=m.bounds),
                    datasets=ds, split=self.split, labels=self.labels, q=self.q, err=self.err,
                    cov=self.cov, boot=self.boot, chi2=self.chi2, chi2r=self.chi2r, n=self.n,
                    bic=self.bic, per_dataset=[dict(p, per_cut_d2={f"{k:.4f}": v for k, v in
                                                                   p["per_cut_d2"].items()},
                                                    other_per_cut_d2={f"{k:.4f}": v for k, v in
                                                                      p.get("other_per_cut_d2", {}).items()})
                                               for p in self.per_dataset],
                    settings=self.settings)

    def save(self, path):
        """Write the result, with the traces of every dataset, to JSON. The
        separate fits (``JointDataset.result``) are not stored; pass them to
        :meth:`tension` after :meth:`load`."""
        with open(path, "w") as fh:
            json.dump(_jsonable(self.to_dict()), fh, indent=1)
        return path

    @classmethod
    def load(cls, path, separate=None):
        """Read a result written by :meth:`save`; ``separate`` (one FitResult per
        dataset) restores ``JointDataset.result``."""
        with open(path) as fh:
            d = json.load(fh)
        md = d["model"]
        m = ConicalWindModel(md["velocity_law"], radial=md["radial"], rotation=md["rotation"],
                             zref_au=md["zref_au"], bpl_delta=md["bpl_delta"])
        m.set(**md["values"])
        m.fixed = {k: float(v) for k, v in md["fixed"].items()}
        m.bounds = {k: tuple(v) for k, v in md["bounds"].items()}

        def trs(t):
            return {float(y): Trace(float(y), *(np.asarray(v[k], int if k == "side" else float)
                                                for k in Trace.FIELDS if k in v))
                    for y, v in (t or {}).items()}
        ds = []
        for i, x in enumerate(d["datasets"]):
            ds.append(JointDataset(trs(x["traces"]), ViewGeometry(**x["geometry"]), x["sig_x"],
                                   label=x["label"], counter_traces=trs(x.get("counter_traces")),
                                   equal_cut_weight=x["equal_cut_weight"],
                                   result=None if separate is None else separate[i]))
        per = [dict(p, per_cut_d2={float(k): v for k, v in p["per_cut_d2"].items()},
                    other_per_cut_d2={float(k): v for k, v in
                                      (p.get("other_per_cut_d2") or {}).items()})
               for p in d["per_dataset"]]
        return cls(model=m, datasets=ds, split=d["split"], q=d["q"], err=d["err"],
                   cov=None if d.get("cov") is None else np.asarray(d["cov"], float),
                   labels=d["labels"], chi2=d["chi2"], chi2r=d["chi2r"], n=d["n"],
                   per_dataset=per, settings=d["settings"],
                   boot=None if d.get("boot") is None else np.asarray(d["boot"], float))


def joint_fit(results, labels=None, model=None, fixed=None, split=(), weights="natural",
              n_boot=0, starts=None, **fitter_options):
    """Fit one wind jointly to several datasets, from their separate fits.

    Each separate fit (:class:`~arcwind.FitResult`) supplies its dataset's traces,
    geometry, position error and cut weighting (:meth:`JointDataset.from_result`)
    and is a starting point and the reference of :meth:`JointFitResult.tension`.

    Parameters
    ----------
    results : list of FitResult or JointDataset
        One per dataset.
    labels : list of str, optional
        Dataset names (default: ``"dataset 0"``, ...).
    model : ConicalWindModel, optional
        The joint model (default: the first result's model, with its fixed
        parameters). Its velocity law may differ from those of the separate fits.
    fixed : dict, optional
        Parameters to fix in the joint model (e.g. ``{"j": 0, "qj": 0}``).
    split : sequence of str
        Parameters fitted per dataset (e.g. ``("xoff_au", "xslope")``).
    weights : 'natural', 'equal' or sequence
        See :class:`JointFitter`.
    n_boot : int
        Bootstrap resamplings.
    starts : list, optional
        Starting points (see :meth:`JointFitter.fit`).
    **fitter_options
        Passed to :class:`JointFitter` (``loss``, ``n_jobs``, ``verbose``, ...).

    Returns
    -------
    JointFitResult

    Examples
    --------
    >>> jres = joint_fit([r21, r32], labels=["2-1", "3-2"], n_boot=30)   # doctest: +SKIP
    >>> norot = joint_fit([r21, r32], labels=["2-1", "3-2"],
    ...                   fixed={"j": 0.0, "qj": 0.0})                 # doctest: +SKIP
    >>> axis = joint_fit([r21, r32], labels=["2-1", "3-2"],
    ...                  split=("xoff_au", "xslope"))                  # doctest: +SKIP
    """
    labels = labels or [None] * len(results)
    if len(labels) != len(results):
        raise ValueError("one label per dataset")
    ds = []
    for r, lab in zip(results, labels):
        if isinstance(r, JointDataset):
            if lab is not None:
                r.label = lab
            ds.append(r)
        else:
            ds.append(JointDataset.from_result(r, label=lab))
    if model is None:
        src = next((d.result for d in ds if d.result is not None), None)
        if src is None:
            raise ValueError("give a model (no separate fit to take it from)")
        model = src.model.copy()
    else:
        model = model.copy()
    for k, v in (fixed or {}).items():
        model.fix(**{k: v})
    jf = JointFitter(model, ds, split=split, weights=weights, **fitter_options)
    return jf.fit(starts=starts, n_boot=n_boot)
