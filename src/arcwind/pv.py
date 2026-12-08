"""Position-velocity diagrams: transverse cuts (:class:`PVDiagram`, across the
wind axis, the ones the fits use) and longitudinal slits (:class:`LongitudinalPV`,
along the axis, as in Louvet et al. 2018, Fig. A.3)."""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional

import numpy as np

__all__ = ["PVDiagram", "LongitudinalPV", "contour_levels", "stack_longitudinal",
           "longitudinal_ridge", "velocity_ranges"]


@dataclass
class PVDiagram:
    """A transverse PV diagram (cut perpendicular to the wind axis).

    Attributes
    ----------
    y0 : float
        Offset of the cut along the wind axis (arcsec).
    x : ndarray, shape (nx,)
        Position along the cut (arcsec, +X toward PA_w - 90).
    v : ndarray, shape (nv,)
        LSRK velocity of each channel (km/s).
    data : ndarray, shape (nv, nx)
        Intensity (``units``).
    rms : float
        Noise of this diagram, measured from noise channels processed like the
        data (same resampling, slit averaging and smoothing).
    width : float
        Width of the cut along Y (arcsec).
    units : str
    zc_au : float
        Height of the ring centered on the cut (au).
    excluded : ndarray of bool, shape (nv, nx), optional
        PV pixels not used by the trace (masks). Filled by
        :meth:`WindCube.pv` when ``with_mask=True``.

    Examples
    --------
    >>> pv = cube.pv(1.0)                                    # doctest: +SKIP
    >>> pv.data.shape, pv.rms                                # doctest: +SKIP
    ((86, 201), 0.97)
    >>> spec = pv.spectrum(0.3)          # spectrum at X = 0.3"   # doctest: +SKIP
    >>> pv.plot(contours=True)                               # doctest: +SKIP
    """
    y0: float
    x: np.ndarray
    v: np.ndarray
    data: np.ndarray
    rms: float
    width: float
    units: str = "mJy/beam"
    zc_au: float = np.nan
    excluded: Optional[np.ndarray] = None
    smoothing: tuple = field(default=(1, 1))

    @property
    def extent(self):
        """``imshow`` extent ``[x0, x1, v0, v1]``."""
        return [self.x[0], self.x[-1], self.v[0], self.v[-1]]

    @property
    def snr(self):
        """Data in units of the rms."""
        return self.data / self.rms

    def spectrum(self, x):
        """Spectrum at the position nearest to ``x`` (arcsec)."""
        return self.data[:, int(np.argmin(np.abs(self.x - x)))]

    def plot(self, ax=None, contours=True, show_mask=False, cmap="magma", **kw):
        """Show the diagram (see :func:`arcwind.plotting.plot_pv`)."""
        from .plotting import plot_pv
        return plot_pv(self, ax=ax, contours=contours, show_mask=show_mask, cmap=cmap, **kw)


def contour_levels(rms, vmax, start=5.0, step=5.0):
    """Contours from ``start`` x rms in steps of ``step`` x rms up to ``vmax``."""
    if not np.isfinite(vmax) or vmax < start * rms:
        return np.array([start * rms])
    return np.arange(start * rms, vmax + step * rms, step * rms)


def _robust_std(a):
    a = np.asarray(a, float)
    a = a[np.isfinite(a)]
    if a.size == 0:
        return np.nan
    return float(1.4826 * np.median(np.abs(a - np.median(a))))


@dataclass
class LongitudinalPV:
    """A longitudinal PV diagram: a slit along the wind axis at offset ``x0``
    across it (perpendicular to the disk), as in Louvet et al. (2018, Fig. A.3).

    Where a transverse cut shows one height of the wind, a longitudinal slit shows
    the velocity of the flow against height: the base of the wind, its
    acceleration, a counter-lobe at ``y < 0``, knots, and velocities affected by a
    foreground cloud. Made by :meth:`WindCube.longitudinal_pv`.

    Attributes
    ----------
    x0 : float
        Offset of the slit across the axis (arcsec, +X toward PA_w - 90).
    y : ndarray, shape (ny,)
        Position along the axis (arcsec, +Y toward the wind lobe).
    v : ndarray, shape (nv,)
        LSRK velocity of each channel (km/s).
    data : ndarray, shape (nv, ny)
        Mean intensity over the slit width (``units``); NaN in blank channels.
    rms : float
        Noise of this diagram, measured from the noise channels processed like the
        data (same resampling and averaging).
    width : float
        Width of the slit across the axis (arcsec).
    units : str
    noise : ndarray, shape (n_noise, ny), optional
        The noise channels, processed like the data; :meth:`rebin` and
        :func:`stack_longitudinal` use them to measure the rms of the result.

    Examples
    --------
    >>> lpv = cube.longitudinal_pv(0.1)              # slit 0.1" from the axis   # doctest: +SKIP
    >>> lpv.data.shape, lpv.rms                                                    # doctest: +SKIP
    ((86, 551), 1.1)
    >>> spec = lpv.spectrum(0.5)                     # spectrum at y = 0.5"      # doctest: +SKIP
    >>> lpv.plot(model=result)                                                     # doctest: +SKIP
    """
    x0: float
    y: np.ndarray
    v: np.ndarray
    data: np.ndarray
    rms: float
    width: float
    units: str = "mJy/beam"
    noise: Optional[np.ndarray] = None

    @property
    def extent(self):
        """``imshow`` extent ``[y0, y1, v0, v1]``."""
        return [self.y[0], self.y[-1], self.v[0], self.v[-1]]

    @property
    def snr(self):
        """Data in units of the rms."""
        return self.data / self.rms

    def spectrum(self, y, half=None):
        """Spectrum at height ``y``: the mean over ``|y' - y| <= half`` (default:
        the nearest sample)."""
        if half is None:
            return self.data[:, int(np.argmin(np.abs(self.y - y)))]
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            return np.nanmean(self.data[:, np.abs(self.y - y) <= half + 1e-9], axis=1)

    def rebin(self, dy):
        """Mean over bins of ``dy`` arcsec along the slit: a new LongitudinalPV,
        with the rms measured on the noise channels binned the same way."""
        import warnings
        edges = np.arange(self.y[0], self.y[-1] + 1e-9, dy)
        if len(edges) < 2:
            return self
        sel = [(self.y >= a) & (self.y < a + dy) for a in edges[:-1]]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            d = np.array([np.nanmean(self.data[:, m], axis=1) for m in sel]).T
            n = (np.array([np.nanmean(self.noise[:, m], axis=1) for m in sel]).T
                 if self.noise is not None else None)
        rms = _robust_std(n) if n is not None else self.rms / np.sqrt(
            dy / max(np.median(np.diff(self.y)), 1e-9))
        return LongitudinalPV(self.x0, edges[:-1] + 0.5 * dy, self.v, d, rms, self.width,
                              self.units, n)

    def plot(self, ax=None, **kw):
        """Show the diagram (see :func:`arcwind.plotting.plot_longitudinal`)."""
        from .plotting import plot_longitudinal
        return plot_longitudinal(self, ax=ax, **kw)


def stack_longitudinal(pvs):
    """Mean of several :class:`LongitudinalPV` on the same grid (e.g. the slits
    within some distance of the axis), with the rms measured on their noise
    channels averaged the same way. ``x0`` of the result is the mean offset."""
    pvs = list(pvs)
    if not pvs:
        raise ValueError("no slits to stack")
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        d = np.nanmean([p.data for p in pvs], axis=0)
        n = (np.nanmean([p.noise for p in pvs], axis=0)
             if all(p.noise is not None for p in pvs) else None)
    p0 = pvs[0]
    rms = (_robust_std(n) if n is not None
           else float(np.mean([p.rms for p in pvs])) / np.sqrt(len(pvs)))
    return LongitudinalPV(float(np.mean([p.x0 for p in pvs])), p0.y, p0.v, d, rms,
                          float(max(p.x0 for p in pvs) - min(p.x0 for p in pvs) + p0.width),
                          p0.units, n)


def _in_ranges(v, ranges):
    out = np.zeros(np.shape(v), bool)
    for lo, hi in (ranges or []):
        out |= (v >= min(lo, hi)) & (v <= max(lo, hi))
    return out


def longitudinal_ridge(lpv, v_range=None, exclude_kms=None, snr_min=4.0, y_min=0.0):
    """Velocity of the emission peak at each height of a longitudinal slit.

    Parameters
    ----------
    lpv : LongitudinalPV
        Usually a stack of the slits near the axis, binned along ``y``
        (:func:`stack_longitudinal`, :meth:`LongitudinalPV.rebin`).
    v_range : (float, float), optional
        Velocities searched (km/s); default: all.
    exclude_kms : list of (float, float), optional
        Velocity ranges left out (e.g. a foreground cloud, :func:`velocity_ranges`).
    snr_min : float
        Peaks below this S/N are dropped.
    y_min : float
        Only heights above this (arcsec).

    Returns
    -------
    ndarray, shape (n, 3)
        Columns ``y`` (arcsec), ``v_peak`` (km/s), ``snr``.
    """
    ok_v = np.ones(lpv.v.shape, bool) if v_range is None else \
        (lpv.v >= min(v_range)) & (lpv.v <= max(v_range))
    ok_v &= ~_in_ranges(lpv.v, exclude_kms)
    rows = []
    for j, y in enumerate(lpv.y):
        if y <= y_min:
            continue
        prof = np.where(ok_v, lpv.data[:, j], np.nan)
        if not np.any(np.isfinite(prof)):
            continue
        k = int(np.nanargmax(prof))
        q = prof[k] / lpv.rms
        if q >= snr_min:
            rows.append((y, lpv.v[k], q))
    return np.array(rows).reshape(-1, 3)


def velocity_ranges(v, flag, merge=0):
    """Contiguous velocity ranges ``[(v1, v2), ...]`` (channel edges) where the
    boolean ``flag`` is set; gaps of up to ``merge`` unflagged channels between two
    ranges are bridged."""
    v = np.asarray(v, float)
    flag = np.asarray(flag, bool).copy()
    if merge > 0:
        on = np.where(flag)[0]
        for a, b in zip(on[:-1], on[1:]):
            if 1 < b - a <= merge + 1:
                flag[a:b] = True
    dv = float(np.median(np.abs(np.diff(v)))) if v.size > 1 else 0.0
    out, k = [], 0
    while k < v.size:
        if flag[k]:
            j = k
            while j + 1 < v.size and flag[j + 1]:
                j += 1
            out.append((float(v[k] - 0.5 * dv), float(v[j] + 0.5 * dv)))
            k = j + 1
        else:
            k += 1
    return out
