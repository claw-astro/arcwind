"""Parallel resampling refits: the same samples serially, with 'fork' (Linux,
macOS) and with 'spawn' (Windows), without a FITS cube."""
import multiprocessing as mp

import numpy as np
import pytest

from arcwind import ConicalWindModel, GlobalFitter, fitting
from arcwind.geometry import ViewGeometry
from arcwind.trace import Trace


def _fitter(n_jobs):
    g = ViewGeometry(inclination_deg=49.0, s=-1, distance_pc=137.5, vsys=1.9)
    m = ConicalWindModel("power-law", radial="cone")
    rng = np.random.default_rng(0)
    traces = {}
    for y in (0.45, 0.6, 0.75, 0.9, 1.05):
        c = m.curve(y, g)
        X, v = c.X[c.valid][::12], c.v[c.valid][::12]
        n = len(X)
        traces[y] = Trace(y0=y, x=X + rng.normal(0, 0.02, n), v=v + rng.normal(0, 0.1, n),
                          err=np.full(n, 0.1), side=np.where(np.arange(n) % 2, 1, -1),
                          snr=np.full(n, 10.0), fwhm=np.full(n, 1.0))
    return GlobalFitter(m, g, traces, sig_x=0.03, n_jobs=n_jobs, verbose=False, seed=3)


def _boot(n_jobs, n_boot=6):
    f = _fitter(n_jobs)
    res = f.fit()
    f.bootstrap(res, n_boot=n_boot)
    return res.boot


@pytest.mark.parametrize("method", ["fork", "spawn"])
def test_parallel_refits_match_serial(method, monkeypatch):
    if method not in mp.get_all_start_methods():
        pytest.skip(f"no '{method}' on this system")
    serial = _boot(1)
    monkeypatch.setattr(fitting, "START_METHOD", method)
    ran = []
    orig = fitting._parallel_map

    def spy(*a, **k):
        out = orig(*a, **k)          # raises if the parallel run fails
        ran.append(len(out))
        return out
    monkeypatch.setattr(fitting, "_parallel_map", spy)
    parallel = _boot(2)
    assert 6 in ran, "the refits did not run in parallel"
    assert parallel.shape == serial.shape
    assert np.allclose(parallel, serial)
