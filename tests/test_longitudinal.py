"""Longitudinal PV diagrams (slits along the wind axis) on the synthetic cube."""
import numpy as np
import pytest

from arcwind import LongitudinalPV, longitudinal_ridge, stack_longitudinal
from arcwind.pv import velocity_ranges


@pytest.fixture(scope="module")
def fit(analysis):
    return analysis.fit("constant", radial="cone", n_boot=0, label="t-long")


def test_slit_is_the_mean_of_grid_columns(analysis):
    cube = analysis.cube
    lpv = cube.longitudinal_pv(0.2, width=0.1)
    sel = np.abs(cube.x - 0.2) <= 0.05 + 1e-9
    assert isinstance(lpv, LongitudinalPV)
    assert lpv.data.shape == (len(cube.v), len(cube.y)) and np.array_equal(lpv.y, cube.y)
    assert np.allclose(lpv.data, np.nanmean(cube.cube[:, :, sel], axis=2), equal_nan=True)
    assert lpv.rms > 0 and lpv.noise.shape[1] == len(cube.y)
    # default width: the beam across the axis
    assert cube.longitudinal_pv(0.0).width == pytest.approx(cube.beam_x)


def test_offsets_symmetric(analysis):
    xs = analysis.cube.longitudinal_offsets()
    assert np.isclose(xs[0], -xs[-1]) and np.any(np.isclose(xs, 0.0))
    assert np.all(np.diff(xs) < 0)                      # +X first, as in Louvet+2018


def test_stack_and_rebin_lower_the_noise(analysis):
    cube = analysis.cube
    one = cube.longitudinal_pv(0.0)
    st = stack_longitudinal([cube.longitudinal_pv(x) for x in (-0.2, 0.0, 0.2)])
    assert st.rms < one.rms
    rb = one.rebin(0.2)
    assert rb.rms < one.rms and len(rb.y) < len(one.y)


def test_model_branches_and_ridge(analysis, fit):
    y, v = fit.longitudinal_curve(0.0, y=[0.6, 0.9, 1.2])
    ok = np.isfinite(v[:, 0])
    assert ok.all() and np.all(v[ok, 0] >= v[ok, 1])
    # every crossing lies on the transverse model ring of its height
    for yy, (hi, lo) in zip(y, v):
        c = fit.curve(yy)
        near = c.valid & (np.abs(c.X) < 0.05)
        assert np.min(np.abs(c.v[near] - hi)) < 0.3 and np.min(np.abs(c.v[near] - lo)) < 0.3
    # the emission peak along the axis follows one branch of the model
    cube = analysis.cube
    st = stack_longitudinal([cube.longitudinal_pv(x) for x in (-0.1, 0.0, 0.1)]).rebin(0.15)
    _, vb = fit.longitudinal_curve(0.0, y=st.y[st.y > 0.4])
    win = (np.nanmin(vb) - 1.0, np.nanmax(vb) + 1.0)      # the wind's velocities, not the disk
    rg = longitudinal_ridge(st, v_range=win, snr_min=5, y_min=0.4)
    assert len(rg) >= 3
    _, vm = fit.longitudinal_curve(0.0, y=rg[:, 0])
    d = np.nanmin(np.abs(vm - rg[:, 1:2]), axis=1)
    assert np.nanmedian(d) < 1.0


def test_figures_and_ridge_file(analysis, fit, tmp_path):
    import os
    fig = analysis.plot_longitudinal_pv(fit, x_offsets=[0.3, 0.0, -0.3],
                                        save=str(tmp_path / "g.pdf"))
    assert os.path.exists(tmp_path / "g.pdf") and fig is not None
    fig = analysis.plot_longitudinal_stack(fit, x_max=0.2)
    assert fig.ridge.shape[1] == 3 and len(fig.x_offsets) >= 3
    path = analysis.config.outpath("longitudinal_ridge", "txt")
    assert os.path.exists(path) and os.path.exists(analysis.config.outpath("longitudinal_stack"))


def test_velocity_ranges_and_foreground(analysis):
    v = np.arange(10) * 0.5
    f = np.array([0, 1, 1, 0, 1, 0, 0, 0, 1, 1], bool)
    assert velocity_ranges(v, f) == [(0.25, 1.25), (1.75, 2.25), (3.75, 4.75)]
    assert velocity_ranges(v, f, merge=1) == [(0.25, 2.25), (3.75, 4.75)]
    assert isinstance(analysis.cube.foreground_ranges(), list)
