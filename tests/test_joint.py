"""Joint fits of several datasets (arcwind.joint)."""
import dataclasses

import matplotlib
matplotlib.use("Agg")
import numpy as np
import pytest


def _const(analysis):
    if "t-const" not in analysis.results:
        analysis.fit("constant", radial="cone", n_boot=0, label="t-const")
    return analysis.results["t-const"]


def _shifted(res, dx):
    """The traces of ``res`` moved by ``dx`` arcsec along the cuts (another
    'dataset' whose disk center differs by dx)."""
    return {y: dataclasses.replace(t, x=t.x + dx) for y, t in res.traces.items()}


def test_joint_of_identical_datasets_is_the_separate_fit(analysis):
    from arcwind import joint_fit
    r = _const(analysis)
    j = joint_fit([r, r], labels=["a", "b"], verbose=False, n_jobs=1)
    for k in r.free:
        assert j.params[k] == pytest.approx(r.params[k], rel=2e-3, abs=2e-3)
    assert j.chi2 == pytest.approx(2 * r.chi2, rel=1e-3)
    t = j.tension()
    assert t["dk"] == r.k
    assert abs(t["dchi2"]) < 1e-2 * r.chi2
    assert t["dbic"] < 0                 # same wind: the joint fit is preferred
    # per-dataset results are ordinary FitResults
    ra = j.result_for("a")
    assert ra.traces is not None and ra.geometry is r.geometry
    assert ra.label.endswith("-joint")
    assert ra.params["tan_theta"] == pytest.approx(j.params["tan_theta"])
    assert "a" in j.summary() and "tension" in j.summary()


def test_split_parameter_absorbs_an_offset(analysis):
    """A dataset shifted along the cuts: with xoff_au per dataset the joint fit
    finds the shift and no tension; with it shared there is tension."""
    from arcwind import JointDataset, joint_fit
    r = _const(analysis)
    dx = 0.05
    b = JointDataset(_shifted(r, dx), r.geometry, r.sig_x, label="b",
                     equal_cut_weight=r.settings.get("equal_cut_weight", False), result=r)
    split = joint_fit([r, b], labels=["a", "b"], split=("xoff_au",), verbose=False, n_jobs=1)
    d = r.geometry.distance_pc
    assert split.params["xoff_au[b]"] - split.params["xoff_au[a]"] == \
        pytest.approx(dx * d, abs=0.15 * dx * d)
    assert "xoff_au[b]" in split.labels and split.k == r.k + 1
    # the dataset's own value is used in its FitResult
    assert split.result_for("b").params["xoff_au"] == pytest.approx(split.params["xoff_au[b]"])
    b2 = JointDataset(_shifted(r, dx), r.geometry, r.sig_x, label="b",
                      equal_cut_weight=r.settings.get("equal_cut_weight", False))
    shared = joint_fit([r, b2], labels=["a", "b"], verbose=False, n_jobs=1, starts=[r])
    assert shared.chi2 > split.chi2 + 10


def test_bootstrap_save_load_and_rotation(analysis, tmp_path):
    from arcwind import JointFitResult, joint_fit, rotation_per_cut
    from arcwind.plotting import plot_joint_rotation
    r = _const(analysis)
    j = joint_fit([r, r], labels=["a", "b"], verbose=False, n_jobs=1, n_boot=4,
                  weights="equal")
    assert j.boot is not None and j.boot.shape[1] == j.k
    ra = j.result_for(1)
    assert ra.boot.shape == (len(j.boot), len(ra.names))
    P = j.profiles(np.linspace(50, 300, 20))
    assert np.all(P["j_lo"] <= P["j_hi"])
    path = j.save(str(tmp_path / "joint.json"))
    j2 = JointFitResult.load(path, separate=[r, r])
    assert np.allclose(j2.q, j.q) and j2.labels == j.labels
    assert j2.tension()["dchi2"] == pytest.approx(j.tension()["dchi2"])
    rot = rotation_per_cut(j2.result_for("b"))
    assert len(rot.y0) >= 3
    plot_joint_rotation(j2, save=str(tmp_path / "rot.png"))
    assert (tmp_path / "rot.png").exists()


def test_fixed_and_invalid_options(analysis):
    from arcwind import JointDataset, JointFitter, joint_fit
    r = _const(analysis)
    j = joint_fit([r, r], labels=["a", "b"], fixed={"j": 0.0}, verbose=False, n_jobs=1)
    assert "j" not in j.labels and j.result_for(0).params["j"] == 0.0
    d = JointDataset.from_result(r, label="a")
    with pytest.raises(ValueError):
        JointFitter(r.model, [d])                                   # one dataset
    with pytest.raises(ValueError):
        JointFitter(r.model, [d, JointDataset.from_result(r, label="a")])   # same labels
    with pytest.raises(ValueError):
        JointFitter(r.model, [d, JointDataset.from_result(r, label="b")], split=("nope",))
    with pytest.raises(ValueError):
        JointFitter(r.model, [d, JointDataset.from_result(r, label="b")], weights=[1.0])
