"""
13 -- Joint fit of two lines of the same wind (synthetic data; about a minute).

    python 13_joint_fit_two_lines.py

The script of the tutorial "Joint fits of two lines" (docs/tutorials/joint_fit.rst).
Two mock cubes of one wind, as if observed in CO 2-1 (0.12" beam) and CO 3-2
(a 0.22" beam, other channels and noise):

1. each line is fitted on its own;
2. both are fitted together, with one geometry and velocity field;
3. the tension test: do the lines trace the same wind?
4. a third cube whose disk center is misregistered by 0.04": the tension test
   flags it, and fitting the axis offset per dataset (``split``) absorbs it;
5. figures, written to out_13_joint/.
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from arcwind import WindAnalysis, joint_fit  # noqa: E402
from arcwind.mock import MockWind, make_mock_cube  # noqa: E402
from arcwind.plotting import plot_joint_rotation, plot_pv  # noqa: E402

OUT = "out_13_joint"
os.makedirs(OUT, exist_ok=True)

# ---------------------------------------------------------------- 1. two lines
wind = dict(theta_deg=25.0, vp=8.0, j=-40.0)          # one wind, seen in two lines
lines = {
    "2-1": MockWind(**wind, beam=(0.12, 0.10, 80.0), dv=0.35, rms_jy=1.0e-3,
                    restfreq_hz=230.538e9),
    "3-2": MockWind(**wind, beam=(0.22, 0.18, 80.0), dv=0.42, v0=-14.1, nchan=84,
                    rms_jy=1.5e-3, restfreq_hz=345.796e9),
}


def analysis(name, mock, center=None):
    """Make the cube of ``mock`` and its analysis; ``center`` overrides the disk
    center given to the configuration (arcsec east, north of the phase center)."""
    fits = f"mock_{name}.fits"
    make_mock_cube(fits, mock, n_wind=800_000, n_disk=1_000_000)
    opts = {"source.restfreq_hz": mock.restfreq_hz, "output.dir": f"{OUT}/{name}",
            "output.fig_format": "png", "fit.n_boot": 0, "output.verbose": False}
    if center is not None:
        opts["source.center_offset_arcsec"] = center
    return WindAnalysis(mock.config(fits, **opts))


was = {name: analysis(name, mock) for name, mock in lines.items()}

# the same cut in both lines
fig, axs = plt.subplots(1, 2, figsize=(9, 3.6), sharey=True)
for ax, name in zip(axs, was):
    plot_pv(was[name].pv(1.05), ax=ax, show_mask=True, xlim=(-2, 2), vlim=(-12, 12))
    ax.set_title(f"CO {name}, beam {lines[name].beam[0]:.2f}\"", fontsize="small")
fig.savefig(f"{OUT}/pv_both_lines.png", dpi=120, bbox_inches="tight")

# ------------------------------------------------------------ 2. separate fits
separate = {}
for name, wa in was.items():
    res = wa.fit("constant", radial="cone", n_boot=30)
    res.save(f"{OUT}/{name}/constant.json")
    separate[name] = res
    print(f"{name}:", res)

# --------------------------------------------------------------- 3. joint fit
jres = joint_fit([separate["2-1"], separate["3-2"]], labels=["2-1", "3-2"], n_boot=30)
print(jres.summary())
jres.save(f"{OUT}/joint.json")

truth = lines["2-1"].truth()
print(f"{'':10s} {'2-1':>16s} {'3-2':>16s} {'joint':>16s} {'true':>8s}")
for k in ("tan_theta", "R0_au", "Vz", "j"):
    row = [f"{r.params[k]:8.3f}+-{r.errors()[k]:<6.3f}" for r in separate.values()]
    row.append(f"{jres.params[k]:8.3f}+-{jres.errors()[k]:<6.3f}")
    print(f"{k:10s} " + " ".join(f"{s:>16s}" for s in row) + f" {truth[k]:8.3f}")

# ------------------------------------------------------------ 4. tension test
t = jres.tension()
print(f"tension: dchi2 = {t['dchi2']:.1f} for dk = {t['dk']}; dBIC = {t['dbic']:.1f}")
norot = joint_fit([separate["2-1"], separate["3-2"]], labels=["2-1", "3-2"],
                  fixed={"j": 0.0}, verbose=False)
print(f"no rotation: chi2 = {norot.chi2:.1f} vs {jres.chi2:.1f}; "
      f"dBIC = {norot.bic - jres.bic:.1f}")

# a 3-2 dataset whose disk center is wrong by 0.04" across the wind axis
# (e.g. a continuum center from another epoch): x = 0.04" along the cuts
p = np.radians(lines["3-2"].wind_pa_deg)
true_c = np.array(lines["3-2"].star_offset_arcsec)
shifted = tuple(true_c + 0.04 * np.array([-np.cos(p), np.sin(p)]))
wa_off = analysis("3-2-offset", lines["3-2"], center=shifted)
r_off = wa_off.fit("constant", radial="cone")
shared = joint_fit([separate["2-1"], r_off], labels=["2-1", "3-2 offset"], verbose=False)
split = joint_fit([separate["2-1"], r_off], labels=["2-1", "3-2 offset"],
                  split=("xoff_au",), verbose=False)
for lab, r in (("shared axis", shared), ("xoff_au per dataset", split)):
    tt = r.tension()
    print(f"{lab:20s} dchi2 = {tt['dchi2']:7.1f} for dk = {tt['dk']}, dBIC = {tt['dbic']:7.1f}, "
          f"theta = {r.theta_deg[0]:.2f} deg")
d_au = lines["3-2"].distance_pc
print(f"xoff_au: 2-1 {split.params['xoff_au[2-1]']:.1f}, 3-2 offset "
      f"{split.params['xoff_au[3-2 offset]']:.1f} au (difference expected: "
      f"{0.04 * d_au:.1f} au, sign set by the frame)")

# ---------------------------------------------------------------- 5. figures
for name in lines:
    r = jres.result_for(name)            # an ordinary FitResult for this line
    was[name].plot_cut(1.05, r, others=(separate[name],))
plot_joint_rotation(jres, save=f"{OUT}/joint_rotation.png")

# the parameters: each line alone, both together, and the truth
keys = [("theta", r"$\theta$ (deg)"), ("R0_au", r"$R_0$ (au)"), ("Vz", r"$V_z$ (km/s)"),
        ("j", r"$j$ (au km/s)")]
fits = [("2-1 alone", separate["2-1"]), ("3-2 alone", separate["3-2"]), ("joint", jres)]
fig, axs = plt.subplots(1, 4, figsize=(11, 2.6))
for ax, (k, lab) in zip(axs, keys):
    for i, (_name, r) in enumerate(fits):
        if k == "theta":
            v, e = r.theta_deg
        else:
            v, e = r.params[k], r.errors()[k]
        ax.errorbar(i, v, yerr=e, fmt="os"[i == 2], color=("tab:blue", "tab:purple", "tab:red")[i],
                    capsize=3)
    ax.axhline(truth["theta_deg" if k == "theta" else k], color="0.4", ls="--", lw=1,
               label="true")
    ax.set_xticks(range(3))
    ax.set_xticklabels([f[0] for f in fits], fontsize="x-small")
    ax.set_xlim(-0.5, 2.5)
    ax.set_title(lab, fontsize="small")
axs[0].legend(fontsize="x-small", loc="best")
fig.tight_layout()
fig.savefig(f"{OUT}/parameters.png", dpi=120)
