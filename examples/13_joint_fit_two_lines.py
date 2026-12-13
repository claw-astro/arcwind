"""
13 -- Joint fit of two lines of the same wind (synthetic data; under a minute).

    python 13_joint_fit_two_lines.py

Two mock cubes of one wind, as if observed in CO 2-1 (0.12" beam) and CO 3-2
(a coarser 0.20" beam, other channels and noise). Each is fitted on its own,
then both together with one geometry and velocity field; the joint fit is
compared with the separate ones (tension test) and with the truth, and drawn.
"""
import numpy as np

from arcwind import WindAnalysis, joint_fit
from arcwind.mock import MockWind, make_mock_cube
from arcwind.plotting import plot_joint_rotation

OUT = "out_13_joint"

# 1. the same wind in two lines, with different beams, channels and noise
wind = dict(theta_deg=25.0, vp=8.0, j=-40.0)
lines = {
    "2-1": MockWind(**wind, beam=(0.12, 0.10, 80.0), dv=0.35, rms_jy=1.0e-3,
                    restfreq_hz=230.538e9),
    "3-2": MockWind(**wind, beam=(0.20, 0.17, 80.0), dv=0.42, v0=-14.1, nchan=84,
                    rms_jy=1.5e-3, restfreq_hz=345.796e9),
}

# 2. separate fits (each line on its own)
was, separate = {}, {}
for name, mock in lines.items():
    fits = f"mock_{name}.fits"
    make_mock_cube(fits, mock, n_wind=800_000, n_disk=1_000_000)
    cfg = mock.config(fits, **{"source.restfreq_hz": mock.restfreq_hz,
                               "output.dir": f"{OUT}/{name}", "fit.n_boot": 0,
                               "output.verbose": False})
    wa = WindAnalysis(cfg)
    res = wa.fit("constant", radial="cone")
    res.save(f"{OUT}/{name}/constant.json")
    was[name], separate[name] = wa, res
    print(f"{name}: theta = {res.theta_deg[0]:.2f} +- {res.theta_deg[1]:.2f} deg, "
          f"Vz = {res.params['Vz']:.2f}, j = {res.params['j']:.1f}")

# 3. the joint fit: one cone and velocity field for both lines. Each line keeps
#    its traces, Vsys, disk center, beam (position error) and cut weights.
jres = joint_fit([separate["2-1"], separate["3-2"]], labels=["2-1", "3-2"], n_boot=20)
print(jres.summary())
jres.save(f"{OUT}/joint.json")

# 4. do the lines trace the same wind? chi2 of the joint fit vs the two separate
#    fits, which have dk more parameters (chi2 differences are ~2x too large
#    because there are ~2 trace points per beam)
t = jres.tension()
print(f"tension: dchi2 = {t['dchi2']:.1f} for dk = {t['dk']}; dBIC = {t['dbic']:.1f}")

# variants: no rotation, and the axis offset fitted per line
norot = joint_fit([separate["2-1"], separate["3-2"]], labels=["2-1", "3-2"],
                  fixed={"j": 0.0}, verbose=False)
axis = joint_fit([separate["2-1"], separate["3-2"]], labels=["2-1", "3-2"],
                 split=("xoff_au",), verbose=False)
for lab, r in (("joint", jres), ("joint, j = 0", norot), ("joint, xoff per line", axis)):
    print(f"{lab:22s} chi2 = {r.chi2:7.1f}  k = {r.k:2d}  BIC = {r.bic:7.1f}")

# 5. compare with the truth
tr = lines["2-1"].truth()
e = jres.errors()
for k in ("tan_theta", "Vz", "j", "R0_au"):
    print(f"{k:10s} {jres.params[k]:8.3f} +- {e[k]:.3f}   (true {tr[k]:.3f})")

# 6. figures: each line's cuts with the joint (and its separate) fit, and the
#    rotation of the joint fit with the j measured cut by cut in both lines
for name in lines:
    r = jres.result_for(name)               # an ordinary FitResult for this line
    was[name].plot_cuts(r, others=(separate[name],), save=f"{OUT}/{name}_cuts_joint.pdf")
plot_joint_rotation(jres, save=f"{OUT}/joint_rotation.pdf")
print("theta (deg):", {n: round(separate[n].theta_deg[0], 2) for n in lines},
      "joint", round(jres.theta_deg[0], 2), "true", lines["2-1"].theta_deg)
print("j (au km/s): joint", round(jres.params["j"], 1), "true", wind["j"],
      "; V_phi at 200 au:", np.round(jres.profiles([200.0])["Vphi"], 2))
