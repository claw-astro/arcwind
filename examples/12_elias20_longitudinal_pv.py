"""
12 -- Longitudinal PV diagrams of the Elias 2-20 wind (slits along the axis).

    python 12_elias20_longitudinal_pv.py      # needs the cube in data/elias20/ and
                                              # output/elias20/broken-power-law.json (02)

The fits use transverse cuts (slits parallel to the disk). Slits along the wind axis,
one every 0.1" across it, show the velocity of the flow against height in one panel
(Louvet et al. 2018, Fig. A.3 for HH 30):

  * the grid (longitudinal_pv.pdf), with the adopted fit (solid: the upper branch,
    the far side of the shell; dashed: the near side) and the velocities of the
    foreground cloud shaded;
  * the slits within 0.55" of the axis averaged (longitudinal_stack.pdf), with the
    emission peak at each height against the model (longitudinal_ridge.txt).

What they show for Elias 2-20 (see the tutorial): the peak follows the fitted shell
to within a channel up to the highest fitted cut; above it the model leaves the
velocity range of the cube, where the emission fades; the near side of the shell
lies in the cloud band at 5-7 km/s; and no counter-lobe is seen at y < 0.
"""
import numpy as np

from arcwind import WindAnalysis, stack_longitudinal

wa = WindAnalysis("configs/elias20.toml")
bpl = wa.load_result("broken-power-law")
cube = wa.cube

# --- 1. one slit, and the velocities of the foreground cloud -------------
cloud = cube.foreground_ranges()
print("foreground cloud:", ", ".join(f"{a:.2f}-{b:.2f}" for a, b in cloud), "km/s")
lpv = wa.longitudinal_pv(0.1)
print(f'slit at x0 = 0.1": {lpv.data.shape} (nv, ny), rms = {lpv.rms:.2f} {lpv.units}')

# --- 2. the grid across the wind (Louvet et al. 2018, Fig. A.3) -----------
wa.plot_longitudinal_pv(bpl, shade_kms=cloud)            # -> longitudinal_pv.pdf

# --- 3. the slits near the axis averaged: emission peak vs model ----------
fig = wa.plot_longitudinal_stack(bpl, x_max=0.55, shade_kms=cloud)   # + longitudinal_ridge.txt
ridge = fig.ridge


def model_far(y):
    """The model's far-side branch, median over the slits averaged in the stack."""
    return np.nanmedian([bpl.longitudinal_curve(float(x), y=y)[1][:, 0]
                         for x in fig.x_offsets], axis=0)


inside = ridge[:, 0] <= max(bpl.traces) + 1e-6                     # up to the highest fitted cut
d = ridge[inside, 1] - model_far(ridge[inside, 0])
print(f"emission peak - model (far side), y <= {max(bpl.traces):.2f}\": "
      f"median {np.median(d):+.2f}, max |.| {np.max(np.abs(d)):.2f} km/s "
      f"(channels {cube.dv:.2f} km/s)")
vtop = cube.v[~np.isin(cube.chan_idx, cube.blank_channels)].max()
y_m = np.arange(0.5, 4.0, 0.02)
v_m = model_far(y_m)
out = y_m[np.argmax(v_m > vtop)] if np.any(v_m > vtop) else np.nan
print(f'the model leaves the cube (> {vtop:.2f} km/s) at y = {out:.2f}" '
      f"(z = {cube.zc_au(out):.0f} au)")

# --- 4. counter-lobe: the wind window mirrored about (y = 0, Vsys) --------
near = [wa.longitudinal_pv(x) for x in cube.longitudinal_offsets() if abs(x) <= 0.55]
st = stack_longitudinal(near)
vs = cube.vsys
win = (st.v >= 6.0) & (st.v <= 10.3)
mir = (st.v >= 2 * vs - 10.3) & (st.v <= 2 * vs - 6.0)
up, down = (st.y >= 0.45) & (st.y <= 2.4), (st.y >= -1.5) & (st.y <= -0.45)
empty = (st.v >= 9.0) & (st.v <= 13.4)                  # y < 0 and no line: the noise scale
s_w = np.nansum(st.data[np.ix_(win, up)]) / up.sum()
s_c = np.nansum(st.data[np.ix_(mir, down)]) / down.sum()
s_e = np.nansum(st.data[np.ix_(empty, down)]) / down.sum() * mir.sum() / empty.sum()
print(f"counter-lobe / main lobe (per unit length along the axis): {s_c / s_w:+.4f} "
      f"(an empty window of the same size: {s_e / s_w:+.4f})")
