Tutorial: joint fits of two lines
=================================

.. currentmodule:: arcwind

This tutorial fits one wind to two synthetic cubes of it, as if it had been
observed in CO 2-1 and CO 3-2 with different beams. It shows what a joint fit
gains over separate fits, what it does not fix, and how the tension test tells
when two datasets do not trace the same wind. The script is
``examples/13_joint_fit_two_lines.py`` (about a minute, no data needed); the
options are described in :doc:`../joint_fit`.

1. Two cubes of one wind
------------------------

The wind is the same in both cubes: a cone of half-angle 25 deg, poloidal
speed 8 km/s and j = -40 au km/s, seen at i = 49 deg. The observations differ:
the 3-2 cube has a beam twice as large, wider channels and more noise.

.. code-block:: python

   from arcwind import WindAnalysis, joint_fit
   from arcwind.mock import MockWind, make_mock_cube

   wind = dict(theta_deg=25.0, vp=8.0, j=-40.0)
   lines = {
       "2-1": MockWind(**wind, beam=(0.12, 0.10, 80.0), dv=0.35, rms_jy=1.0e-3,
                       restfreq_hz=230.538e9),
       "3-2": MockWind(**wind, beam=(0.22, 0.18, 80.0), dv=0.42, v0=-14.1, nchan=84,
                       rms_jy=1.5e-3, restfreq_hz=345.796e9),
   }

   was = {}
   for name, mock in lines.items():
       make_mock_cube(f"mock_{name}.fits", mock)
       cfg = mock.config(f"mock_{name}.fits", **{"source.restfreq_hz": mock.restfreq_hz,
                                                "output.dir": f"out_13_joint/{name}"})
       was[name] = WindAnalysis(cfg)

Each line has its own :class:`WindAnalysis`: its own configuration, Vsys, disk
center, noise, masks and traces. Nothing is shared until the joint fit.

.. figure:: ../_static/tutorial_joint_pv.png
   :width: 90%

   The cut at y = 1.05" in both lines (``plot_pv(was[name].pv(1.05))``). The
   ring is the same; in 3-2 it is broader, because of the larger beam, and its
   two halves are less well separated. The cyan outline is the excluded disk.

2. Separate fits
----------------

Fit each line on its own first, as usual:

.. code-block:: python

   separate = {name: wa.fit("constant", radial="cone", n_boot=30)
               for name, wa in was.items()}

Both find the wind (theta = 24.8 deg in each). The 3-2 fit is less precise and
less accurate in R0 and j, which depend on the width and tilt of the rings
that the larger beam blurs.

3. The joint fit
----------------

.. code-block:: python

   jres = joint_fit([separate["2-1"], separate["3-2"]], labels=["2-1", "3-2"], n_boot=30)
   print(jres.summary())
   jres.save("out_13_joint/joint.json")

The separate fits supply each dataset's traces, geometry, position error and
cut weights, and are the starting points. The summary lists the shared
parameters, the chi2 of each line and the mean squared distance of every cut::

   # joint fit: ConicalWindModel(constant, radial=cone, rotation=constant); 2 datasets, weights natural
   # 862 points; chi2 = 924.6, chi2_red = 1.08, BIC = 965.1 (k = 6); loss linear
   #   2-1: 18 cuts, 472 points, chi2 = 538.7; i = 49.0 deg, Vsys = 2.994 km/s, sig_x = 0.022"
   #   3-2: 18 cuts, 390 points, chi2 = 385.8; i = 49.0 deg, Vsys = 2.982 km/s, sig_x = 0.039"
   R0_au            =      10.69   cov +/-0.27   boot +/-0.284
   tan_theta        =     0.4621   cov +/-0.000415   boot +/-0.00036
   ...
   j                =     -43.24   cov +/-0.438   boot +/-0.419
   theta            = 24.80 +/- 0.02 deg

.. figure:: ../_static/tutorial_joint_parameters.png
   :width: 100%

   The parameters of each line alone and of the joint fit, with the true values
   (dashed).

========== ================ ================ ================ ======
parameter  2-1 alone        3-2 alone        joint            true
========== ================ ================ ================ ======
theta      24.80 +- 0.03    24.77 +- 0.03    24.80 +- 0.02    25.0
R0 (au)    10.2 +- 0.3      12.4 +- 0.8      10.7 +- 0.3      8.0
Vz (km/s)  7.24 +- 0.15     7.23 +- 0.15     7.24 +- 0.15     7.25
j          -42.8 +- 0.6     -47.6 +- 1.0     -43.2 +- 0.4     -40.0
========== ================ ================ ================ ======

What the joint fit does and does not do:

* The statistical errors shrink: the joint fit uses all 862 points. Where one
  line constrains a parameter much better (here 2-1 for R0 and j), the joint
  value follows that line.
* Biases common to both lines remain. Both separate fits find R0 too large and
  theta a little small, because the emitting shell has a finite thickness and
  is blurred by the beam; the joint fit inherits this. A joint fit is not a
  correction for systematic errors, and its smaller errors should not be read
  as one.
* The error on Vz does not shrink: it is set by the uncertainty of the systemic
  velocity (``source.vsys_err_kms`` = 0.1 km/s, divided by cos i), which the
  joint fit adds to the velocity amplitude as a separate fit does.

4. Do the lines trace the same wind?
------------------------------------

The joint fit has 6 parameters; the two separate fits have 12 together. If both
lines trace the same wind, the joint fit costs little:

.. code-block:: python

   t = jres.tension()
   # dchi2 = 33.4 for dk = 6; dBIC = -7.1

The joint fit is preferred (Delta BIC < 0). With about two trace points per
beam, chi2 differences are about twice too large, so 33 for 6 parameters is
about 17 effective: a mild difference, which comes from the 3-2 fit's larger
R0 and j above.

The test's purpose is to catch datasets that do not agree. Suppose the disk
center of the 3-2 data were wrong by 0.04" across the wind axis, for example
because it came from a continuum image taken at another epoch. The script makes
this third dataset by giving the 3-2 configuration a shifted
``source.center_offset_arcsec``:

.. code-block:: python

   wa_off = analysis("3-2-offset", lines["3-2"], center=shifted)   # see the script
   r_off = wa_off.fit("constant", radial="cone")

   shared = joint_fit([separate["2-1"], r_off], labels=["2-1", "3-2 offset"])
   split = joint_fit([separate["2-1"], r_off], labels=["2-1", "3-2 offset"],
                     split=("xoff_au",))

==================== ======== ==== ========
fit                  dchi2    dk   dBIC
==================== ======== ==== ========
same center          33.4     6    -7.1
offset, shared axis  145.2    6    +104.6
offset, xoff split   35.5     5    +1.6
==================== ======== ==== ========

With a shared axis the joint fit is now strongly disfavored: the two datasets
put the wind axis in different places. Fitting the axis offset per dataset
(``split=("xoff_au",)``) brings the tension back to that of the consistent
pair. The fitted offsets are ``xoff_au[2-1]`` = 1.6 +- 0.4 au and
``xoff_au[3-2 offset]`` = -2.6 +- 0.6 au: a difference of 4.2 +- 0.5 au, close
to the 5.5 au (0.04" at 138 pc) put in. The fit of the shifted cube alone moves
its offset by 5.0 au; in the joint fit the difference is measured with the
tilt of the axis (``xslope``) shared. theta is unaffected (24.78 deg in both).

In real data this is the order to work in: run the joint fit; if the tension is
large, look at the ``<d^2>`` per cut in the summary and at the cuts, then try
``split`` on the parameters that could plausibly differ between the datasets.
If no physically reasonable split removes the tension, the datasets probably
trace different gas, for example different layers of a stratified wind.

Fixed parameters work as in a separate fit. Without rotation the joint fit is
much worse here (``fixed={"j": 0.0}``: Delta BIC = +3295), as it should be for
a wind with j = -40 au km/s.

5. Figures
----------

:meth:`JointFitResult.result_for` returns an ordinary :class:`FitResult` for one
line (its traces and geometry, the joint parameters), so the usual figures work
on it. The joint fit is labeled ``..., joint fit`` in the legends:

.. code-block:: python

   r32 = jres.result_for("3-2")
   was["3-2"].plot_cut(1.05, r32, others=(separate["3-2"],))

.. figure:: ../_static/tutorial_joint_cut.png
   :width: 60%

   The 3-2 cut at y = 1.05" with its trace (black), the joint fit (red) and the
   3-2 fit alone (blue, dashed). At this height they coincide; the joint model
   describes the 3-2 data as well as the 3-2 fit does.

:func:`~arcwind.plotting.plot_joint_rotation` compares the joint rotation law
with j measured cut by cut in each line, with the joint geometry and velocity
law held fixed:

.. code-block:: python

   from arcwind.plotting import plot_joint_rotation
   plot_joint_rotation(jres, save="out_13_joint/joint_rotation.png")

.. figure:: ../_static/joint_rotation_mock.png
   :width: 100%

   The joint j (red; constant here) and the j of each cut of each line (blue:
   2-1; purple: 3-2; open: cuts the model fits poorly). The two lines agree at
   every height. The dotted line is the Keplerian value at the cone radius.

The per-cut values are a stronger check of agreement than the global fit: a
line that rotated differently, or only at some heights, would separate from the
other here even if the tension test were modest.

6. Saving and reloading
-----------------------

``jres.save()`` writes the joint parameters, bootstrap samples and the traces
of every dataset. The separate fits are not stored with it; pass them when
reloading to restore the tension test:

.. code-block:: python

   from arcwind import FitResult, JointFitResult

   sep = [FitResult.load("out_13_joint/2-1/constant.json"),
          FitResult.load("out_13_joint/3-2/constant.json")]
   jres = JointFitResult.load("out_13_joint/joint.json", separate=sep)
   print(jres.tension()["dbic"])
