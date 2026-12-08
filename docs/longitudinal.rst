Longitudinal PV diagrams
========================

.. currentmodule:: arcwind

The fits use *transverse* cuts: slits parallel to the disk, one per height ``y0``,
each showing a ring of the wind (:class:`~arcwind.PVDiagram`). A *longitudinal*
slit runs the other way, along the wind axis (perpendicular to the disk), at an
offset ``x0`` across it, and shows the velocity of the flow against height in a
single panel (:class:`~arcwind.LongitudinalPV`). A grid of such slits across the
wind is the companion figure of Louvet et al. (2018, Fig. A.3) for HH 30.

They show at a glance what is harder to see cut by cut:

* where the wind starts above the disk, and how its velocity changes with height;
* whether a counter-lobe is present (at ``y < 0``, mirrored in velocity about Vsys);
* velocities affected by a foreground cloud or by large-scale emission filtered
  by the interferometer (horizontal bands across every slit);
* knots or separate velocity components near the base;
* wider, fainter shells, which appear in the slits farther from the axis.

They also give an independent look at a fit: a slit near the axis crosses the
fitted shell twice, on its near and far sides, and the model's two branches
(:meth:`~arcwind.FitResult.longitudinal_curve`) can be compared with the
emission at every height, including heights above the highest fitted cut.

Making them
-----------

.. code-block:: python

   from arcwind import WindAnalysis

   wa = WindAnalysis("elias20.toml")
   bpl = wa.load_result("broken-power-law")

   lpv = wa.longitudinal_pv(0.1)                  # one slit, 0.1" from the axis
   lpv.plot(model=bpl, vsys=wa.cube.vsys)

   wa.plot_longitudinal_pv(bpl, shade_kms="auto")  # the grid across the wind
   fig = wa.plot_longitudinal_stack(bpl, x_max=0.55, shade_kms="auto")
   fig.ridge                                       # (y, v_peak, S/N) along the axis

The slits are cut from the cube resampled onto the wind frame (``wa.cube``), so
they use the same center, position angle and grid as the transverse cuts:
``y`` runs along the axis toward the wind (``grid.y_range_arcsec``) and ``x``
across it. A slit averages the grid columns within ``width / 2`` of ``x0``
(default width: the beam FWHM across the axis). Its noise is measured on the
noise channels processed the same way, as for the transverse cuts.

``plot_longitudinal_pv``
   One slit per offset from ``+x_max`` (top left) to ``-x_max``
   (:meth:`WindCube.longitudinal_offsets`: every beam, rounded to 0.05", out to
   half of ``grid.x_half_width_arcsec``; or pass ``x_offsets``). With a result,
   the model's upper branch is drawn solid and its lower branch dashed. Contours
   and colors follow ``[plot]``. Writes ``longitudinal_pv``.

``plot_longitudinal_stack``
   The slits within ``x_max`` of the axis averaged and binned along the axis
   (``dy``, 0.2" by default), with the velocity of the emission peak at each
   height (white circles) and the median model branches of those slits. The peak
   is searched in ``vsys + mask.vrel_range_kms`` (or ``v_range``), outside the
   shaded velocities, and kept above ``snr_min`` (4). A dotted line marks the
   highest fitted cut. Writes ``longitudinal_stack`` and ``longitudinal_ridge.txt``
   (height, z, peak velocity, S/N and the model's upper branch).

``shade_kms``
   Velocity ranges to shade, as a list of ``(v1, v2)``, or ``"auto"``:
   :meth:`WindCube.foreground_ranges` compares the mean spectrum below the disk
   (``y`` beyond the projected disk, away from the wind) with the noise and flags
   the channels that differ from zero, which picks up a foreground cloud. The same
   ranges are left out of the peak search, and are candidates for
   ``mask.v_exclude_kms``.

The building blocks can also be used on their own:
:meth:`WindCube.longitudinal_pv`, :func:`~arcwind.stack_longitudinal`,
:meth:`LongitudinalPV.rebin <arcwind.LongitudinalPV.rebin>`,
:func:`~arcwind.longitudinal_ridge`, :func:`arcwind.plotting.plot_longitudinal`.

Reading them
------------

The two branches
   A slit near the axis meets the shell on its two sides along the line of sight.
   For a cone with the flow along its wall, the two branches lie at about
   ``Vsys - s Vz cos i +/- Vr sin i``: their mean gives the flow speed along the
   axis and their separation the expansion. When only one half of each ring is
   detected in the transverse cuts, the longitudinal slits usually show why: the
   other branch falls in a shaded (cloud) band.

The emission peak against the model
   The peak velocity of the stack (``fig.ridge``) traces the brighter branch.
   Within the fitted heights it should follow that model branch to within about a
   channel; a systematic offset points to a problem with the velocity law or the
   geometry. This uses the same data as the fit, measured differently (one
   velocity per height instead of positions in transverse cuts), so it is a
   consistency check rather than an independent test. The 3-sigma *edge* of the
   emission lies above the ridge by about half the line width and should not be
   compared with the model.

Above the fitted cuts
   The model branches are drawn beyond the highest fitted cut (dotted line), as
   an extrapolation. Where the predicted velocity leaves the velocity range of
   the cube, emission there cannot be detected, whatever the wind does: check
   this before reading the end of the detected emission as the end of the wind.

Counter-lobe
   Emission of a counter-lobe would appear at ``y < 0``, at velocities mirrored
   about Vsys. Summing the slits near the axis over that mirrored window and
   comparing with the main lobe gives an upper limit on its brightness.

Disk and cloud
   The disk fills ``|y|`` up to about ``r_out cos i`` around Vsys. In a
   continuum-subtracted cube, a foreground cloud absorbing the continuum appears
   as negative emission at the disk center over the cloud's velocities.

Example
-------

``examples/12_elias20_longitudinal_pv.py`` makes the figures for Elias 2-20 with
the adopted fit; see :doc:`tutorials/elias20`.

.. figure:: _static/elias20_longitudinal_stack.png
   :width: 80%

   ``wa.plot_longitudinal_stack(bpl, x_max=0.55, shade_kms="auto")`` for
   Elias 2-20: the slits within 0.55" of the axis averaged. White circles: the
   emission peak at each height; green: the fitted shell (solid, far side;
   dashed, near side); cyan bands: the foreground cloud; dotted: the highest
   fitted cut.
