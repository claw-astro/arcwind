Joint fits of several datasets
==============================

.. currentmodule:: arcwind

A wind is often observed more than once: in two lines of the same molecule (CO
2-1 and 3-2), in isotopologues, at two epochs or with two array configurations.
If the datasets trace the same gas, they see the same cone and velocity field,
and fitting them together uses all the cuts at once: the higher-resolution data
pin down the base of the wind, the more sensitive data its upper part.

:func:`joint_fit` fits **one** :class:`ConicalWindModel` to several datasets.
Each dataset keeps everything that belongs to the observation:

* its traces (cuts, sides traced, cuts left out);
* its viewing geometry (:class:`ViewGeometry`): systemic velocity, disk center,
  inclination, distance;
* its position error ``sig_x`` (from its own beam) and its cut weighting.

The model curve of every cut is computed with its own dataset's geometry, and
the normalized orthogonal distances of all trace points are minimized together,
with the same loss as the separate fits. The parameters of the model are shared,
except those listed in ``split``, which get one value per dataset.

Running a joint fit
-------------------

Fit each dataset on its own first, as usual. The separate fits supply the
traces and geometry of each dataset, and are the starting points and the
reference of the joint fit:

.. code-block:: python

   from arcwind import WindAnalysis, joint_fit
   from arcwind.plotting import plot_joint_rotation

   wa21 = WindAnalysis("source_co21.toml")
   wa32 = WindAnalysis("source_co32.toml")
   r21 = wa21.fit("broken-power-law")
   r32 = wa32.fit("broken-power-law")

   jres = joint_fit([r21, r32], labels=["2-1", "3-2"], n_boot=30)
   print(jres.summary())
   jres.save("joint.json")

The model is the first separate fit's (velocity, radial and rotation laws, fixed
parameters and bounds). Pass ``model=`` to use another, for example a single
power law when the separate fits are broken power laws; the starting points are
converted to its velocity law, as with ``start_from`` in
:meth:`WindAnalysis.fit`. ``fixed=`` fixes parameters of the joint model:

.. code-block:: python

   norot = joint_fit([r21, r32], labels=["2-1", "3-2"], fixed={"j": 0.0, "qj": 0.0})
   axis = joint_fit([r21, r32], labels=["2-1", "3-2"], split=("xoff_au", "xslope"))

Options
-------

``split``
   Parameters fitted per dataset, shown as ``xoff_au[3-2]`` and so on. The axis
   offset and tilt (``xoff_au``, ``xslope``) are natural candidates when the disk
   centers of the datasets are measured separately (e.g. from continuum images
   taken years apart: the star's proper motion moves the center). A shared
   velocity amplitude with a per-dataset geometry, or the reverse, tests which
   part of the model the datasets disagree on.

``weights``
   ``"natural"`` (default): every trace point counts the same, so the dataset
   with more points weighs more. ``"equal"``: every dataset has the same total
   weight. A list multiplies the squared distances of each dataset. Within a
   dataset, cuts are weighted as in its separate fit (``fit.equal_cut_weight``).

``n_boot``
   Bootstrap refits, with cuts drawn with replacement within each dataset
   (in parallel on ``n_jobs`` processes). Without a bootstrap, the errors are
   those of the covariance matrix, scaled by sqrt(chi2_red) when it exceeds 1.

``starts``
   Starting points (separate fits, models or ``{name: value}``). By default the
   separate fits, their mean and, if ``j`` is free, copies of them without
   rotation. All are solved coarsely and the best few are refined
   (``n_refine``).

``loss``, ``nphi``, ``max_nfev``, ``n_jobs``, ``seed``, ``verbose``
   As for :class:`GlobalFitter`; the loss defaults to that of the first separate
   fit.

The systemic-velocity uncertainty is added to the error of the velocity
amplitude (the smallest of the datasets' ``source.vsys_err_kms``, divided by
cos i), as in a separate fit.

Do the datasets trace the same wind?
------------------------------------

A joint fit has fewer parameters than the separate fits together. If the
datasets trace the same surface, it fits nearly as well.
:meth:`JointFitResult.tension` compares them on the same points:

.. code-block:: python

   t = jres.tension()
   t["dchi2"], t["dk"], t["dbic"]    # chi2_joint - sum(chi2_separate), extra
                                     # parameters of the separate fits, Delta BIC

``dchi2`` should be comparable to ``dk``. A much larger value means the
datasets prefer different models. Trace points are about two per beam, so chi2
differences are overestimated by about a factor of two. The ``<d^2>`` per cut in
the summary shows which cuts the joint model fits poorly. Useful follow-ups:

* refit with ``split`` to see which parameters the datasets disagree on;
* refit with only the cuts below some height (``JointDataset.from_result(r,
  traces={y: t for y, t in r.traces.items() if y <= 2.0})``) to see where the
  disagreement starts;
* compare each dataset's cuts with the joint and separate models
  (``wa32.plot_cuts(jres.result_for("3-2"), others=(r32,))``).

Two lines can legitimately differ. Their emission may come from different
layers of a stratified flow (the higher-J line from warmer, denser gas), and
optical depth, excitation and foreground absorption differ between lines. A
large tension is then a result in itself, not a failure of the fit.

Results
-------

:class:`JointFitResult` holds the joint parameters (``params``, ``errors()``,
``theta_deg``, ``boot``), the chi2 of each dataset and the ``<d^2>`` of each
cut (``per_dataset``), ``summary()``, ``table()``, ``profiles()`` and
``save()`` / ``load()`` (the traces of every dataset are saved; pass the
separate fits to ``load(path, separate=[...])`` to restore the tension test).

:meth:`JointFitResult.result_for` returns an ordinary :class:`FitResult` for one
dataset: its traces and geometry, the joint parameters (with that dataset's
split values), errors, covariance and bootstrap samples. Every figure and
derived quantity works on it:

.. code-block:: python

   r = jres.result_for("3-2")
   wa32.plot_cuts(r, others=(r32,))          # joint (solid) vs separate fit
   wa32.plot_profiles(r)
   rot = rotation_per_cut(r)                 # j cut by cut, joint geometry fixed

:func:`~arcwind.plotting.plot_joint_rotation` draws the joint j(z) and V_phi(z)
with their 16-84% band, together with j measured cut by cut in every dataset
with the joint geometry and velocity law held fixed:

.. code-block:: python

   plot_joint_rotation(jres, save="joint_rotation.pdf")

.. figure:: _static/joint_rotation_mock.png
   :width: 100%

   The joint fit of two synthetic datasets of one wind (example
   ``13_joint_fit_two_lines.py``: CO 2-1 with a 0.12" beam, CO 3-2 with a 0.22"
   beam). The joint j (red) and the j measured in each cut of each line agree
   (true value -40 au km/s; joint fit -43.2 +- 0.4: the bias of the 2-1 fit
   alone remains). Shaded: heights without cuts.

Example
-------

The tutorial :doc:`tutorials/joint_fit` goes through a joint fit of two
synthetic cubes of the same wind (CO 2-1 and 3-2 with different beams): the
separate and joint fits, what the joint fit gains, and how the tension test
and ``split`` deal with a misregistered disk center. Its script,
``examples/13_joint_fit_two_lines.py``, needs no data and runs in about a minute.

Lower-level use
---------------

A :class:`JointDataset` can also be built directly from traces, a geometry and a
position error, without a separate fit, and passed to :func:`joint_fit` or to
:class:`JointFitter`:

.. code-block:: python

   from arcwind import ConicalWindModel, JointDataset, JointFitter

   d1 = JointDataset(traces21, cube21.geometry, sig_x=0.02, label="2-1")
   d2 = JointDataset(traces32, cube32.geometry, sig_x=0.04, label="3-2")
   model = ConicalWindModel("power-law", radial="cone", rotation="constant")
   jres = JointFitter(model, [d1, d2], split=("xoff_au",)).fit(n_boot=0)

Without separate fits, :meth:`JointFitter.fit` fits each dataset on its own first
(as starting points), and :meth:`JointFitResult.tension` needs them passed in.
