API reference
=============

.. currentmodule:: arcwind

High level
----------

.. autosummary::
   :toctree: generated
   :nosignatures:

   WindAnalysis
   WindConfig

Data
----

.. autosummary::
   :toctree: generated
   :nosignatures:

   WindCube
   PVDiagram
   LongitudinalPV
   stack_longitudinal
   longitudinal_ridge
   Trace
   TraceExtractor

Model and fit
-------------

.. autosummary::
   :toctree: generated
   :nosignatures:

   ConicalWindModel
   ModelCurve
   ViewGeometry
   GlobalFitter
   FitResult
   compare_fits
   RingFitter
   RotationProfile
   rotation_per_cut
   joint_fit
   JointDataset
   JointFitter
   JointFitResult
   MassAnalysis
   MassResult
   WindProperties
   VelocityLaw
   register_law
   available_laws
   fit_disk_center

Modules
-------

.. autosummary::
   :toctree: generated

   arcwind.config
   arcwind.cube
   arcwind.pv
   arcwind.masks
   arcwind.trace
   arcwind.rotation
   arcwind.laws
   arcwind.model
   arcwind.geometry
   arcwind.fitting
   arcwind.ringfit
   arcwind.joint
   arcwind.mass
   arcwind.derived
   arcwind.diagnostics
   arcwind.continuum
   arcwind.plotting
   arcwind.mock
   arcwind.io
   arcwind.constants
