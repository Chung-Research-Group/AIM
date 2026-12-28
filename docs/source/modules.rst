Module previews
===============

Select a module to open its guide, then select any screenshot to enlarge it.
These previews show AIM :ref:`running from source <run-from-source>` in
MATLAB R2025b. The version 1.0 Windows installer uses the earlier interface.

.. grid:: 1 2 2 2
   :gutter: 3

   .. grid-item-card:: IsoFit
      :link: isofit
      :link-type: doc
      :img-top: _static/IsoFit.png

      Fit CO₂ uptake at 298 K and inspect the residuals.

   .. grid-item-card:: HeatFit
      :link: heatfit
      :link-type: doc
      :img-top: _static/HeatFit.png

      Fit the Virial equation at three temperatures and plot heat against uptake.

   .. grid-item-card:: MixPred
      :link: mixpred
      :link-type: doc
      :img-top: _static/MixPred.png

      Predict how much CH₄ and CO₂ adsorb from an equimolar feed.

   .. grid-item-card:: BreakLab
      :link: breaklab
      :link-type: doc
      :img-top: _static/BreakLab.png

      Set up a fixed bed and compare breakthrough curves for three gases.

Module workflow
---------------

IsoFit and HeatFit save fitted parameters in ``.bliso`` files. Load a
compatible file for each adsorbing component in MixPred or BreakLab.
You can also start directly in any module with **Try example**.

.. image:: _static/AIM_modules.png
   :alt: Pure-component fits from IsoFit and HeatFit supply equilibrium models for MixPred and BreakLab.
   :align: center
   :width: 760px

The :doc:`input-output` guide defines the shared file formats and metadata. The
:doc:`tutorials` page provides a complete video for each module.
