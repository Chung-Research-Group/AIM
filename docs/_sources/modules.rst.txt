.. _module-previews:

Desktop application
===================

Open a module from the AIM launcher. Select **Try example** to use
the supplied data, or check :doc:`which files you can open and save
<input-output>` before importing your own measurements.

Module overview
---------------

Select a module to open its guide, then select any screenshot to enlarge it.
The screenshots show AIM :ref:`running from source <run-from-source>` in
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

If you've fitted an isotherm in IsoFit or HeatFit, save the parameters
as a ``.bliso`` file. In MixPred or BreakLab, import one compatible file
for each adsorbing gas or enter the coefficients by hand. To try a
module with sample data, select **Try example**.

.. image:: _static/AIM_modules.png
   :alt: Pure-component fits from IsoFit and HeatFit supply equilibrium models for MixPred and BreakLab.
   :align: center
   :width: 760px

For a video of each module in the original interface, see the
:doc:`tutorials`.

After you edit inputs
---------------------

After you change an input, AIM keeps the plots and tables on screen.
The warning means you're still looking at the previous calculation.
If you save the results now, that's the calculation you'll export.

Run the calculation again to update the results. Restoring the original
inputs clears the warning. In BreakLab it also enables
:ref:`Resume <breaklab-resume>` if you stopped the simulation manually
and BreakLab saved the solver state.

AIM rounds the numbers in the tables. Save the parameters or results
to keep their full precision.

.. toctree::
   :hidden:
   :maxdepth: 1

   input-output
   isofit
   heatfit
   mixpred
   breaklab
