Saved results and exports
=========================

The MATLAB API saves each calculation under ``aim-runs`` in the study
folder. Your agent can read the same files. If you used
the desktop app, see :doc:`input-output` for the export buttons and
file formats.

Find a run
----------

Keep the **run ID** and **study folder** together. The run ID identifies
a calculation. The review ID identifies the inputs you checked before
running it. For a JSON case, the study folder contains the case file.
For a MATLAB structure, it's the current folder when you start the run.

After :doc:`running your first case <prepare-case>`, check
``result.status`` and ``result.run_directory``. A completed IsoFit study
with both models and all exports has this layout.

.. code-block:: text

   my-study/
       isofit-example.json
       input-files/
           CO2_MOF-801_298.csv
       aim-runs/
           <run_id>/
               request.json
               resolved.json
               summary.json
               run.log
               SS-Langmuir_parameters.csv
               SS-Langmuir_residuals.csv
               SS-Langmuir_pointwise_ci.csv
               SS-Langmuir.bliso
               Toth_parameters.csv
               Toth_residuals.csv
               Toth_pointwise_ci.csv
               Toth.bliso

Start with **summary.json** for the status, warnings, results and
export filenames. Compare **request.json** (what you supplied) with
**resolved.json** (what AIM used, including defaults). **run.log**
records progress and diagnostics.

AIM records paths and checksums. It leaves your input files in place.
To share a reproducible study, include those inputs along with the
case and preserve the folder layout.

Reopen a result in MATLAB
-------------------------

Continue from the :doc:`IsoFit case <prepare-case>`. The variable
``study`` holds the path to ``my-study``, the folder **above** ``aim-runs``.

.. code-block:: matlab

   run_id = result.run_id;
   saved = aim.get_result(run_id,study);
   disp(saved.status)
   disp(saved.run_directory)
   disp(saved.models(1).files)

In a new session, :ref:`set up MATLAB <api-requirements>` and set
``run_id`` and ``study`` to your saved values.
:ref:`aim.get_result <api-get-result>` reads the summary without
starting a solver. Use the filenames it returns to open the arrays.

For example, after both models in the supplied IsoFit case finish,
read the first model's residuals.

.. code-block:: matlab

   files = saved.models(1).files;
   if isfield(files,'residuals')
       pathToCSV = fullfile(saved.run_directory,files.residuals);
       residuals = readtable(pathToCSV);
       disp(residuals(1:min(5,height(residuals)),:))
   end

What each module saves
----------------------

Files depend on the requested outputs and which calculations succeeded.
AIM writes up to 17 significant digits in numeric CSV and parameter
files. Use those files when you need more precision than the display
shows.

IsoFit and HeatFit
~~~~~~~~~~~~~~~~~~

Check ``saved.models(k).status`` and ``saved.models(k).warnings`` for
each model. Its ``files`` field lists the available exports. The model
name forms the first part of each filename.

* ``_parameters.csv`` contains parameter estimates and standard errors.
* ``_residuals.csv`` compares observations and predictions. For IsoFit,
  the residual is observed uptake minus fitted uptake. A negative value
  means the model overestimated uptake.
* ``_pointwise_ci.csv`` contains the fitted curve, its standard error
  and pointwise confidence limits. If a limit is missing, check
  ``fit.confidence.reason`` for that model. Missing values may appear
  as ``NaN`` in CSV or ``null`` in JSON.
* ``.bliso`` stores fitted parameters. Check the
  :ref:`model, units and temperature <bliso-format>` before using it in
  MixPred or BreakLab.
* HeatFit's ``_heat.csv`` contains signed heat, the plotted value with
  the opposite sign and their confidence limits when available.

For Clausius–Clapeyron, the residual CSV describes the displayed
curves calculated from the fitted heat. The reported fit RMSE uses
the pressure multipliers fitted at each temperature. For Virial, the
residuals use log pressure and the confidence limits use pressure.
See :doc:`the HeatFit guide <module-cases>` for the definitions.

MixPred
~~~~~~~

Open ``saved.files.mixture`` for ``mixture.csv``, which includes
pressure, uptake and adsorbed fractions. The optional ``mixture.blmix``
contains pressure and uptake only. Check ``saved.mixture.coverage`` to
see where the prediction used pressures beyond the measured data.

BreakLab
~~~~~~~~

``outlet.csv`` contains the time history at the column outlet, including
gas composition, uptake, pressure and temperatures. Compare
``saved.simulation.achieved_s`` with the requested duration.

When ``saved.simulation.can_resume`` is true, keep ``checkpoint.bin``
and the outlet file with the summary. A :ref:`resumed run <api-breaklab>`
has a new folder. Its outlet CSV includes the earlier history, while
the optional ``profiles.mat`` covers only the current segment.

Connected workflows
~~~~~~~~~~~~~~~~~~~

A :doc:`workflow <workflow>` has a parent summary. Use
``saved.steps(k).run_id`` with the same study folder to open a step's
results. Reused fits keep their original run IDs. For a stopped bed
simulation, use the BreakLab step's ID to resume.

The parent folder contains ``breakthrough-input.json`` when AIM prepares
a bed configuration. A step's ``parameter_file`` path starts at the
study folder. A module's export filenames start at its run folder.

If a file is missing
--------------------

* **No run folder** — Validation alone writes no results. For
  ``needs_input``, read ``result.issues`` and correct the case.
* **Partial or failed run** — Read the :ref:`run status <api-status>`,
  issues and log. An early failure can leave no readable summary.
* **Completed run** — Check the requested outputs, model warnings and
  solver trials. A completed fit can still have unavailable confidence
  limits. For ``Auto``, look for the selected model's name.
