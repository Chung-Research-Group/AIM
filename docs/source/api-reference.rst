MATLAB API reference
====================

After :ref:`setting up MATLAB <api-requirements>`, use these four commands
with any module or connected workflow.

* :ref:`aim.capabilities <api-capabilities>` lists the available options.
* :ref:`aim.validate_case <api-validate>` checks a case without running it.
* :ref:`aim.run_case <api-run>` runs the calculation and saves its outputs.
* :ref:`aim.get_result <api-get-result>` retrieves a saved summary.

For case details, see :ref:`input files <case-inputs>`,
:ref:`module settings <api-modules>`, :ref:`run status <api-status>` and
:doc:`exported files <saved-results>`.

.. _api-capabilities:

aim.capabilities
----------------

Find the models and solvers available in this MATLAB session.

.. code-block:: matlab

   info = aim.capabilities();
   disp(info.aim_version)
   disp(info.release)
   disp(info.schema_version)
   disp(info.modules)
   disp(info.isofit_models)
   disp(info.loading_models)
   disp(info.edsl_models)

**Inputs**

This command takes no arguments.

**Returns**

Record these three values with your results so you can repeat the study.

* ``info.aim_version`` gives the AIM software version, for example ``1.1.0``.
* ``info.release`` gives the MATLAB release, for example ``2025b``.
* ``info.schema_version`` gives the case file format version, currently ``1``.

The structure also lists the modules, methods, solver algorithms and number
of MultiStart points. Use the model lists to check your choices.

* ``info.isofit_models`` lists the models you can fit in IsoFit.
* ``info.loading_models`` lists the models IAST accepts.
* ``info.edsl_models`` lists the models Extended Langmuir accepts.

**Troubleshooting**

Check ``info.fitting_available`` before fitting and
``info.multistart_available`` before using MultiStart. If
MATLAB cannot find the function, check the :ref:`source folder <aim-source-setup>`.

See :ref:`how to check your MATLAB installation <api-requirements>`.

.. _api-validate:

aim.validate_case
-----------------

Read a case and its input files. This step does not run a solver or
create a results folder.

.. code-block:: matlab

   review = aim.validate_case(request);

**Inputs**

Supply one of these two forms of ``request``.

* **JSON file.** Pass the path to a case file that follows version 1 of
  the schema. The folder containing that file is your study folder.
* **MATLAB structure.** Pass a scalar structure with the same fields.
  MATLAB's current folder is your study folder.

You can give the full path to the case file. Inside it, use paths
relative to the study folder, such as ``input-files/CO2_MOF-801_298.csv``.
AIM rejects absolute data paths and paths that use ``..`` to move up a
folder.

**Returns**

When validation succeeds, ``review.valid`` is true.
Inspect ``review.resolved`` for the settings AIM will use, including
defaults. Read ``review.warnings`` and save ``review.review_id`` to
check for changes when you run the case.

* For a fit, ``review.solver_starts`` gives the number of planned solver
  starts.
* For BreakLab, ``review.profile_bytes_estimate`` estimates the memory
  needed for profiles sampled once per second.

**Troubleshooting**

If ``review.valid`` is false, read the field, code and message in
``review.issues``. Correct the input and validate again before
reading ``review.resolved``.

Try :ref:`reviewing a supplied case <api-start>`.

.. _api-run:

aim.run_case
------------

Validate a case, run it and save the results. Choose one call below.
Each successful validation and review check starts a new run.

.. code-block:: matlab

   result = aim.run_case(request);
   result = aim.run_case(request,review.review_id);
   [result,values] = aim.run_case(request,review.review_id);
   result = aim.run_case(request,review.review_id,@(t) t >= 2);

**Inputs**

Use the same ``request`` as for :ref:`aim.validate_case <api-validate>`.
The optional second argument, ``review.review_id``, asks AIM to check
that the case, study folder, data and settings still match the review.

Only BreakLab and workflows that include it accept a stop function as
the third argument. The last call above requests a stop at two seconds
of simulated time. The final recorded time can differ from two seconds.

**Returns**

Read ``result.status`` and the issues and warnings first.
Once a run starts, ``result.run_id`` identifies it and ``result.run_directory``
points to its folder. Request the second output, ``values``, for numerical
arrays.

**Troubleshooting**

A mismatched or empty review ID on an otherwise
valid case returns ``needs_input`` and ``AIM:StaleReview``. Check the
changes and validate again. For a partial or failed run, inspect the
:ref:`status <api-status>` before reusing any outputs.

Try the examples to :doc:`compare two isotherms <isofit-api>` or
:ref:`stop and resume a simulation <api-breaklab>`.

.. list-table:: Where to find the numerical results
   :header-rows: 1
   :widths: 20 38 42

   * - Case
     - Summary in ``result``
     - Optional second output
   * - IsoFit or HeatFit
     - ``models(k)`` contains the fit, warnings and file names for that model.
     - ``values{k}`` contains the fit arrays or is empty for a failed fit.
   * - MixPred
     - ``mixture.coverage`` and ``files``
     - ``values{1}`` contains pressure, loadings, adsorbed fractions and component pressures.
   * - BreakLab
     - ``simulation`` and ``files``
     - ``values{1}`` contains the current segment. The outlet CSV includes prior segments on resume.
   * - Workflow
     - ``steps`` contains each step's status and run ID.
     - Empty. Reopen the individual steps to locate their exports.

.. _api-status:

Run status
~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 23 77

   * - ``result.status``
     - What to do
   * - ``needs_input``
     - Read ``issues``. No calculation started or run directory was created.
   * - ``completed``
     - Check warnings, confidence availability and the measured pressure range before reuse.
   * - ``partial``
     - Inspect the successful models, exports, workflow steps or achieved simulation time. Check ``simulation.can_resume`` for a stopped bed.
   * - ``failed``
     - Check ``issues``, model errors and ``run.log`` when available. Verify which files were written.

.. _api-get-result:

aim.get_result
--------------

Read a saved run summary without repeating the calculation.

.. code-block:: matlab

   saved = aim.get_result(run_id);
   saved = aim.get_result(run_id,study_folder);

**Inputs**

Pass ``result.run_id``. If MATLAB's current folder is the
study folder, AIM looks in its ``aim-runs`` directory. Otherwise, supply
the study folder as the second argument.

**Returns**

The saved summary includes ``run_directory`` and paths to
the :doc:`exported files <saved-results>`. For example, for a standalone
MixPred run that exported a CSV, load the full table with
``readtable(fullfile(saved.run_directory,saved.files.mixture))``.

**Troubleshooting**

If the run cannot be opened, check that you used the run ID from a
calculation and that ``aim-runs/<run_id>/summary.json`` exists in that
study folder. A review ID identifies inputs before a run. A malformed
run ID or mismatched summary can raise ``AIM:InvalidRun``.

See how to :doc:`reopen the individual steps of a connected study <workflow>`.

.. _case-inputs:

Input files for MATLAB cases
----------------------------

Start with :doc:`preparing your own case <prepare-case>` for folder
layout, editable templates and a worked CSV example. All five case
types accept a JSON file or a MATLAB structure. See
:ref:`aim.validate_case <api-validate>` for how AIM resolves paths.

.. list-table::
   :header-rows: 1
   :widths: 24 76

   * - Case
     - Input
   * - IsoFit
     - One CSV, TXT or DAT file with pressure and uptake.
   * - HeatFit
     - One such file per temperature, with consistent units and absolute pressure.
   * - MixPred
     - A compatible ``.bliso`` file or named coefficients for each gas, plus the composition and pressure grid.
   * - BreakLab
     - An AIM configuration JSON from **Save JSON**. The case file points to this separate configuration.
   * - Workflow
     - Fit cases or saved fit IDs, a mixture grid or a bed configuration, or both.

Use UTF-8 text for both fitting modules. IsoFit warns if the
temperature is unknown. HeatFit requires a positive temperature in
kelvin for every series. See the :ref:`measurement format <api-measurements>`
and :ref:`pressure basis <api-pressure-basis>` for each type of fit.

.. _api-modules:

Settings for each module
------------------------

IsoFit
~~~~~~

To keep a fit for every model you try, list the models by name in
``models``. Choosing ``Auto`` keeps the selected fit and a comparison
table. The separate setting ``solver.algorithm`` controls which solver
to use. Set it to ``auto`` to try the available algorithms.

The :doc:`IsoFit example <isofit-api>` shows how to change an initial
guess or a bound, check the solver trials and read the 95% pointwise
confidence limits.

HeatFit
~~~~~~~

Set ``method`` to ``Clausius-Clapeyron`` or ``Virial``. Only the desktop
app offers **Auto** for comparing the two methods. Virial uses
``solver.algorithm`` set to ``auto`` and gives all measurements equal weight.

The :ref:`Virial example <case-examples>` sets ``num_a`` to 7 and ``num_b`` to 3. To match
the :doc:`HeatFit screenshots <heatfit>`, set both to 3.

Even if the fit succeeds, a solver trial may have failed. Check
``result.models(k).warnings`` for failures and ``result.models(k).fit``
for the selected algorithm and exit flags. For Clausius–Clapeyron,
check the reference fit, pressure multipliers and heat estimate as
well as the final fit to all temperatures.

HeatFit reports confidence limits separately for the isotherm and
the heat. In each model's ``fit``, check ``fit.confidence.available``
and ``fit.heat.limits_available`` before plotting the results.

MixPred
~~~~~~~

Set ``method`` to ``IAST`` or ``EDSL``. The desktop app calls ``EDSL``
**Extended Langmuir**. This method requires SS-Langmuir or DS-Langmuir
for every gas.

Enter ``pressure.start_Pa`` and ``pressure.end_Pa`` in Pa, even for a
logarithmic grid. If omitted, ``points`` defaults to 100. The default
``spacing`` is linear unless the starting pressure is below 1 Pa, in
which case AIM uses a logarithmic grid. AIM reports these choices in
``review.warnings``. The :ref:`MixPred example <case-examples>` runs
from 1 to 100,000 Pa. To reproduce
the :doc:`MixPred plot <mixpred>`, leave ``start_Pa`` at 1 and set
``end_Pa`` to 1,000,000. These pressures correspond to exponents 0 and 6
in the app.

If you know the measured pressure range for each gas, supply it in
``pressure_range_Pa``. Check ``result.mixture.coverage`` to see how many
fictitious pressures (IAST) or partial pressures (EDSL) fell outside
that range. Zero means every pressure fell within range. An empty count
means the range was unknown or the gas was inactive.

.. _api-breaklab:

BreakLab
~~~~~~~~

To stop a simulation from MATLAB, pass a function to ``aim.run_case``
that returns true when you want to stop. Check ``result.simulation.can_resume``
afterwards. If it's true, set ``resume_from`` to the stopped run's ID
and validate the case again in the same study folder. For a workflow,
use the ID of the BreakLab step.

Keep the configuration, ``summary.json``, ``outlet.csv`` and
``checkpoint.bin`` in their original locations. The configuration,
settings and MATLAB version must match the stopped run. After you
resume, the outlet file includes both parts of the simulation. Each
profile file covers only the part recorded in that run.

See the :doc:`HeatFit, MixPred and BreakLab guide <module-cases>` for
the stop and resume script. The :doc:`CALF-20 workflow <workflow>`
shows how to use the same fits in MixPred and BreakLab.

.. _case-files:

Saved runs and exports
----------------------

Use :ref:`aim.get_result <api-get-result>` with the run ID and study
folder. :doc:`Saved results and exports <saved-results>` explains
the folder layout, CSV columns, uncertainty fields, restart files
and how to follow a workflow's individual steps.
