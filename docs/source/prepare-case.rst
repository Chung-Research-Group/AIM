Preparing your own case
=======================

.. _ask-an-assistant-to-prepare-a-case:

Ask your agent to prepare the case
----------------------------------

Give :doc:`your AI agent <ai-assistants>` access to the AIM source
folder and a study folder containing a copy of your measurements.
The agent can write a JSON *case* that tells AIM which files to read,
which models to fit and which results to save.

In your agent's workspace, adapt this prompt to your file, gas,
adsorbent, temperature, units and models.

.. code-block:: text
   :class: aim-prompt

   Use the aim-adsorption skill to prepare an IsoFit case.
   My file is my-study/input-files/CO2_MOF-801_298.csv.
   I measured CO₂ on MOF-801 at 298 K. Pressure is absolute
   in Pa and uptake is in mol/kg. Compare SS-Langmuir and Toth.

   Save the case as my-study/isofit-example.json. Leave the
   measurements unchanged. Flag missing optional details and continue.
   Ask me if a required value is missing or the data disagree.
   Show me the JSON before fitting.

   If you can run MATLAB, validate the case and report the file,
   units, measurement count, models and warnings. Otherwise,
   give me the commands to validate it myself. Stop before fitting.

**Before you run the fit**, check the agent's summary against your
experiment. If the agent ran :ref:`aim.validate_case <api-validate>`,
ask for the review ID. Otherwise, :ref:`validate the case in MATLAB
<validate-own-case>`. The :ref:`CO₂ walkthrough <prompts-to-try>`
shows how to ask the agent to run a reviewed case.

To write the case yourself, start with :ref:`the study folder
<manual-case>` or choose a :ref:`template for another study
<module-templates>`. In the desktop app, you can
:doc:`open measurements directly <input-output>`.

.. _manual-case:

1. Create a study folder
------------------------

Create ``my-study`` beside your AIM source folder. Keep a copy of the
measurements in ``input-files`` and the case one level above it. Keep
the original data unchanged.

.. code-block:: text

   AIM/
       src/
   my-study/
       isofit-example.json
       input-files/
           CO2_MOF-801_298.csv

To follow the example exactly, save the
:download:`CO₂ measurements <../../examples/api/input-files/CO2_MOF-801_298.csv>`
in ``input-files`` and the
:download:`IsoFit template <../../examples/api/isofit-example.json>` in ``my-study``.
With your own data you can use any filename. Update ``data.file`` in
the template to match.

The JSON file's folder is the study folder. You can give MATLAB the full
path to the JSON file. Paths **inside** it must stay within the study
folder. Use relative paths such as ``input-files/measurements.csv`` and
omit ``..``. For a MATLAB structure, AIM uses the current folder instead.

.. _api-measurements:

2. Prepare the measurements
---------------------------

IsoFit and HeatFit read UTF-8 CSV, TXT and DAT files. If your data are in
Excel or AIF, export the pressure and uptake for the branch you want
as text. Check the values and units after conversion.

The first lines of the supplied file look like this.

.. literalinclude:: ../../examples/api/input-files/CO2_MOF-801_298.csv
   :lines: 1-8
   :language: text

* **Two columns** — Put pressure first and uptake second. Use commas
  or whitespace, a decimal point and no column headings.
* **Three columns** — Set ``data.columns`` to ``"P,q,error"``. Use commas
  and either omit the header or write it exactly as ``P,q,error``.
  Errors must be finite and nonnegative. They do not set the fit weights.
* **Temperature** — IsoFit can fit pressure and loading pairs without
  knowing the temperature. Leave ``temperature_K`` out and expect a
  warning. HeatFit needs the temperature of **every series**, with at
  least two distinct temperatures. Give positive values in kelvin.
  In a file, pair ``#temperature`` with ``#units_temperature K``.
* **Units** — Include pressure and uptake units when known. Missing
  labels produce warnings. AIM fits the numbers as supplied, so check
  that all HeatFit files use the same scales. Use each tag once.
  Values supplied in both the file and the case must agree.

.. _api-pressure-basis:

Which pressure did you measure?
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For absolute pressure set ``pressure_basis`` to ``"absolute"`` and give the
physical unit if known. For Dubinin–Astakhov, Klotz and Do–Do, also give the
saturation pressure at the measurement temperature in that same unit.
Use ``data.saturation_pressure`` or the file tag ``#sat_pressure``.

If your column already contains :math:`P/P_0`, use ``"relative"`` and
``"P/P0"`` in IsoFit. Values must lie between zero and one. Omit the
saturation pressure. A maximum below one by itself does not establish
that the pressure is relative. HeatFit requires absolute pressure.

3. Edit the JSON case
---------------------

Open ``isofit-example.json`` in a text editor. The template fits
SS-Langmuir and Toth to the same measurements.

.. literalinclude:: ../../examples/api/isofit-example.json
   :language: json

**What you need to set**

* Keep ``schema_version`` at ``1``. The ``module`` and field names are
  case-sensitive. Use double quotes for text and JSON numbers for
  numerical values.
* Under ``data``, change the file path, pressure basis, units and
  temperature to match your measurements. If the file supplies the
  units or temperature, you can omit those fields from the case.
  Remove any sample values that you cannot confirm.
* Run ``info = aim.capabilities();`` and choose ``models`` from
  ``info.isofit_models``. Name each model you want to keep.
  ``"Auto"`` alone retains the selected fit and a comparison table.

**What you can change or omit**

* Without ``solver``, IsoFit tries the available algorithms with uniform
  weighting and MultiStart off. This template selects one algorithm.
  Use :doc:`the IsoFit guide <isofit-api>` for initial guesses and bounds.
* Without ``outputs``, IsoFit requests all four exports shown above.
  To use a fit by run ID in a :doc:`connected workflow <workflow>`,
  include its temperature and units, keep ``"bliso"`` and add
  ``component`` and ``adsorbent`` inside ``data``.
  For this sample the values are ``"CO2"`` and ``"MOF-801"``.

.. _validate-own-case:

4. Validate before running
--------------------------

Start MATLAB in the AIM source folder and check the
:ref:`toolbox requirements <api-requirements>`. Change the path below
if you used a different study folder or case filename.

.. code-block:: matlab

   addpath('src')
   study = fullfile(fileparts(pwd),'my-study');
   file = fullfile(study,'isofit-example.json');
   review = aim.validate_case(file);
   disp(review.issues)
   disp(review.warnings)
   if review.valid
       disp(review.resolved.data)
       disp(review.resolved.candidates)
       disp(review.solver_starts)
   end

Check the file, units, observation count and models against your records.
For the supplied CSV, expect **35 measurements at 298 K** and **two
solver starts**. If validation fails, correct the case and repeat this
step. Validation alone creates no results folder.

.. dropdown:: What if validation fails?

   Read the field, error code and message in ``review.issues``.

   * ``AIM:MissingFile`` — Check the filename relative to the JSON
     file. A path that leaves the study folder can give ``AIM:InvalidPath``.
   * ``AIM:MissingMetadata`` — Supply the temperature for the HeatFit
     series or workflow component named in the message.
     If the case and the CSV disagree, resolve ``AIM:MetadataConflict``
     against the original measurement record.
   * ``AIM:InvalidRow`` — Check the reported line and the number of
     columns. For three columns, declare ``P,q,error``.
   * ``AIM:MissingSaturationPressure`` — Check the
     :ref:`pressure basis <api-pressure-basis>`. The largest pressure
     in a file does not establish the saturation pressure.

5. Run and inspect the fit
--------------------------

When the review matches your study, run this block in the same session.

.. code-block:: matlab

   if review.valid
       result = aim.run_case(file,review.review_id);
       disp(result.status)
       disp(result.issues)
       disp(result.warnings)
       disp(result.run_directory)
   end

If the data or settings changed, AIM can return ``AIM:StaleReview``.
Check the changes and validate again. For a completed run, keep the
study folder and ``result.run_id``. See :doc:`saved-results` to reopen
the fit and read its residuals.

.. _module-templates:

Templates for other studies
---------------------------

Copy a template into your study folder and replace its sample paths
and settings. The downloads contain the case only. Supply the measurements,
parameter files or bed configuration that the case refers to.

.. tab-set::

   .. tab-item:: HeatFit

      Download the :download:`Clausius–Clapeyron case <../../examples/api/heatfit-example.json>`
      or the :download:`Virial case <../../examples/api/virial-example.json>`.

      Use one file per temperature, at least two distinct temperatures,
      absolute pressure and common units. If the files omit temperature,
      list ``data.temperatures_K`` in the same order as ``data.files``.

      For Clausius–Clapeyron choose ``models`` and a
      ``reference_temperature_K`` that matches one series. Omit both
      fields for Virial and use strictly positive pressures and uptakes.
      Virial defaults to seven a coefficients and three b coefficients.

   .. tab-item:: MixPred

      Download the :download:`MixPred case <../../examples/api/mixpred-example.json>`.

      Choose ``IAST`` or ``EDSL``. Give the pressure range in Pa. If you
      omit point count or spacing, check the :doc:`grid defaults <api-reference>`
      in the review. Use at least two gases on the same adsorbent
      at a common temperature. For each gas, set its name, feed fraction,
      temperature and units (Pa and mol/kg). Supply a compatible
      :ref:`parameter file <bliso-format>` or a model with named
      coefficients. By default the feed fractions must sum to one.

   .. tab-item:: BreakLab

      Download the :download:`BreakLab case <../../examples/api/breaklab-example.json>`.

      Use **Save JSON** in :doc:`breaklab` to create a separate bed
      configuration called ``bed.json``. Put it beside your API case.
      The following complete case uses the temperature and duration
      saved in the bed configuration.

      .. code-block:: json

         {
           "schema_version": 1,
           "module": "BreakLab",
           "data": {"file": "bed.json"}
         }

      Pass the case file to MATLAB. To override a value for this
      run, add ``duration_s`` or ``feed_temperature_K`` at the top level.

   .. tab-item:: Connected workflow

      Download the :download:`workflow case <../../examples/api/workflow-example.json>`.

      Name one adsorbent and each gas. Select a compatible model and
      supply a new fit or a saved fit ID for each component. Include
      ``mixture``, ``breakthrough`` or both. Supply feed fractions for
      mixture prediction. Keep the carrier in the bed configuration.
      See :doc:`workflow` for the file and temperature checks.

The :ref:`example library <case-examples>` includes five JSON schemas
for checking field names and types. MATLAB also checks the files,
measurements and solver settings.
