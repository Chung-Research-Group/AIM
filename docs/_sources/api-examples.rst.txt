.. _matlab-examples:

Examples and downloads
======================

The :ref:`AIM source files <run-from-source>` include six cases in
``examples/api/``. Each JSON file reads measurements, isotherm parameters
or a bed configuration from the ``input-files/`` folder beside it.

To run the examples elsewhere, copy the whole ``examples/api/`` folder.
The individual downloads below contain only the JSON settings. You can
use them as :doc:`templates for your own data <prepare-case>`.

.. Keep links to the original six-case table working.

.. _id1:
.. _case-examples:
.. _six-runnable-matlab-cases:

Choose a study
--------------

The checks below use the results from MATLAB R2025b on Windows.

.. grid:: 1 1 2 2
   :gutter: 3

   .. grid-item-card:: IsoFit

      Which isotherm fits CO₂ on MOF-801 at 298 K more closely?
      Compare your results with :doc:`the two fits <isofit-api>`.

      +++
      :download:`isofit-example.json <../../examples/api/isofit-example.json>`

   .. grid-item-card:: HeatFit · Clausius–Clapeyron

      What heat describes uptake at three temperatures? The fitted
      ΔH was −25.77 kJ/mol. Check the solver trials for warnings.

      +++
      :download:`heatfit-example.json <../../examples/api/heatfit-example.json>`

   .. grid-item-card:: HeatFit · Virial

      How does heat vary with uptake? With seven a and three b
      coefficients, ΔH at zero uptake was −27.31 kJ/mol.

      +++
      :download:`virial-example.json <../../examples/api/virial-example.json>`

   .. grid-item-card:: MixPred

      Where does IAST extrapolate? For each gas in the equimolar
      CH₄ and CO₂ mixture, six pressures fell outside its measured range.

      +++
      :download:`mixpred-example.json <../../examples/api/mixpred-example.json>`

   .. grid-item-card:: BreakLab

      Did the isothermal simulation finish? Check that ``achieved_s``
      reaches 3. The desktop walkthrough uses 1,500 seconds.

      +++
      :download:`breaklab-example.json <../../examples/api/breaklab-example.json>`

   .. grid-item-card:: Connected workflow

      Can MixPred and BreakLab share the same fits? The CALF-20 study
      used 32 solver starts. Reusing both fits required no new starts.

      +++
      :download:`workflow-example.json <../../examples/api/workflow-example.json>`

The two cases that use BreakLab run for three seconds to check the
inputs. Extend the simulation to estimate breakthrough times.

.. _api-start:
.. _getting-started:
.. _review-the-inputs:

Run a case
----------

After :ref:`setting up MATLAB <api-requirements>`, run these commands
from the AIM folder. Replace ``mixpred-example.json`` with any filename
above. If you copied the examples elsewhere, set ``study`` to that folder.

.. code-block:: matlab

   study = fullfile(pwd,'examples','api');
   file = fullfile(study,'mixpred-example.json');
   review = aim.validate_case(file);
   disp(review.issues)
   disp(review.warnings)
   if review.valid
       disp(review.resolved)
   end

.. _fit-the-two-models:

Read the settings and warnings. If validation passed and the settings
are correct, run the following block.

.. code-block:: matlab

   if review.valid
       result = aim.run_case(file,review.review_id);
       disp(result.status)
       disp(result.issues)
       disp(result.run_directory)
   end

.. _reopen-the-result:

Check the :ref:`run status <api-status>` and keep the run ID. AIM saves
the example results in ``examples/api/aim-runs/``. To reopen a run, pass
the folder containing the JSON file to :ref:`aim.get_result <api-get-result>`.

.. code-block:: matlab

   saved = aim.get_result(result.run_id,study);

If you ran an earlier example from the AIM root, use that folder as
``study`` to reopen its :doc:`saved results <saved-results>`.

For help interpreting the results, see :doc:`IsoFit <isofit-api>`,
:doc:`HeatFit, MixPred and BreakLab <module-cases>` or the
:doc:`CALF-20 workflow <workflow>`.

.. _prepare-the-study:

Take the CO₂ example to another folder
--------------------------------------

Use these two downloads together if you want to keep the study outside
the AIM folder. Save them side by side in a new folder.

* :download:`Portable IsoFit case <../../.agents/skills/aim-adsorption/examples/isofit-example.json>`
* :download:`CO2_MOF-801_298.csv <../../examples/api/input-files/CO2_MOF-801_298.csv>`

Both case files are named ``isofit-example.json``. The portable copy
reads units and temperature from the CSV beside it. The version in
``examples/api/`` expects ``input-files/CO2_MOF-801_298.csv``. For the
portable copy, set ``study`` to your new folder and use
``file = fullfile(study,'isofit-example.json');`` in the commands above.

Version 1 case schemas
----------------------

A schema lists the fields a case can contain and the values they accept.
If you download the schemas, save all five in one folder. The workflow
schema looks for the other four by filename. The AIM repository already
keeps them together in ``tutorial/``.

* :download:`IsoFit <../../tutorial/isofit-case.schema.json>`
* :download:`HeatFit <../../tutorial/heatfit-case.schema.json>`
* :download:`MixPred <../../tutorial/mixpred-case.schema.json>`
* :download:`BreakLab <../../tutorial/breaklab-case.schema.json>`
* :download:`Workflow <../../tutorial/workflow-case.schema.json>`
