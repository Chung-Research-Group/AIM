.. _how-agents-use-the-matlab-api:

MATLAB API
==========

Use the same calculations as the AIM desktop app from a MATLAB script
or the Command Window. A *case* describes the study, including the data
files, models and settings. You can supply a JSON file or a MATLAB
structure.

Start with :doc:`preparing your own case <prepare-case>` if you have
measurements, or :doc:`open a saved run <saved-results>` if you
already have results.

.. _api-requirements:
.. _what-you-need:

Set up MATLAB
-------------

Use the :ref:`AIM source folder <run-from-source>` with MATLAB R2025a or
newer. The standalone installer runs the desktop app only. IsoFit and
HeatFit need Optimization Toolbox. MultiStart also needs Global
Optimization Toolbox. MixPred and BreakLab can use existing coefficients
without either toolbox.

Set **Current Folder** to the AIM folder. Add only ``src`` to the path
and check which modules and fitting options are available.

.. code-block:: matlab

   addpath('src')
   info = aim.capabilities();
   disp(info.modules)
   disp(info.fitting_available)

If MATLAB can't find the command, check that your copy of AIM includes
``src/+aim/capabilities.m``. Run ``which aim.capabilities`` to see
which copy MATLAB uses.

.. _from-your-question-to-a-saved-fit:

Choose a command
----------------

.. list-table::
   :header-rows: 1
   :widths: 39 61

   * - Command
     - Use it to
   * - :ref:`aim.capabilities <api-capabilities>`
     - Check available models, solvers and toolbox support.
   * - :ref:`aim.validate_case <api-validate>`
     - Review measurements, units, defaults and warnings before starting a calculation.
   * - :ref:`aim.run_case <api-run>`
     - Run the case and save the results. Pass the review ID to catch changed inputs.
   * - :ref:`aim.get_result <api-get-result>`
     - Reopen the summary and locate the exports using the run ID and study folder.

.. _what-to-check-in-the-answer:
.. _using-aim-with-an-ai-assistant:

Run your first study
--------------------

Follow :doc:`the IsoFit walkthrough <isofit-api>` to compare two models
for CO₂ on MOF-801 at 298 K. For a different study, choose from the
:doc:`six examples and downloads <api-examples>`.

When you :doc:`use AIM with your own agent <ai-assistants>`, the agent
can run these same commands. Ask for the case file and the run ID.
You can then check the :ref:`run status <api-status>`, read the
:doc:`saved files <saved-results>`
or repeat the calculation yourself.

.. toctree::
   :hidden:
   :maxdepth: 2

   prepare-case
   api-examples
   IsoFit <isofit-api>
   HeatFit, MixPred and BreakLab <module-cases>
   Connected workflows <workflow>
   saved-results
   api-reference
