.. _use-aim-with-an-ai-assistant:

Use AIM with your own AI agent
==============================

Enter prompts in your AI agent's workspace, outside the AIM desktop
app. AIM provides the **aim-adsorption** skill, a set of instructions
that tells your agent how to prepare a study and check the results.

You can :doc:`prepare a case with your own data <prepare-case>` or
:ref:`try the CO₂ example <prompts-to-try>` with the supplied measurements.

.. _set-up-a-study:
.. _give-your-agent-the-aim-skill:

Give your agent the skill
-------------------------

Open the :ref:`AIM source folder <aim-source-setup>` in your agent's
workspace. Select ``aim-adsorption`` if your agent supports skills.
Otherwise, ask it to read ``.agents/skills/aim-adsorption/SKILL.md``
and follow the links for your module.

.. dropdown:: What if my agent can't find the skill or run MATLAB?

   * **Skill missing.** Check that you opened the AIM folder containing
     ``src`` and ``examples/api/``. The ``.agents`` folder may be hidden.
     Ask the agent to open the path above and name the file it read.
   * **Files only.** The agent can prepare a case and give you the
     :doc:`MATLAB commands <isofit-api>`. Ask it to mark any checks
     it couldn't run.
   * **Chat only.** Share the skill instructions, relevant guides from
     the skill's ``references`` folder and your measurements or saved
     results. The agent can explain the files you share.

.. _how-your-agent-works-with-aim:

How the agent uses AIM
----------------------

With :ref:`MATLAB and Optimization Toolbox <api-requirements>`, your
agent can use the :doc:`MATLAB API <matlab-api>` to run the same
calculations as the desktop app. You can review the inputs before
fitting and check the answer against AIM's files afterwards.

.. rst-class:: aim-study-flow

1. **Your request** The agent uses the skill to prepare a case with
   your data, models and settings.
2. **AIM in MATLAB** AIM checks the case. You can then ask your agent
   to run the fit.
3. **Saved results** The agent can read the files to answer another
   question without repeating the fit.

.. _prompts-to-try:
.. _try-a-prompt:

Compare two isotherms
---------------------

Which model fits CO₂ uptake on MOF-801 better, Toth or SS-Langmuir?
Can you use that model with Extended Langmuir in MixPred?

1. Check the data
~~~~~~~~~~~~~~~~~

.. code-block:: text
   :class: aim-prompt

   Use the AIM skill to validate examples/api/isofit-example.json
   for CO₂ on MOF-801 at 298 K. Show me the source file, units, number of
   measurements, models and warnings. Stop before fitting.
   If you cannot run MATLAB, tell me what remains unchecked.

AIM should find **35 measurements** in
``examples/api/input-files/CO2_MOF-801_298.csv``. Pressure is absolute in
Pa and uptake is in mol/kg. Both SS-Langmuir and Toth should use uniform
weights.

Ask for the **review ID** returned by :ref:`aim.validate_case <api-validate>`.
If validation fails, correct the reported input and repeat this step.

2. Fit and compare
~~~~~~~~~~~~~~~~~~

.. code-block:: text
   :class: aim-prompt

   Run the reviewed case with its review ID. Compare the residuals,
   RMSE and available 95% pointwise confidence bands. Which of the
   two models can I use with Extended Langmuir? Give me the run ID
   and the files behind your answer.

When the agent passes the review ID to :ref:`aim.run_case <api-run>`,
AIM checks for changes to the inputs. If AIM reports ``AIM:StaleReview``,
review the changed case before fitting.

**Reference results from MATLAB R2025b.** Toth gave the smaller root
mean square error (0.01848 mol/kg versus 0.04537 mol/kg for SS-Langmuir).
Both fits returned 95% pointwise confidence limits at all 35 pressures.
See the :doc:`IsoFit walkthrough <isofit-api>` for the full comparison.

.. figure:: _static/isofit-mof801-residuals.svg
   :width: 730px
   :align: center
   :alt: Residuals at 35 pressures. At 300,000 Pa, SS-Langmuir overestimates uptake by 0.0998 mol/kg and Toth by 0.0311 mol/kg.

   CO₂ on MOF-801 at 298 K. Each point shows measured uptake minus
   fitted uptake. Points below zero indicate overestimation.

**Which fit can you use in MixPred?** Of the two, only SS-Langmuir
works with Extended Langmuir. Both models are eligible for IAST. A
mixture prediction also needs compatible fits for the other gases,
feed fractions and a pressure range.

.. _check-the-evidence:

3. Check the answer
~~~~~~~~~~~~~~~~~~~

.. code-block:: text
   :class: aim-prompt

   Reopen that run. At 300,000 Pa, how much does each model
   overestimate uptake? Show me the rows from both residual files.
   Do not run the fit again.

The **run ID** and study folder (``examples/api/`` for this example)
let the agent reopen the
:doc:`saved results <saved-results>` with
:ref:`aim.get_result <api-get-result>`. Check the ``residual`` column
in ``SS-Langmuir_residuals.csv`` and ``Toth_residuals.csv``. At that
pressure the reference residuals are −0.0998 and −0.0311 mol/kg,
respectively.

Check ``summary.json`` for :ref:`status and warnings <api-status>`.
If the run is partial, ask which models succeeded and which results
are missing before comparing them.

Try another study
-----------------

For your own data, give the agent the file path, pressure basis and
any known gas, adsorbent, temperature and units. If you only need an
IsoFit curve, the agent can proceed without a temperature and report
the warning. HeatFit needs a temperature for every file.
See :doc:`preparing your own case <prepare-case>` for a prompt you
can adapt. The examples below
use the :ref:`supplied cases <case-examples>`.

.. tab-set::

   .. tab-item:: HeatFit

      .. code-block:: text
         :class: aim-prompt

         Use the AIM skill to run examples/api/heatfit-example.json.
         Report the signed heat of adsorption, its uncertainty and
         any failed solver trials. What does the sign mean?

      Check the individual trials even if the fit completes. In the
      R2025b example one trial reached the solver limit and two converged.

   .. tab-item:: MixPred

      .. code-block:: text
         :class: aim-prompt

         Run examples/api/mixpred-example.json with the AIM skill.
         Which IAST pressures fall outside the measured range for each gas?
         Show me the coverage report.

      Check each gas separately. IAST can require pure-component
      pressures beyond the measured range.

   .. tab-item:: BreakLab

      .. code-block:: text
         :class: aim-prompt

         Use the AIM skill to run examples/api/breaklab-example.json.
         Compare the final recorded time with the requested duration
         and show me the outlet data. Did either gas break through?

      The three-second example checks that the simulation runs.
      A longer run may be needed to observe breakthrough.

   .. tab-item:: Connected study

      .. code-block:: text
         :class: aim-prompt

         Review examples/api/workflow-example.json with the AIM skill.
         Which fit will each gas use in MixPred and BreakLab?
         Wait for my approval before running the study.

      The :doc:`CALF-20 workflow <workflow>` shows how to reuse
      saved fits at a different set of pressures. Keep the run ID,
      gas and adsorbent labels and compatible ``.bliso`` file for each fit.
