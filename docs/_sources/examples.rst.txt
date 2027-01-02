.. _examples-and-publication-data:

Scientific examples
===================

For a desktop example, select **Try example** in a module. The
:doc:`module guides <modules>` show how to reproduce the plots.
You can also :doc:`compare isotherms with your own AI agent <ai-assistants>`
or :doc:`run a supplied case in MATLAB <api-examples>`.

Publication data
----------------

The ``manuscript_data`` directory contains inputs used for case studies in the
associated AIM article. It includes CSV isotherm datasets, saved ``.bliso``
parameter files, mixture-prediction data, and BreakLab configuration files.

To reproduce a case from the article, use
`AIM 1.0.0 <https://github.com/Chung-Research-Group/AIM/tree/v1.0.0>`_
and its matching input files. Later versions include
`numerical corrections <https://github.com/Chung-Research-Group/AIM/blob/main/CHANGELOG.md>`_
that can change the results.

1. Download the source archive for version 1.0.0 and extract it so the
   companion files stay together.
2. Select the module named by the case-study directory.
3. Import the provided data or configuration through that module's interface.
4. Record the AIM version or commit, MATLAB or Runtime version, operating
   system and any changed parameters with exported results.

Browse the
`manuscript data <https://github.com/Chung-Research-Group/AIM/tree/v1.0.0/manuscript_data>`_
or read the
`data README <https://github.com/Chung-Research-Group/AIM/blob/v1.0.0/manuscript_data/README.md>`_.

Reproducibility checklist
-------------------------

* Keep raw inputs separate from exported or transformed files.
* Preserve units and component order exactly as entered.
* Save fitted isotherm parameters used by MixPred or BreakLab.
* Report solver warnings, convergence failures and unavailable confidence limits.
