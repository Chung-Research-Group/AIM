Development and validation
==========================

Requirements
------------

* MATLAB R2025a or newer
* MATLAB Test and Optimization Toolbox for the CI test configuration
* MATLAB Compiler only when packaging a standalone application

.. _api-source:

Source organization
-------------------

Add only ``src`` to the MATLAB path. If you're changing a calculation
or file format, start with the function that the module calls.

* IsoFit calls ``aim.fit.run_isofit``.
* HeatFit calls ``aim.fit.run_heatfit``.
* MixPred calls ``aim.predict_mixture``.
* BreakLab calls ``aim.breaklab.simulate_breakthrough``.

When the desktop app needs a new function, check that ``AIM_Build.prj``
includes it.

The four :doc:`public MATLAB commands <api-reference>` are in ``src/+aim/``.
Their internal functions in ``src/+aim/+api/`` prepare inputs, pass
results between modules and write the output files. The desktop build
excludes these commands and the internal package. Both interfaces use
the calculation functions listed above.

Checks
------

Run these checks from the repository root.

.. code-block:: matlab

   buildtool check
   buildtool test

Pull requests run repository hygiene checks, MATLAB Code Analyzer on Linux,
and numerical tests on Linux and Windows. All MATLAB checks use R2025b.
The required checks and artifact policy are documented in
`.github/CI.md <https://github.com/Chung-Research-Group/AIM/blob/main/.github/CI.md>`_.

Build these docs locally
------------------------

.. code-block:: console

   python -m pip install -r docs/requirements.txt
   sphinx-build -W --keep-going -b html docs/source docs/_build/html

Read the Docs uses the same pinned dependencies and treats warnings as build
failures. Its configuration is stored in ``.readthedocs.yaml`` at the
repository root.

Edit the reStructuredText pages in ``docs/source/``. For the three
MATLAB guides, edit the Markdown files in ``tutorial/``. Sphinx uses
MyST to include those files on the website, so you only need to
change the text once.

When linking between guides, use the filename, such as ``workflow.md``.
For a download, start the path with ``./`` or ``../``. Keep the five
schema filenames unchanged. The workflow schema uses those names to
find the other four.

Check the pages and downloads in ``docs/_build/html/`` before copying the
generated site to ``docs/`` for GitHub Pages. Leave ``docs/source/``,
``docs/requirements.txt`` and ``.nojekyll`` in place. After publication,
check the navigation, examples and MATLAB requirements on both GitHub
Pages and Read the Docs.

Contributing a fix
------------------

Keep scientific changes small enough to review independently. Add a regression
test that fails before the fix, state the governing invariant or expected
result, and report any numerical or performance impact in the pull request.
