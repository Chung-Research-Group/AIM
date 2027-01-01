AIM — Adsorption Integrated Modules
====================================

.. rst-class:: lead

**AIM** is an open-source set of MATLAB tools for adsorption studies.
You can fit an isotherm or estimate the heat of adsorption from your
measurements. With compatible fits for each gas, you can then predict
mixture uptake or simulate breakthrough in a fixed bed.

.. _start-here:

Choose how to use AIM
---------------------

.. grid:: 1 1 3 3
   :gutter: 3

   .. grid-item-card:: Desktop application
      :link: modules
      :link-type: doc

      Import measurements, choose settings and explore plots in the
      four module windows.

   .. grid-item-card:: Use AIM with agents
      :link: ai-assistants
      :link-type: doc

      Give your own AI agent the AIM skill. Ask it to prepare a
      case, compare fits and show you the results.

   .. grid-item-card:: MATLAB API
      :link: matlab-api
      :link-type: doc

      Prepare a case, run it from MATLAB and reopen the results
      by run ID.

:doc:`Getting started <getting-started>` explains which version to
install. If you already have measurements, see
:doc:`desktop input and output files <input-output>` or
:doc:`preparing your own API case <prepare-case>`.

.. _scientific-scope:

What can AIM calculate?
-----------------------

.. grid:: 2 2 4 4
   :gutter: 3
   :class-container: aim-module-grid

   .. grid-item-card:: IsoFit
      :link: isofit
      :link-type: doc

      Fit single-temperature adsorption isotherms with 13 model families,
      bounded nonlinear regression, multistart search, and automatic model
      selection.

   .. grid-item-card:: HeatFit
      :link: heatfit
      :link-type: doc

      Fit multi-temperature data and estimate isosteric heat using the
      Clausius–Clapeyron or virial formulation.

   .. grid-item-card:: MixPred
      :link: mixpred
      :link-type: doc

      Predict multicomponent equilibrium with extended dual-site Langmuir
      (EDSL) or ideal adsorbed solution theory (IAST).

   .. grid-item-card:: BreakLab
      :link: breaklab
      :link-type: doc

      Simulate nonisothermal, non-isobaric fixed-bed breakthrough for as many
      as five components.

The module guides cover the equations, parameter units and numerical
methods. For data from the AIM paper, see the :doc:`scientific examples
<examples>`.

.. toctree::
   :hidden:
   :maxdepth: 3

   getting-started
   modules
   Use AIM with agents <ai-assistants>
   matlab-api
   examples
   development
   citation

Citation and license
--------------------

If you use AIM in your research, please cite M. Hassan et al.,
*Computer Physics Communications* **319** (2026), 109944.
`doi:10.1016/j.cpc.2025.109944 <https://doi.org/10.1016/j.cpc.2025.109944>`_.
See the :doc:`full citation <citation>` or use the metadata in
`CITATION.cff <https://github.com/Chung-Research-Group/AIM/blob/main/CITATION.cff>`_.

AIM is distributed under the
`GNU General Public License version 2 only
<https://github.com/Chung-Research-Group/AIM/blob/main/LICENSE>`_.

Project links
-------------

* `Source repository <https://github.com/Chung-Research-Group/AIM>`_
* `Issue tracker <https://github.com/Chung-Research-Group/AIM/issues>`_
