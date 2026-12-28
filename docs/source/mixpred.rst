.. AIM Documentation documentation master file, created by
   sphinx-quickstart on Fri May 16 14:38:34 2025.
   You can adapt this file completely to your liking, but it should at least
   contain the root `toctree` directive.

MixPred
===============================

**MixPred** predicts the uptake and adsorbed mole fraction of each gas
from its pure-component isotherm. Select **Try example** to load a feed
with equal mole fractions of CH₄ and CO₂.

.. tab-set::

   .. tab-item:: Uptake

      .. image:: _static/MixPred.png
         :width: 100%
         :alt: MixPred pressure grid and plot controls beside the CH₄ and CO₂ uptake curves and the results at each pressure.

      Choose **IAST** and **Log (exponents)**. Set the start to 0, the end
      to 6 and **Points** to 100. This gives 100 pressures from 1 to
      1,000,000 Pa. Select **Predict**, then turn on **Log X** and **Log Y**
      to see both curves. The ``x_`` columns in **Results** give the
      adsorbed mole fractions.

   .. tab-item:: Data

      .. image:: _static/MixPred_input.png
         :width: 100%
         :alt: The Data tab shows the CH₄ and CO₂ feed, the selected CO₂ isotherm, its equation and four editable DS-Langmuir coefficients.

      You can mix imported and manually entered isotherms in the same feed.

      1. Choose **Add component** to enter a gas manually. To add gases
         from :doc:`isofit` or :doc:`heatfit` files, open **Data** and
         choose **Import .bliso** next to the model list. Each file adds
         one component.
      2. In **Feed composition**, edit the component names and feed
         fractions. If the total differs from one, check **Preview** and
         select **Normalize** to apply the proposed fractions.
      3. In **Isotherm specification**, select a gas and its model. Check
         the equation and edit the **Value** column using the units shown.
         Changing the model clears only that gas's coefficients. Editing
         an imported gas leaves its original file unchanged.
      4. Choose **Predict** to update the results.

   .. tab-item:: Save results

      .. image:: _static/MixPred_save.png
         :width: 480px
         :align: center
         :alt: Save MixPred results dialog with file format, contents and gas selection above Save as.

      Select **Save results**, choose the gases and save uptake, adsorbed
      fractions or both as CSV, Excel or tab-delimited text. Choose
      **AIM mixture** (``.blmix``) to save pressure and uptake only.

See the :ref:`MixPred video tutorial <MixPred-label>` for the original
interface. The two prediction methods are described below.


Extended Dual-site Langmuir Model (EDSL)
---------------------------------------------

The extended dual-site Langmuir (EDSL) model is a generalization of the Langmuir model for multi-component mixture adsorption. The model is expressed as,

.. math::
  q_{mix,i}^{*} = \frac{q_{sat,1,i}b_{1,i}P_{i}}{1+\sum_{1}^{N}b_{1,j}P_{j}}
            + \frac{q_{sat,2,i}b_{2,i}P_{i}}{1+\sum_{1}^{N}b_{2,j}P_{j}}

where :math:`N` is the number of components involved; :math:`q_{sat,1,i}`, :math:`q_{sat,2,i}`, :math:`b_{1,i}`, :math:`b_{2,i}`, and :math:`P_{i}` are
the single or pure component Langmuir isotherm parameters and partial pressure of component :math:`i`, respectively. The pure component Langmuir isotherm parameters for
individual components can be obtained by fitting Langmuir isotherm model to the pure component isotherm data for the given component using either **IsoFit** or **HeatFit**.
Note that the EDSL model is thermodynamically consistent only when the saturation capacities for each component are equal.

.. math::
   q_{sat, 1, 1}=q_{sat, 1, 2}=q_{sat, 1, 3}= ... q_{sat, 1, N} \\
   q_{sat, 2, 1}=q_{sat, 2, 2}=q_{sat, 2, 3}= ... q_{sat, 2, N}

.. note::
   The EDSL model in **MixPred** is applicable only when the isotherm of each individual component is described using the Langmuir isotherm model.

Ideal Adsorbed Solution Theory (IAST)
---------------------------------------------

IAST is a thermodynamic framework to calculate the mixture isotherms using pure component isotherm. The IAST is based on three fundamental assumptions:

* The surface area of the adsorbent is equally accessible to all adsorbates.
* The adsorbed phase is an ideal solution.
* The adsorbent is homogeneous.

The solution of IAST involves nonlinear equations expressed through the reduced grand potential. For component :math:`i`, the reduced grand potential :math:`\psi_{i}^{*}` is

.. math::
   \psi_{i}^{*} = \int_{0}^{P_{i}^{*}} \frac{q_{i}^{*}(P)}{P} \,dP

where :math:`P_{i}^{*}` is the fictitious pressure and :math:`q_{i}^{*}` is the equilibrium loading of component :math:`i` as obtained from pure component isotherm model. The fictitious pressure :math:`P_{i}^{*}` is the pressure
for component :math:`i` at which it exerts the same reduced grand potential as the other components in the mixture. :math:`P_{i}^{*}` is related to partial pressure :math:`P_{i}` of component :math:`i` given as,

.. math::
   P_{i} = x_{i}\,P_{i}^{*} \qquad \mathrm{for}\, i=1,2,3,\ldots, N.

where :math:`N` is the number of adsorbing components in the mixture and :math:`x_{i}` is the adsorbed mole fraction of component :math:`i`. Note that,

.. math::
   \sum_{i}\,x_{i} = 1

IAST states that adsorption equilibrium is achieved when the reduced grand potential of each component is same,

.. math::
   \psi_{1}^{*} = \psi_{2}^{*} = \psi_{3}^{*} = ... \psi_{N}^{*}

In **MixPred**, the IAST equations above are solved for :math:`2N` unknowns, :math:`P_{i}^{*}` and :math:`x_{i}`. The mixture adsorption loading for each component is then calculated using

.. math::
   q_{tot} = \frac{1}{\sum_{i}^{N}\,\left(\frac{x_{i}}{q_{i}^{*}(P_{i}^{*})}\right)} \\
   q_{mix, i}^{*} = x_{i}\,q_{tot}

.. note::
   The IAST equations are highly non-linear and often extremely sensitive to the initial guess used. The solution can often be computationally expensive and time-consuming.
