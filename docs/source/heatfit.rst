.. AIM Documentation documentation master file, created by
   sphinx-quickstart on Fri May 16 14:38:34 2025.
   You can adapt this file completely to your liking, but it should at least
   contain the root `toctree` directive.

HeatFit
===============================

**HeatFit** estimates the isosteric heat of adsorption from isotherms at
two or more distinct temperatures. To reproduce this Virial fit, select
**Try example** to load CO₂ measurements at 273, 298 and 323 K.

.. tab-set::

   .. tab-item:: Virial fit

      .. image:: _static/HeatFit.png
         :width: 100%
         :alt: HeatFit with three a and three b coefficients selected. The Virial curves for 273, 298 and 323 K appear above the fitted coefficients and their standard errors.

      Choose **Virial** under **Heat estimation model**. Set both
      **a coefficients** and **b coefficients** to 3, then select
      **Estimate Heat**. In **Isotherm**, turn on **Log X** to see the
      low-pressure data. The Virial model fits pressure at each measured
      uptake, so the 95% confidence band extends horizontally.

   .. tab-item:: Heat

      .. image:: _static/HeatFit_heat.png
         :width: 100%
         :alt: The Virial heat curve falls to about 25.64 kJ/mol near 1.6 mol/kg and then rises. The shaded confidence band widens at high uptake.

      Open **Heat of adsorption** to see how the fitted heat varies with
      uptake. The last row of **Parameters** gives ΔH at zero uptake
      (−27.40 kJ/mol here). The plot shows −ΔH, so the curve starts near
      +27.40 kJ/mol. The shading shows the 95% pointwise confidence band.

   .. tab-item:: Bounds

      .. image:: _static/HeatFit_settings.png
         :width: 820px
         :align: center
         :alt: Virial coefficient editor with initial guesses and lower and upper bounds for a₀ through a₂ and b₀ through b₂.

      Set the coefficient counts before opening **Edit initial guesses and
      bounds**. Changing either count resets the Virial guesses and bounds.
      The first three rows control the heat coefficients and the last three
      control the offsets. Select **Apply**, then **Estimate Heat** to refit.

Select **Export parameters** to save a ``.bliso`` file. If BreakLab
needs to calculate how uptake changes with temperature, export a
compatible Clausius–Clapeyron fit. It includes a reference temperature
and the signed heat of adsorption, ΔH.

A Virial fit gives pressure and heat at a given uptake. MixPred and
BreakLab need to calculate uptake at a given pressure, so they can't
use a Virial file as an isotherm. The
:ref:`HeatFit video tutorial <HeatFit-label>` shows the original interface.

A fit can converge even when HeatFit can't estimate the confidence
limits. Check **Messages** for warnings, then look at the isotherm and
heat plots separately. A band on one plot doesn't guarantee a band on
the other.

Clausius-Clapeyron Equation
---------------------------------------------

The Clausius-Clapeyron is a thermodynamic relationship which expresses the relationship between pressure and temperature for phase change processes.
For adsorption processes, the Clausius-Clapeyron equation is given as,

.. math::
  \left. \frac{\partial(\ln P)}{\partial T} \right|_q = \frac{-\Delta H_{ads}}{RT^{2}}

where :math:`R` is the general gas constant. For Clausius-Clapeyron implementation in **HeatFit** we assume that the :math:`\Delta H_{ads}` is independent of temperature and
pressure. The assumption yields the following form:

.. math::
  \ln\left(\frac{P_{ref}}{P}\right) = \frac{-\Delta H_{ads}}{R}\left(\frac{1}{T}-\frac{1}{T_{ref}}\right)

where :math:`P_{ref}`, :math:`T_{ref}`, :math:`P`, and :math:`T` are the adsorption pressure and temperatures for the reference and given states, respectively.
Note that both reference and given state correspond to the same adsorption loading :math:`q`. Let :math:`f` be the function representing isotherm model then,

.. math::
  q = f(T, P)=f(T_{ref}, P_{ref})

Assuming :math:`f_{ref}` be the isotherm model fitted at reference temperature, we have

.. math::
  q = f(T, P)=f_{ref}(P_{ref})

The value of :math:`P_{ref}` can be substituted using the Clausius-Clapeyron equation shown above such that,

.. math::
  q = f(T, P)=f_{ref}\left(P\times\exp{\left(\frac{-\Delta H_{ads}}{R}\left(\frac{1}{T}-\frac{1}{T_{ref}}\right)\right)}\right)

The utility of the above equation is that it allows us to predict the loading at different temperatures and pressures using the isotherm model fitted at reference condition.
Additionally, if we have pressure-loading data at different temperatures and an isotherm model fitted at the reference conditions we can also fit for :math:`\Delta H_{ads}`.


**HeatFit** uses the method of Ga *et al.* [#Ga]_ to estimate
:math:`\Delta H_{ads}`. AIM uses MATLAB's **lsqnonlin** in four stages.

1. Fit the isotherm at the reference temperature.
2. Estimate the pressure multiplier for each other temperature.
3. Fit :math:`\Delta H_{ads}` to the multipliers.
4. Refit the selected isotherm to the pooled measurements.

Step 1: Isotherm Fitting at Reference Temperature
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Like **IsoFit**, the isotherm fitting at reference temperature is performed for the chosen isotherm model using non-linear regression.
Currently, **HeatFit** supports the following isotherm models:

.. list-table:: HeatFit Isotherm Models
   :header-rows: 1
   :widths: auto

   * - Isotherm Models
     - Isotherm Expression
     - Parameters
   * - Langmuir
     - :math:`q = \frac{q_{sat} b P}{1 + b P}`
     - :math:`q_{sat},\ b`
   * - Dual-site Langmuir
     - :math:`q = \frac{q_{sat,1} b_{1} P}{1 + b_{1} P} + \frac{q_{sat,2} b_{2} P}{1 + b_{2} P}`
     - :math:`q_{sat,1},\ b_{1},\ q_{sat,2},\ b_{2}`
   * - Langmuir-Freundlich
     - :math:`q = \frac{q_{sat} b P^{n}}{1 + b P^{n}}`
     - :math:`q_{sat},\ b,\ n`
   * - Dual-site Langmuir-Freundlich
     - :math:`q = \frac{q_{sat,1} b_{1} P^{n_{1}}}{1 + b_{1} P^{n_{1}}} + \frac{q_{sat,2} b_{2} P^{n_{2}}}{1 + b_{2} P^{n_{2}}}`
     - :math:`q_{sat,1},\ b_{1},\ n_{1},\ q_{sat,2},\ b_{2},\ n_{2}`
   * - Quadratic
     - :math:`q = q_{sat}\left(\frac{b P + 2c P^{2}}{1 + b P + c P^{2}}\right)`
     - :math:`q_{sat},\ b,\ c`
   * - Temkin
     - :math:`u = \frac{bP}{1+bP},\quad q = q_{sat}\left[u + \theta u^2(u-1)\right]`
     - :math:`q_{sat},\ b,\ \theta`
   * - BET
     - :math:`q = \frac{q_{sat} b P}{(1 - c P)(1 - c P + b P)}`
     - :math:`q_{sat},\ b,\ c`
   * - Sips
     - :math:`q = \frac{q_{sat} (b P)^{1/n}}{1 + (b P)^{1/n}}`
     - :math:`q_{sat},\ b,\ n`
   * - Toth
     - :math:`q = \frac{q_{sat} b P}{\left(1 + (b P)^n\right)^{1/n}}`
     - :math:`q_{sat},\ b,\ n`


For :math:`N` measurements at the reference temperature, HeatFit
estimates the :math:`M` parameters :math:`\mathbf a` of the isotherm
:math:`f_{ref}` by minimizing the sum of squared residuals.

.. math::
  SSE = \min_{\mathbf a} \sum_{i=1}^N
  \left[w_i\left(q_{i,exp} - f_{ref}(P_i;\mathbf a)\right)\right]^2

Here :math:`P_i` and :math:`q_{i,exp}` are the measured pressure and
uptake. As in :doc:`isofit`, **Uniform** uses :math:`w_i=1` and **Biased**
uses :math:`w_i=\overline{q_{exp}}/q_{i,exp}`.

Use **Edit initial guesses and bounds** to set starting values and parameter
limits. In the redesigned workspace, select **Clausius-Clapeyron** or
**Virial** under **Heat estimation model** to enable **Use MultiStart**.
This option requires Global Optimization Toolbox. It tries 1,000 starting
points for the isotherm or Virial fit. Selecting **Auto** disables **MultiStart**.

HeatFit computes the root mean square error when :math:`N > M`.

.. math::
  RMSE = \sqrt{\frac{SSE}{N-M}}

**Auto** first selects an isotherm using the uptake RMSE at the reference
temperature. After refitting that isotherm across temperatures, HeatFit
compares its pooled uptake RMSE with the Virial RMSE for :math:`\ln P`.
These errors are on different scales. Changing uptake units can change
the selected method. Select a method explicitly when comparing fits across units.

HeatFit computes the coefficient of determination using the same SSE
and the unweighted variation in uptake.

.. math::
  r^{2} = 1 - \frac{SSE}{\sum_{i=1}^{N} (q_{i,exp} - \overline{q_{exp}})^2}

where :math:`\overline{q_{exp}}` is the mean experimental uptake at the reference temperature.

Step 2: Fitting the pressure multipliers
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Let :math:`Z` count the temperature series with usable data and
:math:`N_j` count the valid pairs in series :math:`j`. HeatFit fixes
:math:`\theta_j=1` at the reference temperature. For each other series,
it holds the reference parameters :math:`\hat{\mathbf a}_{ref}` fixed
and estimates one multiplier from the unweighted uptake residuals.

.. math::
  \hat\theta_j = \underset{\theta_j}{\operatorname{argmin}}
  \sum_{i=1}^{N_j}
  \left[q_{ij}-f_{ref}(P_{ij}\theta_j;\hat{\mathbf a}_{ref})\right]^2

To keep the stopping tolerance consistent across uptake units, HeatFit
divides the residuals in each series by its largest absolute measured
uptake. It leaves an all-zero series unscaled. This constant factor
preserves the relative weights of the observations. HeatFit restores
the original uptake units when reporting the fit error.

For Levenberg–Marquardt, HeatFit scales the multiplier Jacobian and uses
an initial damping factor of 1. If the solver returns the initial multiplier,
HeatFit checks whether a small change within the bounds reduces the residual
sum of squares. It rejects a stalled fit when a nearby value improves it.
Auto can then use another successful algorithm. If no valid fit remains,
HeatFit stops before estimating heat or its confidence interval.

Step 3: Fitting for :math:`\Delta H_{ads}`
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The Clausius–Clapeyron equation predicts the pressure multiplier at
temperature :math:`T_j`. All temperatures are in kelvin.

.. math::
  \theta_{j, pred} = \exp\left(\frac{-\Delta H_{ads}}{R}\left(\frac{1}{T_{j}}-\frac{1}{T_{ref}}\right)\right)

HeatFit chooses :math:`\Delta H_{ads}` by minimizing the differences
between the fitted and predicted multipliers.

.. math::
  SSE = \min_{\Delta H_{ads}} \sum_{j=1}^{Z}\left(\hat\theta_{j} - \theta_{j, pred}\right)^{2}

The RMSE for this step measures discrepancies in dimensionless multipliers.

.. math::
  RMSE = \sqrt{\frac{SSE}{Z}}

Step 4: Refitting the pooled isotherm
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

HeatFit scales each pressure by the multiplier fitted in step 2,
:math:`P'_{ij}=P_{ij}\hat\theta_j`. It then fits the selected model
again using all valid pairs :math:`(P'_{ij},q_{ij})`. This step uses
the weighting rule from step 1 with the pooled data. The final isotherm
parameters and uptake RMSE come from this fit.

For the plotted curves, residuals and confidence bands, HeatFit uses
the same final parameters with the pressures :math:`P_{ij}\theta_{j,pred}`
predicted from step 3. If these multipliers differ from the fitted ones,
the residuals on the plot can give a different RMSE. **Statistics** lists
both sets of multipliers.

---------------------------------------------

Virial Equation
---------------------------------------------

The Virial equation is given as,

.. math::
  \ln P = \ln q^{*} + \frac{1}{T}\sum_{i=0}^{m-1}a_{i} (q^{*})^{i} + \sum_{j=0}^{n-1}b_{j} (q^{*})^{j}

where :math:`a_{i}` and :math:`b_{j}` are the Virial fitting parameters also known as Virial coefficients. :math:`m` and :math:`n` refers to the number of Virial parameters
:math:`a_{i}` and :math:`b_{j}`, respectively. In contrast with the isotherm models discussed earlier, Virial equation expresses the pressure
as a function of adsorption loading :math:`q^{*}` and temperature :math:`T`. Moreover, the same set of Virial parameters :math:`a_{i}` and :math:`b_{j}` are simultaneously
used to describe the isotherm data at different temperatures. The isosteric heat of adsorption :math:`Q_{st}(q^{*})` is a function of adsorption loading given as,

.. math::
  Q_{st}(q^{*}) = -R\sum_{i=0}^{m-1}a_{i}(q)^{i}

The isosteric heat of adsorption for the infinite dilution :math:`Q_{st}^{0}` (i.e. for very low adsorption loading) is expressed as,

.. math::
  Q_{st}^{0} = -R\ a_{0}

where :math:`a_{0}` is the first Virial coefficient. Note the relationship between :math:`Q_{st}` and :math:`\Delta H_{ads}` is,

.. math::
  Q_{st} = -\Delta H_{ads}

Hence, unlike Clausius-Clapeyron approach, the :math:`\Delta H_{ads}` can be directly obtained after fitting the Virial equation to
the isotherm data.

Virial Equation Fitting
~~~~~~~~~~~~~~~~~~~~~~~

In the case of Virial equation, **HeatFit** uses non-linear regression by minimizing the :math:`(SSE)` function:

.. math::
  SSE = \min_{a_{k}, b_{k}} \sum_{i}^N \left(\ln (P_{i, exp}) - f(q_{i, exp}^{*}, T_{i}; \{a_{k}\}_{0}^{m-1} \{b_{k}\}_{0}^{n-1})\right)^{2}

where :math:`N` is the total number of data points, :math:`P_{i,exp}`\, :math:`q_{i,exp}^{*}`, and :math:`T_{i}` are the experimental
pressure, experimental adsorption loading, and temperature values for the given data point :math:`i`, respectively. :math:`f` is the Virial equation; :math:`a_{k}`, :math:`b_{k}`
refers to the :math:`k^{th}` Virial coefficient, :math:`m` and :math:`n` are the total number of Virial coefficient :math:`a` and :math:`b`, respectively.

The Virial fit uses positive pressure and uptake pairs with uniform weights
in the HeatFit workspace. Both fit statistics use the natural logarithm
of pressure, :math:`y_i=\ln P_{i,exp}`.

.. math::
  RMSE = \sqrt{\frac{SSE}{N-M}},\qquad
  r^2 = 1 - \frac{SSE}{\sum_{i=1}^N (y_i-\bar y)^2}

Here :math:`M=m+n` counts all Virial coefficients and :math:`\bar y`
is the mean of the log pressures. RMSE requires :math:`N>M`, and
:math:`r^2` requires nonzero variation in log pressure.

.. note::
  Fitting multi-temperature isotherm data using Virial equation can be challenging as the same set
  of Virial parameters :math:`a_{i}` and :math:`b_{j}` are simultaneously used to describe the isotherm data. Hence, it is important to use as few parameters as possible.
  The GUI features of **HeatFit** enable users to quickly try different numbers and combinations of Virial parameters. We advise the user to start with a few parameters,
  gradually increasing the number of parameters while also keeping the check on standard errors and RMSE values, until no significant
  improvement in RMSE is observed and the standard errors are also reasonable. Please note that parameter values with high standard error indicate overfitting and
  are unreliable.


.. rubric:: Footnotes

.. [#Ga] S. Ga, N. An, C. Joo and J. Kim, “pyAPEP: An all-in-one software
   package for the automated preparation of adsorption process simulations,”
   *Computer Physics Communications* **291** (2023), 108830.
   `doi:10.1016/j.cpc.2023.108830 <https://doi.org/10.1016/j.cpc.2023.108830>`_.
