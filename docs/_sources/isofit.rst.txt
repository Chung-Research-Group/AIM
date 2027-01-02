.. AIM Documentation documentation master file, created by
   sphinx-quickstart on Fri May 16 14:38:34 2025.
   You can adapt this file completely to your liking, but it should at least
   contain the root `toctree` directive.

IsoFit
===============================

**IsoFit** fits a pure-component isotherm at one temperature. Select
**Try example** to load 35 measurements of CO₂ uptake on MOF-801 at 298 K.

.. tab-set::

   .. tab-item:: Isotherm

      .. image:: _static/IsoFit.png
         :width: 100%
         :alt: IsoFit with data, model and solver controls on the left, a dual-site Langmuir curve and four parameter estimates on the right.

      Choose **DS-Langmuir**, set **Algorithm** to **Trust-region-reflective**
      and select **Fit Isotherm**. Turn on **Log X** to spread out the
      low-pressure points. **95% Confidence Band** shows the pointwise
      uncertainty in the fitted mean uptake. In this example the band is
      narrow enough to be hard to see behind the curve.

   .. tab-item:: Residuals

      .. image:: _static/IsoFit_residual.png
         :width: 100%
         :alt: Residuals against pressure on a logarithmic axis, with the zero line and the Statistics table below.

      Open **Residual** and select **Log X**. Points above the dashed
      line show where the model underestimates uptake. Points below it
      show where the model overestimates uptake. Open **Statistics** to
      check the RMSE, degrees of freedom and solver exit flag.

   .. tab-item:: Bounds

      .. image:: _static/IsoFit_settings.png
         :width: 820px
         :align: center
         :alt: Dual-site Langmuir editor showing the equation, parameter units, initial guesses and lower and upper bounds for both sites.

      Select **Edit initial guesses and bounds**. Enter each starting value
      within its bounds and select **Apply**. Select **Fit Isotherm** again
      to use the new settings.

**Parameters** lists the estimates, standard errors and units. Select
**Export parameters** to save the fit as a ``.bliso`` file. See the
:ref:`IsoFit video tutorial <IsoFit-label>` for the original interface.

Isotherm Models
-------------------------------

**IsoFit** supports the following isotherm models:

.. list-table:: IsoFit Isotherm Models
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
   * - Structural-Transition-Adsorption
     - :math:`y(P)=\left(\frac{1+b_{NP}P_{tr}}{1+b_{NP}P}\right)^{q_{NP,sat}} \left(\frac{1+b_{LP}P}{1+b_{LP}P_{tr}}\right)^{q_{LP,sat}}, \\ \sigma(P)=\frac{y^{s}}{1+y^{s}}, \\ q^{*}=(1-\sigma)\left(\frac{q_{NP,sat}b_{NP}P}{1+b_{NP}P}\right)+(\sigma)\left(\frac{q_{LP,sat}b_{LP}P}{1+b_{LP}P}\right)`
     - :math:`q_{NP,sat},\ b_{NP},\ q_{LP,sat},\ b_{LP},\ s,\ P_{tr}`
   * - Dubinin–Astakhov
     - :math:`x = P/P_0,\quad q = q_{sat} \exp\left[-\left(\frac{\ln(1/x)}{K}\right)^n\right]`
     - :math:`q_{sat},\ K,\ n`
   * - Klotz
     - :math:`x = P/P_0,\quad q = q_{sat} L(Kx,C,n)`
     - :math:`q_{sat},\ K,\ C,\ n`
   * - Do–Do
     - :math:`x = P/P_0,\quad q = q_{sat}\left[f L(x,K_1,\beta) + (1-f)\frac{K_2 x^\alpha}{1+K_2 x^\alpha}\right]`
     - :math:`q_{sat},\ f,\ K_{1},\ K_{2},\ \alpha,\ \beta`

Klotz and Do–Do share the layer term

.. math::
  L(z,C,n) =
  \begin{cases}
    \dfrac{Cz[1-(1+n)z^n+n z^{n+1}]}{(1-z)[1+(C-1)z-Cz^{n+1}]} & z \ne 1,\\[6pt]
    \dfrac{Cn(n+1)}{2(1+Cn)} & z = 1.
  \end{cases}

IsoFit uses the limit at :math:`z=1` to avoid division by zero. For Klotz
this occurs at :math:`Kx=1`. For Do–Do it occurs at saturation, :math:`x=1`.
The Do–Do expression applies when :math:`\beta \geq \alpha`. The fitter
returns zero loading when :math:`\beta < \alpha`.

---------------------------------------

Isotherm Fitting
-------------------------------

For :math:`N` measured pressure and uptake pairs :math:`(P_i,q_i)`, IsoFit
estimates the :math:`M` parameters :math:`\mathbf a` of the selected model
:math:`f` by minimizing the sum of squared residuals.

.. math::
  SSE = \min_{\mathbf a} \sum_{i=1}^N
  \left[w_i\left(q_i-f(P_i;\mathbf a)\right)\right]^2

**Uniform** weighting sets :math:`w_i=1`. **Biased** weighting sets
:math:`w_i=\bar q/q_i`, where :math:`\bar q` is the mean measured uptake.
This gives smaller uptakes more influence and requires nonzero uptakes
and a nonzero mean.

IsoFit fits the model with MATLAB's **lsqnonlin** solver. Use **Edit initial
guesses and bounds** to set the starting values and parameter limits.
When you select a single isotherm model, **Use MultiStart** tries 1,000
starting points and keeps the best solution found. This option requires
Global Optimization Toolbox.

Selecting **Auto** under **Isotherm model** disables **MultiStart**.
The redesigned workspace considers all 13 models when the pressure scale
is known and :math:`0 \leq P/P_0 \leq 1` for every observation. Otherwise,
it considers the other ten models. **Model Comparison** marks
Dubinin–Astakhov, Klotz and Do–Do as **Skipped** and gives the reason.
See :doc:`input-output` for the pressure settings.

IsoFit reports the root mean square error when :math:`N > M`.

.. math::
  RMSE = \sqrt{\frac{SSE}{N-M}}

**Auto** prefers the lowest RMSE among converged fits with :math:`N > M`.
For the same positive SSE, a model with fewer parameters has a lower RMSE.

IsoFit uses the same SSE in the coefficient of determination.

.. math::
  r^2 = 1 - \frac{SSE}{\sum_{i=1}^{N}(q_i-\bar q)^2}

The denominator uses unweighted uptake values for both weighting options.
If all measured uptakes are equal, :math:`r^2` is unavailable.

Reading the fit
~~~~~~~~~~~~~~~

At any one pressure, the 95% confidence band shows the uncertainty
in the fitted mean uptake. It doesn't predict where the next measurement
will fall or guarantee 95% coverage of the whole curve.

You may see a fitted curve without a band. This can happen if the
Jacobian is invalid or rank deficient, or if there are too few
measurements for the number of fitted parameters. Check the solver
messages, residuals and parameter bounds before reusing a fit.

**Auto** under **Isotherm model** compares models. Under **Algorithm**,
**Auto** tries the available solvers for the model you're fitting.
