.. AIM Documentation documentation master file, created by
   sphinx-quickstart on Fri May 16 14:38:34 2025.
   You can adapt this file completely to your liking, but it should at least
   contain the root `toctree` directive.

BreakLab
===============================

**BreakLab** simulates isothermal or nonisothermal breakthrough in a fixed
bed with one carrier gas and up to four adsorbing gases. Choose **CO2 / CH4 / He**
and select **Try example** to load the isothermal case shown here.

.. tab-set::

   .. tab-item:: Breakthrough

      .. image:: _static/BreakLab.png
         :width: 100%
         :alt: Breakthrough curves showing normalized outlet mole fractions over 1,500 seconds. The Results table below shows the corresponding values for He, CO₂ and CH₄.

      Select **Run**. In **Breakthrough**, choose **Normalized mole fractions**
      and **At the outlet**. CH₄ reaches the outlet before CO₂ in this case.
      The **Results** table follows the plot. To inspect a profile along
      the bed, switch to **Across the column** and move the time slider.

   .. tab-item:: Input

      .. image:: _static/BreakLab_input.png
         :width: 100%
         :alt: BreakLab Input tab with Adsorption isotherms selected, CO₂ parameters on the right and the current settings in Overview.

      Choose a row in **Input sections** to edit its settings on the right.
      Under **Adsorption isotherms**, select a gas and use **Import .bliso**
      to load a compatible fit from :doc:`isofit` or :doc:`heatfit`.
      Set the duration under **Numerical settings**. Select **Validate inputs**
      and check **Overview** or follow the issues listed in **Validation**.

      Single-site capacities, affinities and model exponents must be positive.
      Dual-site capacities and affinities can be zero for an unused site.
      The Quadratic and BET coefficients ``c`` must be nonnegative. The Temkin
      parameter ``theta`` can have either sign.

   .. tab-item:: Save results

      .. image:: _static/BreakLab_save.png
         :width: 480px
         :align: center
         :alt: Save BreakLab results dialog with normalized mole fractions selected for all three gases and CSV as the file format.

      Select **Save results** and choose CSV, Excel or tab-delimited text.
      Under **Contents**, choose **Displayed results table** to save just the
      rows and units shown in **Results**. Choosing a variable such as
      **Normalized mole fractions** saves all recorded times and column nodes
      for the selected gases.

.. _breaklab-resume:

Stopping and resuming a simulation
----------------------------------

When you select **Run**, BreakLab checks your inputs. If a value is
missing or invalid, you can still view and export the last results.
Once the inputs pass validation, the new simulation replaces them.

* If you stopped the simulation after the solver made progress, you
  can plot or export the partial results. To continue, keep the window
  open and select **Resume**. Restore any inputs you changed first.
  **Clear results** removes the data BreakLab needs to resume.
* If the solver stopped early, BreakLab shows any usable results it
  returned. Check the last time on the plot. Only a manual stop lets
  you resume.
* If the simulation failed before producing usable data, BreakLab
  reports the failure and leaves the plot empty.

The :ref:`BreakLab video tutorial <BreakLab-label>` shows the original
interface.

Mathematical Model
---------------------------------------------

The mathematical model of BreakLab is based on the following assumptions:

* The gas flow is axially dispersed and characterized by an axial dispersion coefficient.
* The gas phase is ideal.
* Pressure drop in the column is given by Ergun's equation.
* The steady state momentum balance is applicable.
* The adsorbent bed is uniform; the bed density, void fraction, and particle size are constant throughout the bed length.
* Thermal equilibrium exists between gas and solid phase.
* The heat transfer coefficient governing the heat transfer between column wall and bed is constant.
* The mass transfer resistance between solid and gas phase is governed by Linear Driving Force (LDF) model.
* Concentration, pressure and temperature can vary along the bed.
  The model treats each cross-section as uniform.

The material, energy and momentum balances are developed based on conservation of mass, energy, and momentum in the fixed bed, respectively.
The resulting balance equations are partial differential equations (PDEs) and consist of mole conservation of component :math:`i`, overall mass balance, conservation of total momentum and the total energy
of the system. The mathematical model of BreakLab including the balance equations, LDF, and Ergun equation is summarized in the table below. Please check the journal article for a more detailed discussion on BreakLab mathematical model.

.. list-table:: BreakLab Balance Equations
   :header-rows: 1
   :widths: auto

   * -
     - Expression
   * - Component mole balance
     - :math:`\varepsilon_{t}\left(\frac{\partial y_{i}}{\partial t} + \frac{y_{i}}{P}\frac{\partial P}{\partial t} - \frac{y_{i}}{T}\frac{\partial T}{\partial t} \right) = D_{ax} \frac{\varepsilon_{b} T}{P}\frac{\partial}{\partial z} \left(\frac{P}{T} \frac{\partial y_{i}}{\partial z}\right) - \frac{\varepsilon_{b} T}{P}\frac{\partial}{\partial z} \left(\frac{y_{i}vP}{T}\right) - \frac{\rho_{b,ads}RT}{P} \frac{\partial q_{i}}{\partial t}`
   * - Total mole balance
     - :math:`\frac{\partial P}{\partial t} = \frac{P}{T}\frac{\partial T}{\partial t} - \frac{\varepsilon_{b} T}{\varepsilon_{t}}\frac{\partial}{\partial z} \left(\frac{vP}{T}\right) - \frac{\rho_{b,ads}RT}{\varepsilon_{t}} \sum_{i\in I} \frac{\partial q_{i}}{\partial t}`
   * - Energy balance
     - :math:`\left(\rho_{b,ads}C_{p,ads} + \rho_{b,ads}C_{p,a}\sum_{i \in I} q_{i}\right)\frac{\partial T}{\partial t} = K_{z} \frac{\partial^{2}T}{\partial z^2} - \frac{C_{p,gas}\varepsilon_{b}}{R}\frac{\partial}{\partial z}(vP) + \rho_{b,ads} \left( \sum_{i \in I} \left(-\Delta H_{ads,i}\frac{\partial q_{i}}{\partial t}\right) - C_{p, a}T \sum_{i \in I}\frac{\partial q_{i}}{\partial t}\right) - \frac{2 h_{in}}{r_{in}} (T - T_{wall}) - \frac{C_{p,gas}\varepsilon_{t}}{R}\frac{\partial P}{\partial t}`
   * - Wall energy balance
     - :math:`\rho_{wall}C_{wall}\frac{\partial T_{wall}}{\partial t} = K_{z,wall} \frac{\partial^{2}T_{wall}}{\partial z^2} - \frac{2 h_{in} r_{in}}{(r_{out}^{2}-r_{in}^{2})}(T_{wall} - T) - \frac{2 h_{out} r_{out}}{(r_{out}^{2}-r_{in}^{2})}(T_{wall} - T_{a})`
   * - Linear Driving Force
     - :math:`\frac{\partial q}{\partial t} = k_{i}(q_{mix, i}^{*} - q_{i})`
   * - Ergun equation
     - :math:`- \frac{\partial P}{\partial z} = \left(\frac{150 \mu}{4r_{p}^{2}}\right) \left(\frac{1-\varepsilon_{b}}{\varepsilon_{b}}\right)^2v + \left(\frac{1.75 \rho_{gas}}{2r_{p}} \left(\frac{1-\varepsilon_{b}}{\varepsilon_{b}}\right) \right)v^{2}`


Total porosity :math:`\varepsilon_{t}` is calculated using the bulk and particle porosities, :math:`\varepsilon_{b}`, :math:`\varepsilon_{p}`,

.. math::
  \varepsilon_{t} =  \varepsilon_{b} + (1-\varepsilon_{b})\varepsilon_{p}

Axial dispersion coefficient :math:`D_{ax}` is calculated using,

.. math::
  D_{ax} = 0.7D_{m} + v_{0}r_{p}

Boundary Conditions
~~~~~~~~~~~~~~~~~~~~

BreakLab uses the Danckwerts boundary conditions (BCs) for dispersed plug flow system. The BCs are summarized in the table below.

.. list-table:: BreakLab Boundary Conditions
   :header-rows: 1
   :widths: auto

   * -
     - Inlet (:math:`z = 0`)
     - Outlet (:math:`z = L`)
   * - Mole fraction (:math:`y_{i}`)
     - :math:`D_{ax} \frac{\partial y_{i}}{\partial z}|_{z=0} = -v|_{z=0}(y_{0, i} - y_{i}|_{z=0})`
     - :math:`\frac{\partial y_{i}}{\partial z}|_{z=L} = 0`
   * - Temperature (:math:`T`)
     - :math:`K_{z} \frac{\partial T}{\partial z}|_{z=0} = -\varepsilon_{b}\rho_{gas}C_{p, gas}v|_{z=0}(T_{0} - T|_{z=0})`
     - :math:`\frac{\partial T}{\partial z}|_{z=L} = 0`
   * - Velocity (:math:`v`)
     - :math:`v|_{z=0} = v_{0}/\varepsilon_{b}`
     - None
   * - Pressure (:math:`P`)
     - :math:`P|_{z=0} = f^*(v|_{z=0})`
     - :math:`P|_{z=L} = P_{0}`
   * - Wall temperature (:math:`T_{wall}`)
     - :math:`T_{wall}|_{z=0} = T_{a}`
     - :math:`T_{wall}|_{z=L} = T_{a}`

\* here :math:`f` represents the Ergun equation. Only the velocity is specified at inlet and pressure is back calculated using Ergun equation.

Together the balance equations and BCs constitute the mathematical model of BreakLab.

Numerical Simulation
---------------------------------------------

The model equations are nondimensionalized to resolve the steep gradients in the adsorption processes and faster convergence. The scaling variables
used for nondimensionalization are as follows:

.. math::
  \overline{P} = \frac{P}{P_{0}},\quad \overline{T} =\frac{T}{T_{0}},\quad \overline{v} = \frac{v}{v_{0}}, \quad \overline{x_{i}} = \frac{q_{i}}{q_{i0}},
  \quad {\xi} = \frac{z}{L},\quad \tau = \frac{tv_{0}}{L}, \quad \overline{T_{wall}} = \frac{T_{wall}}{T_{0}}

The dimensionless equations are derived using the scaled variables above. BreakLab employs finite volume method (FVM) along with weighted essentially non-oscillatory (WENO) scheme
for spatial discretization of the above PDEs. Spatial discretization yields ordinary differential equations (ODEs). BreakLab uses MATLAB's built in stiff ODE solver *ode15s* for solving the systems of ODEs.

Breakthrough Simulation Input
-----------------------------

The table below summarizes all the input properties and parameters required for running a breakthrough simulation in BreakLab.

.. list-table:: BreakLab Inputs
   :header-rows: 1
   :widths: auto

   * - Parameters
     - Description
     - Units
     - Remarks
   * - :math:`T_{0}`
     - Feed gas temperature
     - :math:`K`
     - :math:`-`
   * - :math:`v_{0}`
     - Feed flow
     - :math:`m/s\\\mathrm{OR}\\\mathrm{std. }\quad cm^3/min`
     - For SCCM, BreakLab converts the standard flow at 273.15 K and
       101,325 Pa to the feed temperature and adsorption pressure, then
       divides by the column cross-sectional area.
   * - :math:`y_{0, i}`
     - Feed gas mole fraction of component :math:`i`
     - :math:`-`
     - :math:`-`
   * - :math:`MW_{i}`
     - Molecular weight of component :math:`i`
     - :math:`kg/mol`
     - :math:`-`
   * - :math:`D_{m}`
     - Molecular diffusivity of gas
     - :math:`m^{2}/s`
     - :math:`-`
   * - :math:`*K_{z}`
     - Thermal conductivity of gas
     - :math:`W/m/K`
     - :math:`-`
   * - :math:`*C_{p, gas}`
     - Specific heat capacity of gas
     - :math:`J/mol/K`
     - :math:`-`
   * - :math:`\mu`
     - Viscosity of gas
     - :math:`Pa\,s`
     - :math:`-`

   * - :math:`P_{0}`
     - Absolute pressure of adsorber column
     - :math:`Pa`
     - This pressure refers to the pressure at the outlet of column.
   * - :math:`L`
     - Length of adsorber column
     - :math:`m`
     - :math:`-`
   * - :math:`D_{col,in}`
     - Inner diameter of adsorber column
     - :math:`m`
     - Required in both operating modes. Used in the SCCM conversion.
   * - :math:`*D_{col,out}`
     - Outer diameter of adsorber column
     - :math:`m`
     - :math:`-`
   * - :math:`*K_{z,wall}`
     - Thermal conductivity of column wall
     - :math:`W/m/K`
     - :math:`-`
   * - :math:`*\rho_{z,wall}`
     - Density of column wall
     - :math:`kg/m^{3}`
     - :math:`-`
   * - :math:`*C_{p,wall}`
     - Specific heat capacity of column wall
     - :math:`J/kg/K`
     - :math:`-`
   * - :math:`*h_{in}`
     - Inside heat transfer coefficient
     - :math:`W/m^{2}/K`
     - For running adiabatic breakthrough simulations specify this equal to :math:`0.0`.
   * - :math:`*h_{out}`
     - Outside heat transfer coefficient
     - :math:`W/m^{2}/K`
     - For running adiabatic breakthrough simulations specify this equal to :math:`0.0`.
   * - :math:`*T_{wall}(z,0)`
     - Initial wall temperature
     - :math:`K`
     - Sets the initial temperature inside the column wall. During a nonisothermal
       simulation, the wall exchanges heat with the gas and the surroundings.
       Resuming a stopped run restores the saved wall temperature profile.
   * - :math:`*T_{a}`
     - Ambient temperature
     - :math:`K`
     - Both ends of the wall stay at this temperature.

   * - :math:`\rho_{b,ads}`
     - Bulk density of adsobent
     - :math:`kg/m^3`
     - :math:`-`
   * - :math:`D_{p}`
     - Diameter of adsorbent particles
     - :math:`m`
     - :math:`-`
   * - :math:`\varepsilon_{b}`
     - Bulk porosity of adsorbent bed
     - :math:`-`
     - :math:`-`
   * - :math:`\varepsilon_{p}`
     - Particle porosity of adsorbent particles
     - :math:`-`
     - In case of not knowing the particle porosity specify this as :math:`0.0`. In such case, BreakLab will assume bulk porosity :math:`\varepsilon_{b}` is equal to total porosity :math:`\varepsilon_{t}`.
   * - :math:`*C_{p,ads}`
     - Specific heat capacity of adsorbent
     - :math:`J/kg/K`
     - :math:`-`

   * - **Isotherm model parameters**
     - Isotherm parameters for the chosen isotherm model
     - :math:`-`
     - Supply one compatible loading model per adsorbing gas. Put the
       carrier first and omit its isotherm. See :ref:`parameter files <bliso-format>`.
   * - :math:`*\Delta H_{ads, i}`
     - Heat of adsorption of component :math:`i`
     - :math:`kJ/mol`
     - Supply the signed value. Exothermic adsorption has negative ΔH.
   * - :math:`*T_{ref}`
     - Reference temperature at which isotherm parameters are obtained.
     - :math:`K`
     - :math:`-`
   * - :math:`k_{i}`
     - Mass transfer coefficient of component :math:`i`
     - :math:`1/s`
     - :math:`-`

Note that parameters with :math:`*` are only required for non-isothermal breakthrough simulation.

Nomenclature
-------------

| :math:`P =` Absolute pressure of the gas :math:`(Pa)`
| :math:`\overline{P} =` Dimensionless pressure of gas :math:`(-)`
| :math:`T =` Absolute temperature of the gas :math:`(K)`
| :math:`\overline{T} =` Dimensionless temperature of gas :math:`(-)`
| :math:`T_{wall} =` Wall temperature :math:`(K)`
| :math:`\overline{T_{wall}} =` Dimensionless wall temperature :math:`(-)`
| :math:`y_{i} =` Gas mole fraction of component :math:`i` :math:`(-)`
| :math:`q_{i} =` Adsorption loading of component :math:`i` :math:`(mol/kg)`
| :math:`\overline{x_{i}} =` Dimensionless adsorption loading of component :math:`i` :math:`(-)`
| :math:`q_{i}^{*} =` Mixture equilibrium adsorption loading of component :math:`i`  :math:`(mol/kg)`
| :math:`L =` Adsorber column length :math:`(m)`
| :math:`\xi =` Dimensionless adsorber column length :math:`(-)`
| :math:`\overline{t} =` Time :math:`(s)`
| :math:`\tau =` Dimensionless time :math:`(-)`
| :math:`\varepsilon_{t} =` Total porosity of adsorbent particle :math:`(-)`
| :math:`\varepsilon_{b} =` Bulk porosity of adsorbent particle :math:`(-)`
| :math:`\varepsilon_{p} =` Particle porosity of adsorbent particle :math:`(-)`
| :math:`v =` Interstitial velocity :math:`(m/s)`
| :math:`v_{0} =` Superficial velocity of feed :math:`(m/s)`
| :math:`P_{0} =` Adsorption pressure :math:`(Pa)`
| :math:`T_{0} =` Temperature of feed gas :math:`(K)`
| :math:`y_{0, i} =` Mole fraction of component :math:`i` in feed :math:`(-)`
| :math:`\rho_{b, ads} =` Bulk density of adsorbent bed :math:`(kg/m^{3})`
| :math:`\rho_{gas} =` Density of gas :math:`(kg/m^{3})`
| :math:`\rho_{wall} =` Density of wall :math:`(kg/m^{3})`
| :math:`D_{ax} =` Axial dispersion coefficient :math:`(m^{2}/s)`
| :math:`D_{m} =` Molecular diffusivity of gas phase :math:`(m^{2}/s)`
| :math:`r_{p} =` Radius of adsorbent particles :math:`(m)`
| :math:`r_{in} =` Inside radius of adsorber column :math:`(m)`
| :math:`D_{col,in} =` Inside diameter of adsorber column :math:`(m)`
| :math:`D_{col,out} =` Outside diameter of adsorber column :math:`(m)`
| :math:`\mu =` Viscosity of gas phase :math:`(Pa . s)`
| :math:`K_{z} =` Thermal conductivity of gas :math:`(W/m/K)`
| :math:`K_{z,wall} =` Thermal conductivity of wall :math:`(W/m/K)`
| :math:`C_{p,ads} =` Heat capacity of adsorbent particles :math:`(J/kg/K)`
| :math:`C_{p,a} =` Heat capacity of adsorbed phase :math:`(J/mol/K)`
| :math:`C_{p,gas} =` Heat capacity of gas :math:`(J/mol/K)`
| :math:`C_{p,wall} =` Heat capacity of wall :math:`(J/mol/K)`
| :math:`\Delta H_{ads, i} =` Heat of adsorption of component :math:`i` :math:`(J/mol)`
| :math:`T_{ref} =` Reference temperature at which isotherm parameters are obtained :math:`(K)`
| :math:`T_{a} =` Surroundings or ambient temperature :math:`(K)`
| :math:`h_{in} =` Inside heat transfer coefficient :math:`(W/m^{2}/K)`
| :math:`h_{out} =` Outside heat transfer coefficient :math:`(W/m^{2}/K)`
| :math:`k_{i} =` Mass transfer coefficient of component :math:`i`  :math:`(1/s)`
