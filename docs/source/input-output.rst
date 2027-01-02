.. _input-and-output-data-files:

Desktop input and output files
==============================

The desktop app opens measurements directly. IsoFit and HeatFit can
read text files, Excel workbooks and AIF files. You can fit a single
isotherm in desktop IsoFit without supplying a temperature.

**Using an API case?** IsoFit and HeatFit read text files. IsoFit
warns if the temperature is missing. HeatFit needs a temperature
in kelvin for every series.
See :doc:`prepare-case` and :doc:`saved-results`.

.. image:: _static/scheme.png
   :width: 700
   :alt: Measured isotherms enter IsoFit and HeatFit. Compatible fits supply MixPred and BreakLab.
   :align: center

.. _input-file:

Desktop input files
-------------------

IsoFit and HeatFit accept ``.csv``, ``.txt``, ``.dat``, ``.xlsx`` and
Adsorption Information Format (``.aif``) files. For a text file, put the
metadata above the observations. Use one tag and value per line. List
pressure first and uptake second, separated by spaces, tabs or a comma.

.. code-block:: text

    #units_pressure Pa
    #units_loading mol/kg
    #units_temperature K
    #temperature 298
    1.0     0.0017917972
    2.0     0.0035043503
    3.0     0.005368788
    4.0     0.0074401408
    5.0     0.008703644
    6.0     0.0103347517

* For spreadsheets, use the first two columns of the first sheet. Put each
  metadata tag and its value in one cell or in adjacent cells.
* For AIF files, include ``_adsorp_pressure`` and ``_adsorp_amount`` in
  the first loop. AIM reads only that loop. To fit another branch, put
  its measurements in a separate file.
* HeatFit needs a temperature for every file. Use the same pressure
  and uptake units for all temperatures.

Dubinin–Astakhov, Klotz and Do–Do use relative pressure
:math:`x=P/P_0`. Before you fit one of these models, check **Pressure
data** in IsoFit and compare the displayed range with your measurements.

* For **Absolute pressure**, supply the saturation pressure at the measurement
  temperature in the same units as the pressure column. Enter it in IsoFit
  or give a single ``#sat_pressure`` value in a text file or spreadsheet.
  Use a decimal point in text files, for example ``#sat_pressure 10.5``.
  In AIF files all values in the ``_adsorp_p0`` column must agree. Editing
  the pressure unit clears the previous saturation pressure. Enter it
  again in the new unit.
* For a column already containing :math:`P/P_0`, select **Relative (P/P₀)**
  or specify ``P/P0`` as the pressure unit in the file. IsoFit uses a fixed
  scale of 1 and leaves the values unchanged.

The range must satisfy :math:`0 \leq x \leq 1`. A maximum pressure below
one in a physical unit such as bar can still represent absolute pressure.
Check the pressure basis even when the fit looks good. The confidence
limits treat the supplied saturation pressure as fixed.

.. list-table:: Metadata tags and AIF fields
   :header-rows: 1
   :widths: auto

   * - Description
     - Text file or spreadsheet
     - AIF
   * - Pressure unit
     - #units_pressure
     - _units_pressure
   * - Gas adsorption uptake unit
     - #units_loading
     - _units_loading
   * - Saturation pressure
     - #sat_pressure
     - _adsorp_p0
   * - Temperature value
     - #temperature
     - _exptl_temperature
   * - Temperature unit
     - #units_temperature
     - _units_temperature

You can open any CSV file in
`examples/isotherm-data <https://github.com/Chung-Research-Group/AIM/tree/main/examples/isotherm-data>`_
in IsoFit. For HeatFit, choose files for the same gas and adsorbent at
different temperatures.

To prepare your own file, copy an example with the same format. Replace
the measurements and update the units and temperature to match your data.

.. _bliso-format:

Parameter exports and compatibility
-----------------------------------

Select **Export parameters** to save a ``.bliso`` file. Each row gives
a parameter estimate followed by ± and its standard error. This example
shows a DS-Langmuir fit to CO₂ on CALF-20 in HeatFit. The reference
temperature was 298 K.

.. code-block:: text

   Isotherm Model: DS-Langmuir

   Reference Temperature: 298

   Isotherm fit RMSE: 0.057232557875998208
   Isotherm fit r^2: 0.99905447639121314
   dH fit RMSE: 0.00977616659457144

   Parameters
   q_sat_1    2.7520200624973032 ± 0.020767444268601436
   b_1        0.00078236381918547022 ± 2.1337963943844456e-05
   q_sat_2    3.0438402588459543 ± 0.024607275746147027
   b_2        5.1131300406961458e-06 ± 1.8267727499736933e-07
   dH         -40.939555318101839 ± 0.58881072684320956

For models that need a saturation pressure, IsoFit records the pressure
scale in the file. A Clausius–Clapeyron file gives the signed value of
``dH`` in kJ/mol. HeatFit plots −ΔH, so the negative value in this
example appears above zero on the graph. A Virial file gives the
coefficients and the heat at zero uptake, ``dH_inf``.

Keep the model name, parameter order and ``.bliso`` extension unchanged.
MixPred and BreakLab require absolute pressure in Pa and uptake in mol/kg.
Check which models your mixture calculation accepts.

* IAST accepts SS-Langmuir, DS-Langmuir, their Langmuir-Freundlich
  versions, Quadratic, Temkin, BET, Sips and Toth.
* Extended Langmuir accepts only SS-Langmuir and DS-Langmuir.

Neither method can use Virial, the structural-transition model or the
three relative-pressure models. For a nonisothermal BreakLab simulation,
also supply a signed heat and reference temperature for each adsorbing gas.

Save a mixture prediction or simulation
---------------------------------------

In :doc:`mixpred`, choose **Save results** and select the gases and
quantities you want. CSV, Excel and tab-delimited text can include
uptake, adsorbed fractions or both. The AIM mixture file (``.blmix``)
contains pressure and uptake.

In :doc:`breaklab`, **Save JSON** stores the simulation inputs.
Use **Save results** for the computed data. You can save the displayed
outlet table or export a selected variable at all recorded times and
column nodes as CSV, Excel or tab-delimited text.
