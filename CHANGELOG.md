# Changelog

This changelog records notable changes to AIM (Adsorption Integrated Modules)
since [1.0.0], the reference release for the [original AIM paper].
The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

AIM follows [Semantic Versioning](https://semver.org/) (`MAJOR.MINOR.PATCH`).
Its public interface covers documented MATLAB functions, input file formats,
saved simulation configurations and exported data formats.

- **Major** releases introduce incompatible changes to that interface.
- **Minor** releases add backward-compatible functionality.
- **Patch** releases provide backward-compatible fixes.

Numerical corrections can change results even in a patch release. The
**Fixed** entries identify affected calculations and link to validation
results when available.

## [Unreleased]

## [1.1.0] — 2027-01-02

The [Windows installer](bin/README.md) (`bin/AIM_Installer_v_1.1.0.exe`)
includes all four desktop modules and downloads any missing MATLAB Runtime
R2025b components. For the MATLAB API and the `aim-adsorption` skill,
use the [source distribution](README.md#run-from-source).

### Added

- The AIM launcher opens each workspace in one click. Load an example,
  reopen recent input files from this session or access the documentation,
  tutorials and paper citation. Closing the launcher leaves open modules running.
- Each module brings inputs, results and export controls together in one
  window. After you edit an input, the results stay visible with a warning
  that they refer to earlier inputs.
- **MixPred** and **BreakLab** let you choose the results and gases
  to save in CSV, TXT or XLSX. MixPred also retains `.blmix` export.
- **IsoFit** and **HeatFit** show model equations, residuals,
  parameter estimates, standard errors and model comparisons. HeatFit also
  shows how the pressure multiplier varies with temperature.
- **MixPred** shows the proposed feed fractions before
  normalization and the actual pressure range for logarithmic grids.
- **MixPred** lets you combine manually entered components and imported
  `.bliso` files. In **Data**, select a gas to view its equation and
  edit its isotherm model and parameters without changing the original file.
- **BreakLab** opens and saves JSON configurations, links input
  checks to the relevant sections and displays outlet and column profiles.
- **BreakLab** can display and export partial results when you stop a run
  or the solver returns early. Use **Resume** after a manual stop to
  continue in the same window with the original inputs.
- **IsoFit** shows a 95% pointwise confidence band for the fitted mean loading
  at each measured pressure. Older fits still display their curves. Refit
  the data to see the band.
- **HeatFit** shows 95% pointwise confidence bands for the fitted isotherms
  and the isosteric heat of adsorption. On the isotherm plot, vertical limits
  show uncertainty in loading for a Clausius–Clapeyron fit. Horizontal limits
  show uncertainty in pressure for a virial fit.
- The [MATLAB API](tutorial/READme.md) runs individual modules and connected
  workflows. Use `aim.capabilities` to check available features,
  `aim.validate_case` to review inputs, `aim.run_case` to run a case and
  `aim.get_result` to reopen saved results. You can reuse earlier fits
  when predicting a mixture or simulating a breakthrough curve.
- The [AIM skill](.agents/skills/aim-adsorption/SKILL.md) helps your own AI
  agent prepare a case from measurements and flag missing or conflicting
  inputs. If you pass the review ID to `aim.run_case`, AIM checks for
  changes to the case, data or settings before it starts the calculation.
- Eight [comparison plots] show the simulated outlet compositions and
  temperatures before and after the **BreakLab** energy balance correction,
  alongside the measurements from Section 8.4 of the [original AIM paper].
- Contributors can run `buildtool check` and `buildtool test` from MATLAB.
  [Pull request checks] run the numerical tests on Linux and Windows with
  MATLAB R2025b and build the documentation.

### Changed

- Running or building AIM from source now requires MATLAB R2025a or newer.
  Use MATLAB Compiler R2025b to build the Windows installer for this version.
- To open a module directly from MATLAB, run `IsoFit`, `HeatFit`, `MixPred`
  or `BreakLab`. Remove the `Preview` suffix from development scripts.
- The desktop isotherm samples moved from `input-files/` to
  [examples/isotherm-data](examples/isotherm-data/). Copy the six
  [API examples](examples/api/) together with their own `input-files/` folder.
- The four workspaces show results to four or five decimal places and use
  scientific notation for small values. Exports use the full-precision data.
- **IsoFit** now requires a saturation pressure or an explicit relative
  pressure basis for Dubinin–Astakhov, Klotz and Do–Do. Auto skips those
  three models when the pressure scale is missing or out of range.
  Scripts using `Isotherm_fitting` with normalized data should pass 1 as
  the saturation pressure.
- **IsoFit** calculates standard errors at the selected solution, including
  in Auto and MultiStart runs. It uses analytical derivatives for all 13
  models and a scaled QR factorisation of the weighted Jacobian, saving
  an extra solver run.
- **HeatFit** accounts for measurements shared across the four stages of a
  Clausius–Clapeyron fit. Uncertainty in the reference isotherm and pressure
  multipliers now contributes to the uncertainty in both the heat estimate
  and the pooled isotherm. If a fitted value reaches a parameter bound,
  HeatFit warns and skips the confidence limits for that fit.
- **MixPred and BreakLab** use the same IAST solver and convergence criteria.
  If the solver fails, AIM identifies the pressure point where it stopped.
- The [user guide] now includes the equations, file formats and video
  tutorials for all four modules.

### Fixed

- **IsoFit** evaluates the Klotz and Do–Do layer equations and their
  derivatives at their finite limits, including Do–Do at saturation.
- AIF imports keep scientific notation such as `1e-04` in one column.
  Previously, the exponent could be read as the next measurement.
- **IsoFit and HeatFit** warn and omit the band when the Jacobian is rank
  deficient or too few observations remain to estimate the residual variance.
  The fitted curve remains available.
- **HeatFit** requires measurements at two or more distinct temperatures to
  estimate heat. With just one temperature, the Clausius–Clapeyron workflow
  keeps the loading fit.
- **HeatFit** checks for pressure multipliers that stall at their initial
  guesses. With Levenberg–Marquardt, a stalled fit could give an incorrect
  heat of adsorption and a misleading confidence interval.
- **HeatFit** skips empty temperature columns in the legend and keeps each
  label with its curve. In both fitting modules, **Reset** clears the curve
  and its band together.
- **MixPred and BreakLab** handle zero partial pressures without including
  absent components in the IAST iteration. The Toth grand potential retains
  accuracy near saturation, and AIM reports pressures outside the BET domain.
- **BreakLab** keeps the last results available for export when input
  validation prevents a run. Restoring the inputs of a manually stopped
  simulation also restores the **Resume** option.
- **BreakLab** rejects negative dual-site capacities and affinities and
  negative `c` values for Quadratic and BET isotherms before simulation.
- **BreakLab** starts the column wall at the specified initial wall
  temperature in nonisothermal simulations. Previously, the wall interior
  started at the feed temperature even when a different value was entered.
- **BreakLab** corrects pressure–temperature coupling, the thermal Péclet
  number and the Danckwerts inlet condition in the nonisothermal IAST and
  EDSL energy balances. Varying flow alone no longer creates a temperature
  gradient in an initially uniform bed. The [comparison plots] for the eight
  IAST cases in Section 8.4 show a maximum change of 0.502 °C in simulated
  outlet temperature. The time for the outlet CO₂ mole fraction to reach
  half its feed value shifted by at most 0.43 s.
- **BreakLab** avoids division by zero in the WENO flux calculation for
  nearly equal adjacent values and corrects the outlet Jacobian row for
  the first component.
- The Section 8.4 case `10cm3_1bar_25C_40` now runs for 1,600 seconds.
  The previous configuration stopped at 300 seconds.

## [1.0.0] — 2025-11-14

The first stable release corresponds to the methods, features and case
studies described by Hassan et al. in *Computer Physics Communications*
**319** (2026), [109944][original AIM paper].

Use the [1.0.0 source code] and [1.0.0 case study files] as the reference
when comparing later AIM results with Sections 8.1–8.4 of the paper.

[Unreleased]: https://github.com/Chung-Research-Group/AIM/compare/v1.1.0...main
[1.1.0]: https://github.com/Chung-Research-Group/AIM/compare/v1.0.0...v1.1.0
[1.0.0]: https://github.com/Chung-Research-Group/AIM/releases/tag/v1.0.0
[1.0.0 source code]: https://github.com/Chung-Research-Group/AIM/tree/v1.0.0/src
[1.0.0 case study files]: https://github.com/Chung-Research-Group/AIM/tree/v1.0.0/manuscript_data
[original AIM paper]: https://doi.org/10.1016/j.cpc.2025.109944
[comparison plots]: tests/BreakLab_Section_8.4_Reproduced_Updated_Energy_Balance/
[Pull request checks]: .github/CI.md
[user guide]: https://aim-adsorption.readthedocs.io/en/latest/
