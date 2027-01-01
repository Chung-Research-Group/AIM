# Choose and compare candidates

## Start from the intended use

Use the requested models when provided. For an open-ended comparison, explain
the shortlist using the observed pressure range, curvature and intended use.
Inspect the data before choosing. Query `aim.isotherm_models('IsoFit')` for
accepted names. The no-argument call returns the smaller mixture-model list.

| Observation or goal | Candidate and check |
|---|---|
| Uptake rises and approaches a plateau | `SS-Langmuir` gives a two-parameter baseline. If the plateau is poorly sampled, discuss weak evidence for the saturation capacity. |
| Systematic curvature remains around the knee | `Toth` adds a shape parameter. At `n = 1` its equation reduces to SS-Langmuir. Check whether the added freedom improves residuals over a meaningful range. |
| A second uptake region appears | Consider `DS-Langmuir`. Check that both sites are identifiable. Exchanging the two parameter pairs leaves the predicted loading unchanged. |
| The user requests a transition or a pressure-normalized model | Inspect its equation and parameter definitions in `src/isotherm_fit_opt.m` and `src/+aim/+fit/isofit_parameters.m`. Confirm the relevant pressure scale and limits. |

These are starting points. An improved empirical fit alone cannot establish
the number of physical sites or an adsorption mechanism.

## Compare on equal terms

- Use the same observations, units and weighting for all models in a ranking.
  State any difference in solver settings. `Uniform` minimizes squared uptake
  residuals. `Biased` multiplies each residual by mean uptake divided by observed
  uptake, increasing the influence of small values. It requires nonzero
  observations and a nonzero mean.
- Model `Auto` retains one fit. Inspect `item.fit.comparison` for failed or
  skipped candidates and their reasons. If all coefficients, bands or exports
  are needed, list each model explicitly.
- Compare AIM RMSE, R², parameter count, rank, active bounds and residual trends.
  Mark inconclusive comparisons when differences are small relative to noise
  or identification is weak. Name the best supported fit within the measured
  range and specify what evidence would be needed for extrapolation.

## Hand off to MixPred

Check `item.fit.mixpred.compatible` and `reason`, then check the requested
mixture method. A `.bliso` file alone establishes neither suitability nor units.

- The compatibility flag checks AIM's mixture-model list, parameter signs,
  known temperature, absolute pressure in Pa and uptake in mol/kg. Keep the units, temperature
  and measured range with the exported file.
- **Extended Langmuir** requires `SS-Langmuir` or `DS-Langmuir` for every
  component. A Toth fit can pass the general compatibility check and still
  be ineligible for this method.
- **IAST** can accept a compatible Toth fit. Inspect the pure-component
  predictions across the pressures the calculation will need. Fictitious
  pure-component pressures can extend beyond the measurements.
- A prediction also needs compatible pure-component data for the other
  gases on the same adsorbent at the mixture temperature, a feed composition
  and a pressure grid. Keep alternative fits of one gas separate from the
  list of physical components. See [MixPred cases](modules.md#mixpred) for
  the pressure grid and checks on exported coefficients.
