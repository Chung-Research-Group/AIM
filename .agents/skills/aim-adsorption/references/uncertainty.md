# Interpret IsoFit results

For each `item = result.models(k)`, inspect `item.status`, `item.error` and
`item.warnings`. When `item.fit` is empty, explain the failure and omit that
model from the ranking. For a saved summary, read the corresponding entry
in `models`. A completed run can still have failed algorithm trials or
unavailable confidence limits.

## Check fit quality

- Report the selected algorithm, exit flag, number of observations, parameter
  estimates with units, RMSE in uptake units and dimensionless R². Use
  `item.fit.trials` and `run.log` to explain `AIM:FailedTrial`.
- AIM's RMSE divides weighted residual sum of squares by residual degrees of
  freedom before taking the square root. R² uses the same numerator and the
  unweighted total variation. With constant uptake R² is undefined.
- The saved residual is **observed minus fitted** even with biased weighting.
  Positive residuals indicate underprediction. Check for runs of one sign,
  systematic errors near the knee and large errors at either end. Quote an
  actual pressure and residual when explaining a model preference.
- Read paired rows from `item.files.residuals` or `fits{k}.residuals`.
  If sorting for inspection, reorder all columns together. For normalized
  fits, `fits{k}.ci_predictor` is P/P₀ and the CSV retains input pressures.

## Check uncertainty separately

Read `item.fit.confidence.available`, `level`, `finite_pairs` and `reason`.
Check `jacobian_rank`, `degrees_of_freedom` and `active_bounds` against the
number of fitted parameters.

| Evidence | Interpretation |
|---|---|
| Full rank, positive residual degrees of freedom and finite limits | Report the number of usable pairs. A 95% pointwise interval estimates uncertainty in **mean uptake at one fixed pressure** under the local linear approximation. |
| `AIM:RankDeficientFit` or `AIM:InvalidJacobian` | Report the rank when known. Withhold uncertainty claims. The fitted curve can still be available. |
| `AIM:InsufficientDegreesOfFreedom` | There are too few observations to estimate residual variance. State that RMSE and confidence limits are unavailable. |
| `AIM:ActiveBounds` or unusually large parameter standard errors | Name the affected coefficients. Explain that the linear approximation may be unreliable, even with finite limits and a good fit. |

A pointwise band gives neither simultaneous coverage of the entire curve
nor a prediction interval for a future observation. Keep `null` and `NaN` as
unavailable. Never draw a zero-width band in their place. Use the engine's
limits for reporting. Parameter standard errors and fitted-mean standard
errors describe different quantities.
