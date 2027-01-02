# HeatFit, MixPred and BreakLab

Follow [case preparation and validation](case-preparation.md). Replace
the sample inputs below with the user's files and conditions. See
`tutorial/module-cases.md` in the AIM checkout for worked examples.
For an authorized run with a valid review use
`result = aim.run_case(file,review.review_id)`. Resolve exports against
`result.run_directory`. Use `result.models(k).files` for fits and `result.files`
for mixture or breakthrough results. Preserve the source data, case and run
directory. For a stale review, inspect the changes before validating again.

## HeatFit

```json
{
  "schema_version": 1,
  "module": "HeatFit",
  "method": "Clausius-Clapeyron",
  "data": {
    "files": ["input-files/CO2_273.csv", "input-files/CO2_298.csv"],
    "component": "CO2",
    "adsorbent": "MOF-801",
    "pressure_basis": "absolute",
    "pressure_unit": "Pa",
    "uptake_unit": "mol/kg",
    "temperatures_K": [273, 298]
  },
  "models": ["SS-Langmuir"],
  "reference_temperature_K": 298
}
```

- Use one gas and adsorbent, at least two distinct temperatures, absolute
  pressure and common units. Follow the [measurement format](isofit.md#assemble-the-request).
  Match temperatures to files in order. Check `review.resolved.data.series`.
  A missing temperature in any file needs a value from `data.temperatures_K`.
  If a unit label is missing, report that AIM cannot verify that scale.
- For `Clausius-Clapeyron`, list `models` and choose a reference matching
  exactly one file. The scalar `fit.heat.dH` is signed in kJ/mol.
  The plot shows −ΔH.
  Inspect stage flags and bounds. The pooled fit score uses fitted pressure
  multipliers. The displayed curve uses multipliers predicted from heat.
- For a Virial case, set `method` to `Virial` and omit `models` and
  `reference_temperature_K`. Require positive pressure and uptake.
  Report the heat curve and zero-uptake limit separately. Isotherm
  limits run along the pressure axis. Avoid comparing log-pressure RMSE
  with uptake RMSE.
- A missing heat interval or a missing estimate needs an explanation. Keep
  such fields unavailable. Use the reported sign and units when exporting.

## MixPred

```json
{
  "schema_version": 1,
  "module": "MixPred",
  "method": "IAST",
  "pressure": {"start_Pa": 1, "end_Pa": 100000, "points": 100, "spacing": "log"},
  "components": [
    {"name": "CH4", "feed_fraction": 0.5, "temperature_K": 298,
     "pressure_unit": "Pa", "uptake_unit": "mol/kg", "file": "input-files/CH4.bliso"},
    {"name": "CO2", "feed_fraction": 0.5, "temperature_K": 298,
     "pressure_unit": "Pa", "uptake_unit": "mol/kg", "file": "input-files/CO2.bliso"}
  ]
}
```

If omitted, AIM uses 100 points and `linear` spacing (`log` below
1 Pa). Report the resolved grid and proceed. Supply at least two gases on the same
adsorbent at the same temperature, with absolute Pa and mol/kg.
Check the adjacent fit summary or HeatFit reference temperature before
asking the user for conditions. Keep the summary with its parameter file.
For manual input replace `file` with `model`
and named `parameters`. Give each gas a `pressure_range_Pa` pair only when
the measured bounds are known. Without them AIM warns that it cannot
check extrapolation. Use `EDSL` only with SS- or DS-Langmuir.
Check `IAST` coverage at the fictitious pressures.

Feed fractions must sum to one unless the user requests `normalize: true`.
Check `review.resolved.data.composition` before running. Report
`mixture.max_closure_error`, component extrapolation and unknown ranges.

## BreakLab

```json
{
  "schema_version": 1,
  "module": "BreakLab",
  "data": {"file": "input-files/bed.json"}
}
```

Point `data.file` to a separate native BreakLab JSON configuration.
An isothermal bed can omit the thermal tail of `ColBed`. Inner diameter
is required for SCCM or nonisothermal operation. Missing trailing
`NumPar` tolerances use AIM defaults. Keep the positions of all other entries.
Only override `duration_s` (whole seconds) or `feed_temperature_K` at the
top level when requested. The default export is `outlet`. Include it if
requesting `profiles`. Check `review.profile_bytes_estimate`. Confirm the
carrier first, gases in order, transport and bed properties, feed basis, heat
signs, thermal mode, wall and ambient temperatures, nodes and requested
seconds. Estimate resources from the review before a long run. Keep studies
sequential. Never derive missing bed properties from an equilibrium prediction.

Compare `simulation.requested_s` with `achieved_s`. A manual stop with
`can_resume` allows `resume_from` set to the prior run ID under the same study.
Validate unchanged inputs before resuming. Preserve the earlier run. The
outlet CSV spans segments and a profile file covers only its own segment.
Treat an early numerical return as partial and non-resumable. If there are
no usable samples, report failure. Never substitute a prior simulation.
