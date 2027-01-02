# Prepare and execute an IsoFit case

## Locate AIM

Use a trusted AIM source checkout that contains `src/+aim/validate_case.m` and
`src/+aim/run_case.m`. In a repository skill, go up three directories from the
skill folder to reach the checkout. For a separately installed skill, locate
the user's AIM source or ask for it. Use MATLAB R2025a or newer with Optimization
Toolbox. The Windows GUI installer alone cannot run saved cases.

Add only the checkout's `src` directory to the MATLAB path. Check
`which('aim.validate_case')` and `which('aim.run_case')` when several checkouts
exist. Keep the study folder off the MATLAB path. Use a full path to the case
so MATLAB can run from a trusted location.

## Assemble the request

Start with [case preparation](case-preparation.md). See
`tutorial/isofit-case.schema.json` and `tutorial/isofit-api.md` in the
checkout for details. To reproduce the portable example, copy
`examples/api/input-files/CO2_MOF-801_298.csv` from AIM and
[the skill example](../examples/isofit-example.json) to the same study folder.
It reads units and temperature from the CSV and selects one solver.
For a user's own data, record known `data.component` and `data.adsorbent`
and include user-confirmed conditions explicitly.

- Use `schema_version` 1, `module` `IsoFit` and list `models` explicitly
  to retain every fit. Model `Auto` alone keeps one winner.
  The API accepts a JSON file or a scalar MATLAB structure. Data paths in a
  structure start at MATLAB's current folder. In JSON they start at the case
  directory. Use a relative path inside that directory, without `..`.
- Use a single CSV, TXT or DAT file. For `P,q` (the default), put pressure
  first and uptake second. Use commas or whitespace and omit the header.
  If the file includes a third column of reported errors, explicitly set
  `data.columns` to `P,q,error`. Use commas and either omit the header or
  use `P,q,error` exactly. Errors must be finite and nonnegative. The
  solver uses the chosen weighting independently of this column.
  Use a decimal point and preserve row order and pairing. For other formats,
  use the GUI or a verified conversion with the source retained.
- Record known `pressure_unit`, `uptake_unit` and positive `temperature_K`
  under `data`. The file tags are `#units_pressure`, `#units_loading`,
  `#temperature` and `#units_temperature K`. If the temperature is absent
  from both sources, warn and continue the standalone fit. Leave missing
  unit labels unspecified. Changing a label does not convert any numbers.
- Set `data.pressure_basis` explicitly. Use `absolute` for physical pressures.
  Dubinin-Astakhov, Klotz and Do-Do then require `data.saturation_pressure`
  or `#sat_pressure` in the pressure unit at that temperature. For already
  normalized observations, use `relative` and `P/P0` with values in [0, 1].
  Omit saturation pressure in that case.
- Use `review.resolved.candidates` for parameter names and units. An override
  in `parameters` specifies `model`, `name` and one or more of `guess`, `lower`
  and `upper`. Combine changes for a parameter in a single entry. Check
  the full resolved bounds and guess before fitting.
- If `solver` is omitted, AIM uses `auto`, `Uniform` weighting and MultiStart
  off. `solver.algorithm` accepts `trust-region-reflective`, `levenberg-marquardt`,
  `interior-point` or `auto`. Algorithm `auto` tries three algorithms per
  eligible model. `solver.multistart` needs Global Optimization Toolbox,
  uses 1,000 starts per algorithm and only works with named models.
  Record the resolved `seed` for repeatability.
- Select `outputs` from `parameters`, `residuals`, `pointwise_ci` and `bliso`.
  The first three are CSV tables. Omitting `outputs` saves all four.

## MATLAB workflow

Use the [validation commands](case-preparation.md#validate-and-present-the-case).
Compare `review.resolved.data.observations` and `pressure_range` with the
file. Check `review.resolved.candidates` for skipped models and bounds.
Continue only for an authorized fit with a valid review.

```matlab
[result,fits] = aim.run_case(file,review.review_id);
disp(result.status)
disp(result.issues)
disp(result.run_directory)
for k = 1:numel(result.models)
    item = result.models(k);
    disp(item.name)
    disp(item.status)
    disp(item.error)
    disp(item.warnings)
    if ~isempty(item.fit)
        disp(item.fit)
    end
end
```

A valid run creates `aim-runs/<run ID>/`. Read `summary.json` and `run.log`.
Resolve each `item.files` entry against `result.run_directory`. Keep the original
data and study case. The saved `request.json` retains the study's relative data
path, so copying it alone into another directory can break reproducibility.

## Resolve issues

| Signal | Action |
|---|---|
| `needs_input` | Read the issue field, code and message. Correct the specific problem before fitting. |
| `AIM:InvalidRow` or `AIM:InvalidMetadata` | Inspect the reported line. Preserve missing observations and ambiguous decimals for clarification. |
| `AIM:MissingSaturationPressure` | Ask for P₀ and its unit at the specified temperature, or confirmation that the column already holds P/P₀. |
| `AIM:StaleReview` | Compare the data and settings with the previous review. Validate the intended case again. |
| `AIM:MissingToolbox` | Identify the missing capability and provide a draft if execution is unavailable. |
| `partial` or `failed` | Inspect individual errors, trial causes and the log. Retain successful results and distinguish a failed export from a failed fit. |
