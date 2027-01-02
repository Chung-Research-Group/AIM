# Run HeatFit, MixPred and BreakLab from MATLAB

Choose an example below to estimate the heat of adsorption, predict
mixture uptake or simulate a breakthrough curve. You can run each one
from MATLAB without opening the desktop app. All four AIM modules accept
a version 1 JSON case file or a MATLAB structure.

The examples use the AIM source files and MATLAB R2025b. To fit data,
you'll need Optimization Toolbox. MultiStart also needs Global Optimization
Toolbox. For a single temperature, see the [IsoFit guide](isofit-api.md).
To use fitted isotherms in MixPred and BreakLab, follow the
[CALF-20 example](workflow.md).

| File | What it runs | Format |
|---|---|---|
| [heatfit-example.json](../examples/api/heatfit-example.json) | Clausius–Clapeyron with a 298 K reference | [HeatFit schema](./heatfit-case.schema.json) |
| [virial-example.json](../examples/api/virial-example.json) | Virial on the same three isotherms | [HeatFit schema](./heatfit-case.schema.json) |
| [mixpred-example.json](../examples/api/mixpred-example.json) | IAST for CH₄ and CO₂ | [MixPred schema](./mixpred-case.schema.json) |
| [breaklab-example.json](../examples/api/breaklab-example.json) | A three-second isothermal simulation | [BreakLab schema](./breaklab-case.schema.json) |

## Review a case and run it

In MATLAB, start in the AIM folder that contains `src`. Run these two
commands once to open the examples.

```matlab
addpath(fullfile(pwd,'src'))
cd(fullfile('examples','api'))
```

The script below checks the HeatFit case. To try another case, stay
in `examples/api` and change `file` to another filename in the table.

```matlab
file = 'heatfit-example.json';
review = aim.validate_case(file);
if review.valid
    disp(review.resolved)
    disp(review.warnings)
else
    disp(review.issues)
end
```

Check the settings in `review.resolved`, including the defaults AIM
filled in. Read any warnings and check the number of solver starts or
estimated simulation size. If AIM reports an error, correct it and try
again. Validation stops before AIM runs the solver or creates a folder.

```matlab
assert(review.valid)
[result, values] = aim.run_case(file,review.review_id);
disp(result.status)
disp(result.run_directory)
```

When you pass `review.review_id`, AIM compares the case, data,
configuration and settings with what you reviewed. If something changed,
AIM reports `AIM:StaleReview`. Check the changes and validate again.
To check and run a case in one step, use `aim.run_case(file)`.

For your own study, put the case and its inputs in a separate folder
where AIM can save results. You can give MATLAB the full path to the case file.
Inside the file, use paths relative to that folder and keep all inputs
within it. If you pass a MATLAB structure, paths start at `pwd`.

A schema checks the structure of the JSON file. MATLAB also checks the
values, contents of the data files, parameter names, units and solvers.

### Find the results

Open `aim-runs/<run_id>/` in the study folder. Each run has its own
folder, so editing the case file won't overwrite earlier results. Keep
`request.json`, `resolved.json`, `summary.json` and `run.log` with the
exported data. The paths in `request.json` still start at the original
study folder.

| Status | How to interpret it |
|---|---|
| `needs_input` | No calculation started. Read `issues`, including the field and message. |
| `completed` | The requested calculation finished. Inspect warnings and uncertainty separately. |
| `partial` | Inspect the per-model statuses or simulation termination and achieved time. |
| `failed` | Look for the diagnostic in `issues`, each model's `error` and the run log. |

For a fit, `result.models(k)` gives the status, solver messages and output
files for model `k`. For MixPred and BreakLab, look in `result.files`.
Each path starts at `result.run_directory`. If you also want the arrays
in MATLAB, request the second output, `values`.

AIM writes up to 17 significant digits to CSV files. Missing numerical
estimates appear as `null` in JSON and `NaN` in MATLAB.

## HeatFit

Prepare one file for each temperature. Put pressure in the first column
and uptake in the second. Follow the [IsoFit data format](isofit-api.md)
for CSV, TXT and DAT files. HeatFit needs measurements at two or more
distinct temperatures above 0 K. The files can have different numbers
of rows, but keep each pressure paired with its measured uptake.

Set `data.pressure_basis` to `absolute`. Use the same pressure and uptake
units in every file. If a header omits temperature, supply
`data.temperatures_K` in the same order as `data.files`. Supply
`data.pressure_unit` and `data.uptake_unit` when known. HeatFit warns
if unit labels are missing and stops if declared units conflict.

For a third column of measurement errors, set `data.columns` to
`P,q,error`. AIM checks the errors but leaves them out of the fit.
If you want to reuse the fit by run ID, include `data.component` and
`data.adsorbent` so AIM can match the gas and material later.

### Clausius–Clapeyron

Set `method` to `Clausius-Clapeyron`. Choose a `reference_temperature_K`
that matches exactly one of your files. You can try one or more of the
nine models listed by `aim.isotherm_models()`.

HeatFit fits each model at the reference temperature. It then finds
the pressure multiplier for each temperature and uses the multipliers
to estimate the heat of adsorption. The last step combines the data
from all temperatures into a single fit, called the pooled fit.

- The reference and pooled fits use `auto`. The `solver.algorithm`
  setting applies to the multiplier and heat fits. It defaults to `auto`,
  but you can select an algorithm such as `levenberg-marquardt`. The
  default weighting is `Uniform`.
- MultiStart applies to the reference and pooled fits. Each selected
  optimizer uses 1,000 starts. Check `review.solver_starts` before you
  run the case. Set `solver.seed` only when `solver.multistart` is true.
- To change a guess or bound, follow the
  [IsoFit example](isofit-api.md). For settings shared across models,
  use `Heat and multiplier` as the model name. Enter `dH` in J/mol.
  The multiplier `Theta` is dimensionless.

Check the units before comparing the outputs. The summary reports signed
ΔH in **kJ/mol** under `result.models(k).fit.heat.dH`. The second MATLAB
output, `values{k}.dH`, gives the same quantity in J/mol. The plot shows
−ΔH. If the signed limits are [L, U], the plotted limits are [−U, −L].

The pooled RMSE and R² use a separate pressure multiplier fitted at each
temperature. For the plot, HeatFit calculates the multipliers from ΔH.
The residuals and uptake bands follow those plotted curves, so the
residuals can differ from the ones used for RMSE.

For the unweighted root mean square of the plotted residuals over all
observations, see `displayed_curve_rms`. Check the solver flags for
each stage, including the reference and intermediate fits.

### Virial

Set `method` to `Virial`. Pressure and uptake must both be positive.
HeatFit fits ln(P), so each residual is ln(P observed) minus ln(P fitted).
The solver uses `auto` with `Uniform` weighting.

By default, the first sum has 7 coefficients (`num_a`) and the second
has 3 (`num_b`). To change a guess or bound, use the model name `Virial`.
AIM numbers each set of coefficients from zero. The first two names
in each set are `a_0` and `a_1`, and `b_0` and `b_1`.

The Virial heat estimate varies with uptake. For each observation the
heat CSV gives both the signed and plotted values in kJ/mol. See
`fit.heat.zero_uptake_dH` for the limit at zero uptake.

Virial fits pressure at a given uptake, so the confidence limits run
horizontally on the isotherm plot. HeatFit converts the limits from
ln(P) to pressure by exponentiating them.

You can't compare the two methods by RMSE. Virial measures error in
ln(P) and Clausius–Clapeyron measures error in uptake.

Both methods export `heat`, `parameters`, `residuals`, `pointwise_ci`
and `bliso` by default. To save fewer files, list the ones you want in
`outputs`. Check `fit.confidence` and `fit.heat.limits_available` even
if the fit converged. The 95% limits may be unavailable. When present,
they apply at each measurement separately and don't guarantee coverage
of the entire curve.

## MixPred

Use isotherms for at least two gases on the same adsorbent at the same
temperature. Give each gas a unique name and specify `temperature_K`.
Set `pressure_unit` to `Pa` and `uptake_unit` to `mol/kg`. Use absolute
pressure. If you're using older files, check the adsorbent and units
against the original measurements.

For each gas, set `file` to the path of a `.bliso` file or enter the
`model` and named `parameters` yourself. You can mix both approaches.
Here's how to enter methane by hand in the
[CH₄ and CO₂ example](../examples/api/mixpred-example.json).

```json
{
  "name": "CH4",
  "feed_fraction": 0.5,
  "temperature_K": 298,
  "pressure_unit": "Pa",
  "uptake_unit": "mol/kg",
  "pressure_range_Pa": [1, 1000000],
  "model": "SS-Langmuir",
  "parameters": { "q_sat": 2.871151, "b": 2.080557e-5 }
}
```

Use `iso_params_parsing(model,[]).name_params` to find the coefficient
names. MixPred matches the coefficients you enter by name. In a file,
the order of the rows matters. MixPred also recognizes the older
DS-Langmuir order `q_b_sat, b, q_d_sat, d`.

Keep the fitting run's `summary.json` beside its parameter files. When
that summary is present, AIM checks the model, values, temperature,
units and pressure range against the saved fit. HeatFit coefficients
apply at the reference temperature. MixPred doesn't adjust them for
temperature or accept a Virial heat curve as an isotherm.

- Choose `IAST` for any of the nine mixture models. For `EDSL`, each
  gas must use SS-Langmuir or DS-Langmuir.
- Enter nonnegative feed fractions that sum to one within 1e−10. To
  let AIM divide each fraction by the total, set `normalize: true`.
  The total must be positive. AIM saves both sets of fractions.
- Enter pressures in Pa for `pressure.start_Pa` and `pressure.end_Pa`,
  even for `log` spacing. Use at least two points. A linear grid must
  start at 1 Pa or higher. A logarithmic grid must end at or below
  10¹⁰ Pa. Both grids include the endpoints. If you omit `points`,
  AIM uses 100. If you omit `spacing`, AIM uses a linear grid for
  starts at 1 Pa or above and a logarithmic grid below 1 Pa.
  Check `review.warnings` for any defaults applied.
- In `outputs`, select `mixture`, `blmix` or both. The file `mixture.csv`
  gives the total pressure, component loadings and adsorbed fractions
  `x`. For the feed composition, see `result.data.composition`.
  The AIM file `mixture.blmix` stores the loadings. To work with the
  arrays in MATLAB, use `values{1}`.
- If you know the measured pressure range for a gas, give it in
  `pressure_range_Pa`. Then check `result.mixture.coverage` to see how
  often IAST used a fictitious pressure or EDSL used a partial pressure
  outside that range. The count stays empty for an inactive gas or an
  unknown range. Check the warnings and `max_closure_error` before
  interpreting the predictions.

## BreakLab

In `data.file`, give the path to a configuration you saved in BreakLab.
MATLAB runs one simulation and waits for it to finish. The example
sets `duration_s` to 3 for a quick check. Enter a whole number of seconds,
or omit `duration_s` to use the duration in the configuration file.

To change the feed temperature for this run, set `feed_temperature_K`.
The wall and ambient temperatures stay as specified in the configuration.
Check the inputs before starting a long simulation. If the configuration
omits one or both trailing `NumPar` tolerances, AIM reports the defaults
it uses. In an isothermal bed, you can omit the trailing thermal entries
after `ColBed(10)`. Inner diameter is needed for SCCM flow conversion
and for a nonisothermal bed. Keep array positions intact.

- In `review.resolved.data`, check the feed composition, operating
  pressure, flow in m/s or SCCM and numerical settings. The carrier
  comes first. The isotherms follow the order of the remaining gases.
- For a nonisothermal bed, check the initial wall and ambient temperatures,
  the reference temperatures and the signed heats in kJ/mol. Use a
  negative ΔH for exothermic adsorption.
- `review.resolved.config` shows the configuration BreakLab will use.
  `review.profile_bytes_estimate` estimates how much memory 13
  double-precision fields would occupy if sampled once per second.
  The solver's memory use and sample count depend on the steps it takes
  and when it stops.

By default, `outlet.csv` records time in seconds, gas mole fractions
(carrier first), adsorbate molar loadings, pressure, gas temperature and
wall temperature at the outlet. To save profiles along the bed, set
`outputs` to `["outlet","profiles"]`. The file `profiles.mat` and the
optional MATLAB output `values{1}` cover only the current part of the
simulation.

### Stop and resume

Run this example from `examples/api`. Here `c` is a MATLAB structure,
so AIM uses the current folder to find the bed configuration and the
saved checkpoint. BreakLab passes the elapsed time in seconds to
`@(t) t >= 0.62`. When the function returns true, it asks the solver
to stop.

```matlab
c = jsondecode(fileread('breaklab-example.json'));
review = aim.validate_case(c);
assert(review.valid)
stopped = aim.run_case(c,review.review_id,@(t) t >= 0.62);
if strcmp(stopped.status,'partial') && stopped.simulation.can_resume
    c.resume_from = stopped.run_id;
    review = aim.validate_case(c);
    assert(review.valid)
    resumed = aim.run_case(c,review.review_id);
    disp(resumed.simulation)
end
```

The stop time may differ from 0.62 seconds. In `result.simulation`,
`achieved_s` is the last time the solver reached. The value of
`requested_s` is the full duration of the case, three seconds here.

| Termination | What AIM keeps |
|---|---|
| `completed` | Outlet history through the requested end time. |
| `manual_stop` | Partial outlet history and a small binary checkpoint with time, solver state and pressure guesses. |
| `solver_stopped` | Available samples when the solver returns early. No resumable checkpoint. |
| Failure before useful output or a thrown solver error | A failed run with diagnostics. No results from another simulation are substituted. |

Set `resume_from` to the stopped run's ID and use the same study folder,
duration and MATLAB version. Leave the configuration file unchanged,
down to the last byte. Keep the summary, checkpoint and outlet history
in place. AIM can't resume a completed run, a run with changed inputs
or one with damaged files.

The new outlet file includes the earlier samples and lists the restart
time once. Each run keeps its own profiles. The solver may take slightly
different steps after a restart than it would in an uninterrupted run.
