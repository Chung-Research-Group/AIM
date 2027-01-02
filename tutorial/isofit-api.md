# Run IsoFit from MATLAB

You can fit an isotherm from the MATLAB Command Window without opening
IsoFit. First, use `aim.validate_case` to check the data and settings.
Then call `aim.run_case` to fit the models. Both the script and the
desktop app use the same parameter defaults, solver, analytical
derivatives and confidence limits.

You'll need the AIM source files, MATLAB R2025a or newer and Optimization
Toolbox. MultiStart also requires Global Optimization Toolbox. The examples
below were tested in MATLAB R2025b. The standalone installer includes the
desktop app only.

## Compare two isotherms

The [example case](../examples/api/isofit-example.json) fits SS-Langmuir and Toth to
[35 measurements of CO₂ uptake on MOF-801](../examples/api/input-files/CO2_MOF-801_298.csv)
at 298 K. Both fits use the trust-region-reflective algorithm and give
every measurement the same weight.

In MATLAB, start in the AIM folder that contains `src`. Add the source
folder to the path, then open the folder with the example cases.

```matlab
addpath(fullfile(pwd,'src'))
cd(fullfile('examples','api'))
```

Keep `examples/api` as the current folder while you try the example.

```matlab
file = 'isofit-example.json';
review = aim.validate_case(file);
if ~review.valid
    disp(review.issues)
    return
end
disp(review.resolved.data)
disp(review.resolved.candidates)
disp(review.solver_starts)
disp(review.warnings)
```

Check the pressure scale and units against your data, then look at
`review.resolved.candidates` for each model's initial guesses and bounds.
So far AIM has only read the file and checked that it can run the fit.
It hasn't fitted a model or written any files.

```matlab
[result,fits] = aim.run_case(file,review.review_id);
disp(result.status)
disp(result.run_directory)
if ~isempty(result.issues)
    disp(result.issues)
end
for k = 1:numel(result.models)
    model = result.models(k);
    if isempty(model.fit)
        disp(model.error)
        continue
    end
    fprintf('%s  RMSE %.8g  R2 %.8g\n',model.name,model.fit.rmse,model.fit.r2)
    disp(struct2table(model.fit.parameters))
    disp(model.fit.confidence)
    disp(model.warnings)
end
```

Passing `review.review_id` lets AIM check that the case still matches
the one you reviewed. Validate again if you change a measurement, model,
setting or study folder. To validate and run in one step, call
`aim.run_case(file)`. Each example run has its own folder under
`examples/api/aim-runs/`.

If you only need the summary, you can omit the second output, `fits`.
For each successful model, `fits{k}` contains `fitted_params`, `predicted`,
`residuals`, `covariance`, `CI_lower` and `CI_upper`. If that model failed,
`fits{k}` is empty.

The rows follow the order of your measurements. For a model that uses
relative pressure, `ci_predictor` gives the pressure used in the fit.
The exported pressure column keeps the values you supplied.

### Expected results on R2025b

| Model | RMSE (mol/kg) | R² | Jacobian rank | Finite 95% interval pairs |
|---|---:|---:|---:|---:|
| SS-Langmuir | 0.04537373 | 0.99811308 | 2 of 2 | 35 of 35 |
| Toth | 0.01848198 | 0.99969642 | 3 of 3 | 35 of 35 |

Toth gave the smaller error on these 35 measurements. This comparison
doesn't tell you how either model performs outside the measured range.

For both models, the coefficients, predicted uptake, residuals, covariance,
confidence limits and `.bliso` files matched the desktop results. The
regression test allows an absolute RMSE difference of `1e-7` mol/kg.

## Prepare your own study

Save your JSON case in a separate study folder. If your measurements are in
a subfolder named `input-files`, for example, set `data.file` to a path
such as `input-files/CO2_MOF-801_298.csv`. If you pass a MATLAB structure
instead, MATLAB's current folder becomes the study folder.

You can use an absolute path for the JSON file itself. Data paths must
be relative, stay inside the study folder and contain no `..` segments.

Your editor can use the [version 1 JSON Schema](./isofit-case.schema.json)
to check the fields in your case. MATLAB also reads the measurements,
checks which solvers you have and verifies that the parameter names and
settings work together. Names and units are case-sensitive.

| Field | How to use it |
|---|---|
| `schema_version`, `module` | Set these to `1` and `"IsoFit"`. |
| `data.file` | Provide one CSV, TXT or DAT file. Use the GUI for AIF or XLSX imports. |
| `data.columns` | Defaults to `P,q`. Set `P,q,error` explicitly when a CSV includes a third error column. |
| `data.component` and `data.adsorbent` | Label the gas and material to reuse the saved fit by run ID in a workflow. |
| `data.pressure_basis` | Choose `"absolute"` or `"relative"` explicitly. |
| `data.pressure_unit`, `data.uptake_unit` | Include known units in the request or file. Missing labels produce warnings. IsoFit fits the supplied numbers without converting units. |
| `data.temperature_K` | Optional for a standalone fit. Supply a positive value in kelvin when known. Values in the file and case must agree. |
| `data.saturation_pressure` | For absolute pressure, supply a positive value in the measured pressure unit when a model requires P₀. The file can supply it instead. |
| `models` | Use one name or a list from `aim.isotherm_models('IsoFit')`. Use `"Auto"` alone for the preview's model selection. |
| `solver.algorithm` | Choose `"trust-region-reflective"`, `"levenberg-marquardt"`, `"interior-point"` or `"auto"`. The default `"auto"` tries all three algorithms for each eligible model. |
| `solver.weighting` | Choose `"Uniform"` (default) or `"Biased"`. Biased weighting requires nonzero uptake values and mean. |
| `solver.multistart`, `solver.seed` | MultiStart defaults to false. When enabled, it uses 1,000 starts per algorithm and a Twister seed of 0 unless supplied. It restores the caller's random state. Choose individual models for MultiStart. |
| `parameters` | Optionally override guesses or bounds by model and parameter name. |
| `outputs` | Select any nonempty subset of `"parameters"`, `"residuals"`, `"pointwise_ci"` and `"bliso"`. All four are saved by default. |

### Data layout and saturation pressure

For a two-column file, put pressure first and uptake second. Separate the
values with commas or whitespace, use a decimal point and omit the column
headings.

For a third column of measurement errors, choose `P,q,error`. Separate
the three values with commas. You can omit the header or use the exact
text `P,q,error`. AIM checks that the errors are finite and nonnegative.
They don't determine the fitting weights.

If temperature is missing, AIM warns and continues. The fitted curve
and confidence limits depend on the pressure and uptake pairs. The
review and saved result leave `data.temperature_K` empty. Before using
the fit in a workflow, supply the measured temperature and units in
the case, validate it again and run the fit.

The example below shows the optional metadata tags. Use each tag at most
once. Include `#sat_pressure` only if you know the saturation pressure
for your measurements.

```text
#units_pressure Pa
#units_loading mol/kg
#units_temperature K
#temperature 298
#sat_pressure 2022
10,0.12
50,0.35
100,0.52
```

Dubinin–Astakhov, Klotz and Do–Do use the ratio of pressure to
saturation pressure, P₀. How you enter the data depends on what your
instrument reported.

- For absolute pressure, give P₀ in the same units as the pressure
  column. AIM divides each pressure by P₀.
- If the column already contains `P/P0`, set the pressure basis to
  `relative` and the unit to `P/P0`. Omit P₀. AIM uses a scale of 1
  and leaves the values unchanged.

Relative pressures must lie in [0, 1]. Check the units even if every
value is below 1. An absolute pressure in bar can also be below 1.

If you omit P₀ for absolute data, Auto skips models that need it and
records why. If you ask for one of those models by name, you must supply
P₀ before fitting. Correct any conflicting or invalid values first.

### Change an initial guess or bound

The example below changes the guess and bounds for the SS-Langmuir
affinity parameter `b`. Run it from `examples/api` so MATLAB can find
the measurements listed in the structure. Look in
`review.resolved.candidates` for parameter names, units and defaults.
Group all changes to a parameter in one entry and keep the guess
within the bounds.

```matlab
request = jsondecode(fileread('isofit-example.json'));
request.models = {'SS-Langmuir'};
request.parameters = struct('model','SS-Langmuir','name','b', ...
    'guess',1e-5,'lower',0,'upper',1e-3);
request.outputs = {'parameters','residuals'};
review = aim.validate_case(request);
if review.valid
    result = aim.run_case(request,review.review_id);
else
    disp(review.issues)
end
```

## Read the results

Open `aim-runs/<run ID>/` in your study folder. Start with `summary.json`
to see how the fit went and `run.log` for the solver messages. To compare
what you requested with the settings AIM used, open `request.json` and
`resolved.json` side by side.

The summary records the MATLAB and solver versions, the AIM revision
when available and a SHA-256 checksum of the data file. Keep the original
measurements with the case. AIM stores the checksum so it can detect
changes without saving a second copy of the data.

If you named the models, each has its own fit. Auto saves the selected
fit and the comparison table in `result.models.fit.comparison`.
The paths in `files` start at the run folder.

| Status | Meaning |
|---|---|
| `needs_input` | Read `result.issues`, correct the indicated field or renew the review. AIM has started no fit. |
| `completed` | Each requested calculation and export finished. Check uncertainty and warnings separately. |
| `partial` | Some models or exports failed. The successful outputs remain available. |
| `failed` | No requested model succeeded or a run-level error prevented completion. Check `issues`, the per-model `error` and `run.log` when available. |

The parameter CSV has one row. Each estimate has a matching `_se`
column for its standard error. The residual CSV lists pressure, measured
and fitted uptake, and the unweighted difference `observed − fitted`.
To plot a confidence band, use the confidence CSV. It gives the fitted
mean, its standard error and both limits at each pressure.

CSV and `.bliso` files use 17 significant digits. AIM writes unavailable
estimates as `NaN` in numerical tables and `null` in JSON.

### Interpret the statistics

For observed uptake $q_i$, fitted uptake $\hat q_i$, $N$ observations and $p$ parameters, AIM uses

$$
S=\sum_i [w_i(q_i-\hat q_i)]^2,\qquad
\mathrm{RMSE}=\sqrt{\frac{S}{N-p}},\qquad
R^2=1-\frac{S}{\sum_i(q_i-\bar q)^2}.
$$

Uniform weighting gives each measurement a weight of 1. With biased
weighting, the weight is $\bar q/q_i$. Use the same measurements and
weights when comparing models. AIM can't report RMSE if $N\le p$.
R² is undefined if every measured uptake is the same.

At each measured pressure, AIM calculates a 95% confidence interval
for the mean uptake as $\hat q_i \pm 1.959964\,\mathrm{SE}(\hat q_i)$.
The 95% level applies to one pressure at a time. It doesn't describe
the spread of future observations or guarantee simultaneous coverage
of the whole curve.

If a fit has no band, look at `fit.confidence.available`, `finite_pairs`
and `reason` in the model summary. AIM can fit the curve even if the
Jacobian is invalid or rank deficient, or if there are too few residual
degrees of freedom to estimate the uncertainty.

If the summary includes a warning, check what it means for your fit.

- `AIM:ActiveBounds` means a parameter is close to a bound. The
  linear approximation used for the interval may be unreliable there.
- `AIM:FailedTrial` means one algorithm failed even though another fit
  succeeded. See `fit.trials` and `run.log` for details.

Before importing a fit into MixPred, check `fit.mixpred.compatible`.
AIM checks the model and parameter signs and requires a known temperature,
absolute pressure in Pa and uptake in mol/kg. Both example fits qualify for IAST. Extended
Langmuir accepts SS-Langmuir and DS-Langmuir, so it can use only the
SS-Langmuir fit from this example.

For a mixture, supply a second gas on the same adsorbent at the same
temperature, the feed fractions and the pressures to evaluate. Compare
those pressures with the range you measured and check whether the
model makes physical sense over that range.

## Run unattended

Open a terminal in the AIM folder and run the command below on Windows.
MATLAB writes the result to the job log as JSON. An invalid, partial
or failed run returns a nonzero exit code. On Linux, omit `-wait`.

```text
matlab -wait -batch "addpath('src'); r = aim.run_case(fullfile('examples','api','isofit-example.json')); disp(jsonencode(r)); assert(strcmp(r.status,'completed'))"
```
