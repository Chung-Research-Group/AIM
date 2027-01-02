# Connect pure-component fits to MixPred and BreakLab

The [CALF-20 example](../examples/api/workflow-example.json) uses the same pair of
isotherms to predict mixture uptake and simulate a fixed bed. IsoFit
fits the methane data at 298 K. HeatFit uses the CO₂ measurements at
three temperatures. MixPred and BreakLab then use the model you selected
for each gas.

BreakLab also needs a configuration file. It specifies the carrier gas,
feed composition, column geometry, transport properties and numerical
settings.

AIM leaves the input files unchanged and gives each of the four steps
its own run ID. You can use those IDs to look up a fit or try a different
pressure grid without fitting the isotherms again.

## Review the study

You'll need the AIM source files and Optimization Toolbox. The example
was tested on Windows with MATLAB R2025b. Start in the AIM folder that
contains `src` and run these commands once.

```matlab
addpath(fullfile(pwd,'src'))
cd(fullfile('examples','api'))
```

Keep `examples/api` as the current folder throughout the example.
The workflow reads its measurements and bed configuration from
`input-files/` and saves each run under `aim-runs/`.

```matlab
info = aim.capabilities();
disp(info.fitting_available)
file = 'workflow-example.json';
review = aim.validate_case(file);
if ~review.valid
    disp(review.issues)
    return
end
disp(review.resolved.data.components)
disp(review.resolved.breakthrough.data)
disp(review.solver_starts)
disp(review.warnings)
```

The example tries two models for each gas. With MultiStart off, the
four fits together call for 32 solver starts. Compare the settings
MATLAB reports with the choices below before you run the case.

| Decision | Example setting |
|---|---|
| Material | CALF-20 for both gases. The labels declare the experiment's identity. AIM cannot establish material identity from uptake measurements. |
| CH₄ | Section 8.2 methane data at 298 K, 82 observations. Fit SS-Langmuir and Toth. Use Toth downstream. |
| CO₂ | Section 8.3 CO₂ data at 273, 298 and 323 K, 141 observations. Fit SS-Langmuir and DS-Langmuir by Clausius–Clapeyron with a 298 K reference. Use DS-Langmuir downstream. |
| Error column | `P,q,error` checks the third column for finite nonnegative values. Both fits use uniform weights. The supplied errors are excluded from the fitting objective. |
| MixPred | IAST for 50% CH₄ and 50% CO₂. Use 60 log-spaced total pressures from 10 to 10,000 Pa. |
| BreakLab | Isothermal IAST with 90% He, 5% CO₂ and 5% CH₄. The original file specifies 298.15 K and 1,500 s. The example explicitly selects 298 K to match the fits and 3 s for a quick check. |

This three-second run checks that BreakLab can use both fits. To
estimate breakthrough times, extend the simulation until you can see
each adsorbing gas break through at the outlet.

## Run and inspect the evidence

```matlab
study = aim.run_case(file,review.review_id);
disp(study.status)
disp(study.issues)
disp(study.warnings)
if isfield(study,'steps')
    for step = study.steps
        fprintf('%s  %s  %s\n',step.name,step.status,step.run_id)
    end
end
```

Open the workflow's folder under `aim-runs`. It contains the case you
submitted, the settings AIM used, the log and the summary. For each
gas, the summary lists the selected model, fit statistics, parameter
file and checksum.

When the workflow runs BreakLab, it saves the configuration it passed
to the solver in `breakthrough-input.json`. Open that file in BreakLab
to check the inputs. The commands below open the four summaries and
read the outlet data into a MATLAB table.

```matlab
assert(strcmp(study.status,'completed'))
methane = aim.get_result(study.steps(1).run_id);
co2 = aim.get_result(study.steps(2).run_id);
mixture = aim.get_result(study.steps(3).run_id);
bed = aim.get_result(study.steps(4).run_id);
disp(study.steps(1).models)
disp(co2.models(2).fit.heat)
disp(mixture.mixture.coverage)
disp(bed.simulation)
outlet = readtable(fullfile(bed.run_directory,bed.files.outlet), ...
    'VariableNamingRule','preserve');
```

For a study in another folder, use `aim.get_result(run_id,study_folder)`.
This opens the summary without loading bed profiles or running a solver.
To find a step's exported data, use its run ID from `steps`, as shown
above for the BreakLab outlet.

### R2025b reference results

| Gas | Model | AIM RMSE, mol/kg | R² | Finite 95% pointwise limits |
|---|---|---:|---:|---:|
| CH₄ | SS-Langmuir | 0.024770 | 0.999453 | 82 / 82 |
| CH₄ | Toth | 0.008656 | 0.999934 | 82 / 82 |
| CO₂ | SS-Langmuir | 0.492368 | 0.929000 | 141 / 141 |
| CO₂ | DS-Langmuir | 0.057233 | 0.999054 | 141 / 141 |

On the measurements used for fitting, Toth gave the smaller error for
CH₄ and DS-Langmuir gave the smaller error for CO₂. Compare the models
within each gas. Before reusing a fit, check the residuals, look for
parameters close to their bounds and check whether the data can
distinguish the effects of the individual parameters.

For CO₂, the DS-Langmuir fit gave ΔH of about −40.94 kJ/mol. The
HeatFit RMSE in the table uses a separate pressure multiplier fitted
at each temperature. The plotted curves have their own residuals
because HeatFit calculates their multipliers from ΔH.

IAST used fictitious pressures of about 219 to 188,486 Pa for CH₄
and 5.1 to 5,136 Pa for CO₂. Both ranges fell within the pressures
measured for the corresponding gas. That check applies to the mixture
pressures in this example. Conditions can vary along the bed during a
breakthrough simulation and may fall outside those ranges.

## Reuse the fits

Suppose you want the same mixture prediction at 120 pressures instead
of 60. Replace each `fit` with the run ID of that gas's fit. The new
case is a MATLAB structure, so AIM looks for the saved fits in the
current folder (`examples/api` here). This example also leaves out BreakLab.
The check for `solver_starts==0` confirms that AIM won't repeat either fit.

```matlab
next = jsondecode(fileread(file));
next.components = rmfield(next.components,'fit');
for k = 1:numel(next.components)
    next.components(k).run_id = study.steps(k).run_id;
end
next = rmfield(next,'breakthrough');
next.mixture.pressure.points = 120;
check = aim.validate_case(next);
assert(check.valid && check.solver_starts==0)
second = aim.run_case(next,check.review_id);
disp(second.status)
```

You can choose a different model from the same run if the fit succeeded
and you saved its `.bliso` file. Keep the file with its original summary.
AIM checks that the gas and adsorbent match the ones in your new case.

If you're fitting a gas separately for later use, set `data.component`
and `data.adsorbent` when you fit it. Include its temperature, absolute
pressure in Pa and uptake in mol/kg. A standalone IsoFit run without
a temperature can still produce a curve, but AIM cannot check its
temperature against the other components. Missing labels, incompatible units
or changes to the saved values prevent reuse. If you change the case
after checking it, validate it again before running it.

## Prepare a different workflow

Put your own workflow and its inputs in a separate study folder.
Keep the [version 1 workflow schema](./workflow-case.schema.json) in the
same folder as the four module schemas. MATLAB also checks that the data
and settings in the files agree.

1. Specify one adsorbent. For each gas, give a unique `name` and a
   `selected_model`. Choose the isotherm by name. Auto and Virial
   can't supply a named loading model for this workflow.

   To fit new data, include an [IsoFit](isofit-api.md) or
   [HeatFit](module-cases.md) case in `fit` and keep `bliso` in the
   outputs. AIM takes the gas and adsorbent names from the workflow.
   To reuse an earlier fit, supply its `run_id` instead.

2. Include `mixture`, `breakthrough` or both. For MixPred, give a
   `feed_fraction` for each gas and use fits at a common temperature.
   EDSL requires SS-Langmuir or DS-Langmuir for every gas. Omit the
   mixture fractions if you're running only BreakLab.

3. For BreakLab, use a bed configuration saved in the app. The workflow
   supplies `IsothermParams` from the selected fits, so the template can
   omit that field. A standalone BreakLab run needs its own isotherms.
   Keep the carrier in the configuration and leave it out of the
   workflow's component list. Each remaining gas name must match
   exactly once. BreakLab keeps its gas order, feed, wall, ambient
   and transport settings and uses the isotherms you selected.

   For an isothermal bed, the fits must match the feed temperature.
   For a nonisothermal bed, each adsorbing gas needs a single signed
   ΔH in kJ/mol from HeatFit and a reference temperature in K.

4. Validate again after editing the case or its inputs. AIM checks
   the coefficients when it passes each fit to the next module.
   If a selected fit is unusable, the steps that depend on it can't
   run. If you request MixPred and it fails, AIM skips BreakLab.
   Completed fits remain available. Check `status`, `issues`,
   `warnings` and the summary for each step.

If you stopped BreakLab manually, you can resume **just the BreakLab
step**. In the original study folder, read that step's `request.json`
into a MATLAB structure. Set `resume_from` to the BreakLab run ID,
then follow the [stop and resume instructions](module-cases.md#stop-and-resume)
to validate and run it. You won't have to repeat the fits or mixture
prediction.
