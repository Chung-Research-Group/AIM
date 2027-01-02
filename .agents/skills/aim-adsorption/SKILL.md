---
name: aim-adsorption
description: Use AIM in MATLAB for adsorption studies with IsoFit, HeatFit, MixPred and BreakLab. Prepare and validate cases, fit isotherms, assess residuals and confidence bands, estimate adsorption heat, predict mixtures by IAST or Extended Langmuir, simulate and resume breakthrough runs, or connect selected fits in a reproducible workflow.
---

# AIM adsorption studies

Use the AIM case API for calculations. Identify whether the user wants
a proposed case, validation only, an executed calculation or an explanation
of an existing result. Honor that boundary.

For a supplied example, look in `examples/api/` in the AIM checkout.
Pass the full path to the JSON file so AIM finds its `input-files/` folder.

To prepare or validate a case, follow [Prepare a case](references/case-preparation.md)
and the relevant module guide below. Record known gas and adsorbent labels
in fit cases. Check user-supplied conditions against the files before
presenting the inputs for review. Continue with a warning if an optional
detail is missing. For instance, fit an IsoFit curve without temperature
when the pressure and loading pairs are available. HeatFit needs a
temperature for every series.

| Task | Read |
|---|---|
| Fit a pure-component isotherm at one temperature | [IsoFit](references/isofit.md) |
| Estimate signed heat from several temperatures | [HeatFit](references/modules.md#heatfit) |
| Predict mixture uptake or adsorbed fractions | [MixPred](references/modules.md#mixpred) |
| Simulate, inspect or resume breakthrough | [BreakLab](references/modules.md#breaklab) |
| Pass selected fits to MixPred or BreakLab, or reuse saved fits | [Connected studies](references/workflow.md) |

## Review and run

Use [model selection](references/model-selection.md) when choosing candidates
or planning a MixPred handoff. Respect the requested models and solver settings.
For a draft, show the JSON and stop. To validate or run, use
`aim.validate_case` to check the case and show the resolved inputs.
Report `review.warnings` without turning them into a request for approval.
If `review.valid` is false, explain what is needed to fix the case.
Stop here for validation-only requests. If MATLAB is unavailable, label
the case unvalidated and provide the local commands.

For an authorized calculation, run `aim.run_case(file,review.review_id)`
on the reviewed case. Revalidate after changes. Never present reference
numbers as measured results.

## Interpret the evidence

Use `aim.get_result(run_id,study_folder)` to inspect a saved run without
rerunning it. Read the status and each requested model's outcome. Preserve failed trials,
skips, partial results and missing uncertainty. Follow [uncertainty and residual
checks](references/uncertainty.md) before ranking IsoFit models. State the comparison
basis, numerical evidence and limitations relevant to the user's question.
Link the saved request, summary and requested exports. Report what remains
necessary for any downstream calculation.
