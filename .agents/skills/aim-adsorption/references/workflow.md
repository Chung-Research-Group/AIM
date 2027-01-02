# Connect selected AIM fits

Follow [case preparation and validation](case-preparation.md). Use
`module: Workflow` for an authorized study connecting pure-component fits
to MixPred, BreakLab or both. If the user wants a recommendation only, stop
after evaluating the fits. If model choice depends on results, first fit
the candidates with explicit `data.component` and `data.adsorbent` labels.
Inspect the fits, then reuse their run IDs with the chosen models.

Read `tutorial/workflow.md` and `examples/api/workflow-example.json` in a
trusted AIM checkout. They describe CALF-20 at 298 K. Do not substitute
those material, feed or bed settings for another experiment.

1. Set `adsorbent` once. For each entry in `components` give `name`,
   `selected_model` and either `fit` (an embedded IsoFit or
   Clausius–Clapeyron case) or `run_id` (a fit in the same study).
   Match gas and adsorbent labels exactly. List the selected model
   explicitly in the fit and retain its `.bliso` export. Check absolute
   pressure in Pa, uptake in mol/kg, temperature, model eligibility
   and measured pressure range. For `P,q,error` files, explain
   that AIM checks the third column and does not use it as a fitting weight.
2. Include `mixture`, `breakthrough` or both. For `mixture` specify `method`
   and `pressure`, and give each gas a `feed_fraction` in `components`.
   Keep these fractions separate from the carrier-containing bed feed. Use the
   [module checks](modules.md) for normalization, extrapolation and heat.
3. For a bed simulation, set `breakthrough.data.file` to the user's
   bed configuration. The workflow supplies `IsothermParams` from the
   selected fits. Match adsorbates by exact name.
   Never assign a loading model to the carrier.
   Confirm any feed temperature override. A nonisothermal bed needs a
   Clausius–Clapeyron fit for every adsorbate to supply signed heat
   and reference temperature.
4. Check `review.solver_starts`, selected models, overrides and run duration
   before the reviewed run. Inspect `result.steps` in order. Use
   `aim.get_result(step.run_id,study_folder)` for individual diagnostics and
   files. Explain blocked handoffs. Keep successful stages. Resume a manual
   stop using the BreakLab child request and ID.

A stored ID is evidence of an earlier calculation. Verify the case and
its identity before reuse. A new pressure grid can change extrapolation
risk even when every coefficient is unchanged.
