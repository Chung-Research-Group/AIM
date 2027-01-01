# AIM tutorials and example cases

Start with [Use AIM with your own AI agent](https://chung-research-group.github.io/AIM/ai-assistants.html)
and the [AIM skill](../.agents/skills/aim-adsorption/SKILL.md).

To work from MATLAB, follow the [API setup](https://chung-research-group.github.io/AIM/matlab-api.html).
You can [prepare a case with your own measurements](https://chung-research-group.github.io/AIM/prepare-case.html)
or choose a study below. Keep the example JSON files in the AIM folder
so AIM can find the data.

See [saved results and exports](https://chung-research-group.github.io/AIM/saved-results.html)
to reopen a run and the [API reference](https://chung-research-group.github.io/AIM/api-reference.html)
for commands and return values.

| Guide | Example request | What it demonstrates |
|---|---|---|
| [IsoFit](isofit-api.md) | [CO₂ at 298 K](../isofit-example.json) | Compare SS-Langmuir and Toth with pointwise confidence limits. |
| [HeatFit](module-cases.md#heatfit) | [Clausius–Clapeyron](../heatfit-example.json) | Estimate a constant heat at a reference temperature. |
| [HeatFit](module-cases.md#virial) | [Virial](../virial-example.json) | Estimate how heat varies with uptake. |
| [MixPred](module-cases.md#mixpred) | [CH₄ and CO₂](../mixpred-example.json) | Inspect mixture loadings and pressure coverage. |
| [BreakLab](module-cases.md#breaklab) | [Short bed simulation](../breaklab-example.json) | Run three seconds, stop early or resume. |
| [Connected workflows](workflow.md) | [CALF-20](../workflow-example.json) | Transfer selected fits and reuse saved results. |

Keep the [IsoFit](isofit-case.schema.json), [HeatFit](heatfit-case.schema.json),
[MixPred](mixpred-case.schema.json), [BreakLab](breaklab-case.schema.json)
and [workflow](workflow-case.schema.json) schemas together. The workflow
schema references the other four by filename.

For the desktop app, see the [module previews](https://chung-research-group.github.io/AIM/modules.html)
and [original video tutorials](https://chung-research-group.github.io/AIM/tutorials.html).
