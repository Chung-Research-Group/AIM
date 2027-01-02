# Working on AIM

## Find the right entry point

- For adsorption studies, use the
  [aim-adsorption skill](.agents/skills/aim-adsorption/SKILL.md).
  Read the [IsoFit guide](tutorial/isofit-api.md) or the
  [HeatFit, MixPred and BreakLab guide](tutorial/module-cases.md).
  All four modules and [connected workflows](tutorial/workflow.md) use
  `aim.validate_case` and `aim.run_case`. Reopen a run with `aim.get_result`.
  The six [example cases](tutorial/READme.md) are in `examples/api/`.
  Keep their `input-files/` folder beside the JSON files when copying
  them. The version 1 schemas are in `tutorial/`.
- For a source change, start at the repository root in MATLAB with
  `addpath('src')`. Use `Main_app` for the launcher. The programmatic
  workspaces are `IsoFitPreview`, `HeatFitPreview`, `MixPredPreview` and
  `BreakLabPreview`. Check which interface calls the code being changed.
- Use qualified names such as `aim.fit.isofit_defaults`. Add only `src`
  to the MATLAB path. The folders under `src/+aim` are package namespaces
  and `private` holds implementation details.
- Keep studies and generated `aim-runs/` results separate from source
  changes. IsoFit and HeatFit load their desktop examples from
  `examples/isotherm-data/`. MixPred and BreakLab use `manuscript_data/`.

## Working on the MATLAB API

- Keep the four public commands in `src/+aim/`. Use `aim.capabilities`
  for discovery, `aim.validate_case` for review, `aim.run_case` for execution
  and `aim.get_result` to reopen a run.
- Keep request handling in `src/+aim/+api/`. Both validation and execution
  use `aim.api.prepare_case`. The `+inputs/` namespace prepares each module's
  inputs. Its private helpers read case data and check solver settings.
- `aim.api.run_request` checks the review ID and stop callback before
  calling the private executor. Workflow steps and run writers live in
  `src/+aim/+api/private/`. Treat the entire `aim.api` namespace as internal.
- Keep calculations shared by the GUI and API in the functions below.
  The desktop application should run without the case API.

## Make changes in the shared implementation

| Area | Start here |
|---|---|
| IsoFit | `aim.validate_case`, `aim.run_case`, `aim.fit.run_isofit`, `Isotherm_fitting.m` |
| HeatFit | `aim.fit.run_heatfit`, `Isotherm_fitting_diffT.m`, `Virial_fitting.m`, `calculate_heatfit_uncertainty.m` |
| MixPred | `aim.predict_mixture`, `IAST_func_mix_pred_app_NR.m`, `EDSL_func_mix_pred_app.m` |
| BreakLab | `aim.breaklab.check_inputs`, `aim.breaklab.simulate_breakthrough`, `Adsorption_Breakthrough_case.m` |
| Shared data, equations and uncertainty | `aim.io`, `isotherm_fit_opt.m`, `isotherm_derivatives.m`, `calculate_fit_uncertainty.m` |

Follow the surrounding MATLAB style. Use descriptive names, four-space
indentation and small functions. Preserve existing positional calls and
parameter order. Mixture matrices use the order of `aim.isotherm_models()`.
IsoFit has a longer list. Share numerical preparation across interfaces and
keep display rounding separate from exported values.

For scientific changes, state the expected invariant and compare with a
reference case. Check units, pressure normalization and the handling of
invalid inputs. For fitting changes, compare parameters, predictions,
residuals, uncertainty and exports where affected. A converged fit can
have unavailable confidence limits. Keep missing values and their reasons.

## Verify the affected paths

- Run focused checks first. For the full MATLAB checks, use `buildtool check`
  and `buildtool test` from the repository root. CI uses R2025b on Linux and
  Windows. See the [CI policy](.github/CI.md) for toolbox and warning handling.
- Run `git diff --check` and `python ci/check_repository.py`. The repository
  checker reads tracked files. Check new MATLAB filenames for collisions
  across `src` before staging.
- If adding a dependency used by the GUI, check `AIM_Build.prj` and the
  [build guide](build/README.md). Source-only case functions run in MATLAB.
- Edit Sphinx sources under `docs/source/`. Use the pinned dependencies in
  `docs/requirements.txt` and build with
  `sphinx-build -W --keep-going -b html docs/source docs/_build/html`.
  The published HTML mirror under `docs/` is generated. Check the rendered
  pages and links when refreshing it.
