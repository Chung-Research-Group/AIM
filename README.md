<p align="center">
  <img src="src/AIM_logo.png" alt="AIM — Adsorption Integrated Modules" width="280">
</p>

<h1 align="center">AIM</h1>

<p align="center">
  MATLAB applications for adsorption isotherm analysis and fixed-bed breakthrough simulation.
</p>

<p align="center">
  <a href="https://github.com/Chung-Research-Group/AIM/actions/workflows/pr-checks.yml"><img alt="PR checks" src="https://github.com/Chung-Research-Group/AIM/actions/workflows/pr-checks.yml/badge.svg"></a>
  <a href="https://doi.org/10.1016/j.cpc.2025.109944"><img alt="DOI" src="https://img.shields.io/badge/DOI-10.1016%2Fj.cpc.2025.109944-blue"></a>
  <a href="LICENSE"><img alt="License: GPL-2.0" src="https://img.shields.io/badge/license-GPL--2.0-blue"></a>
</p>

AIM (Adsorption Integrated Modules) is open-source MATLAB software developed by Muhammad Hassan of [Chung Research Group](https://chung-research-group.github.io/) at Pusan National University. You can fit isotherms, estimate isosteric heat, predict mixture adsorption and simulate fixed-bed breakthrough.

## Three ways to use AIM

AIM provides three ways to perform adsorption modelling, all using the same underlying computational models.

| Interface | How to use AIM |
| --- | --- |
| **[Desktop application](#windows-standalone-application)** | Import experimental data, configure models, perform calculations, visualize results and export data through an interactive graphical interface. |
| **[AI Agent](#use-aim-with-ai-agent)** | Use natural language to prepare modelling cases, validate inputs, perform calculations and interpret results. The AIM API provides a standardized and reproducible interface for AI agents to interact with AIM. |
| **[MATLAB API](#matlab-api)** | Run calculations programmatically from MATLAB scripts, automate repetitive tasks and build reproducible modelling workflows. |

The standalone desktop application runs without a MATLAB license. AI Agent and MATLAB API workflows require the AIM source code and MATLAB to execute calculations.

## Modules

| Module | Purpose | Selected capabilities |
| --- | --- | --- |
| **IsoFit** | Fit pure-component adsorption isotherms | Langmuir-family, BET, Sips, Toth, Temkin, Dubinin–Astakhov, Klotz, Do–Do, and related models |
| **HeatFit** | Estimate isosteric heat from multi-temperature data | Clausius–Clapeyron and virial methods |
| **MixPred** | Predict mixture adsorption equilibria | Extended dual-site Langmuir (EDSL) and ideal adsorbed solution theory (IAST) |
| **BreakLab** | Simulate fixed-bed breakthrough | Up to five components, axial dispersion, linear driving force kinetics, pressure drop, and nonisothermal operation |

All modules provide graphical data import, model or simulation selection, interactive plots, and export of results and figures.

<details>
<summary>View annotated screenshots of the four desktop modules</summary>

The Windows installer for AIM 1.1.0 and the MATLAB source use the same
interface. Select a screenshot to enlarge it.

| IsoFit | HeatFit |
| --- | --- |
| [![IsoFit controls, fitted CO₂ isotherm and parameter estimates](docs/source/_static/IsoFit.png)](docs/source/_static/IsoFit.png) | [![HeatFit Virial fit to CO₂ isotherms at three temperatures](docs/source/_static/HeatFit.png)](docs/source/_static/HeatFit.png) |
| **MixPred** | **BreakLab** |
| [![MixPred pressure grid and mixture uptake for CH₄ and CO₂](docs/source/_static/MixPred.png)](docs/source/_static/MixPred.png) | [![BreakLab controls, breakthrough curves and outlet results](docs/source/_static/BreakLab.png)](docs/source/_static/BreakLab.png) |

</details>

## Get started

The [getting started guide](https://chung-research-group.github.io/AIM/getting-started.html)
covers the desktop app, external AI agents and MATLAB scripts. For the desktop app,
check [which files you can open and save](https://chung-research-group.github.io/AIM/input-output.html).

### Windows standalone application

**AIM 1.1.0** runs on 64-bit Windows without a MATLAB license.

1. Download [`AIM_Installer_v_1.1.0.exe`](bin/AIM_Installer_v_1.1.0.exe)
   and [check the download](bin/README.md#check-the-download).
2. Run the installer. Keep your internet connection active so it can
   download any missing MATLAB Runtime R2025b components from MathWorks.
   The default installation folder is `C:\Program Files\AIM\1.1.0\`.
3. Open AIM and select a module or choose an example to try.

For the version used in the AIM paper, see the [original installer](bin/AIM_Installer_v_1.0.exe).
To run MATLAB API cases, including cases prepared by an AI agent,
[set up the source folder](#run-from-source).

### Run from source

Use MATLAB R2025a or newer. IsoFit and HeatFit require Optimization Toolbox.
For MultiStart, you also need Global Optimization Toolbox.

```bash
git clone https://github.com/Chung-Research-Group/AIM.git
cd AIM
```

From the repository root in MATLAB, start the AIM launcher with

```matlab
addpath('src')
Main_app
```

Select **IsoFit**, **HeatFit**, **MixPred** or **BreakLab** to open its
workspace. Select the AIM logo to return to the launcher. Closing the
launcher leaves your workspaces open.
**Examples** loads inputs for a module. **Recent files** reopens an input
selection from the current MATLAB session.

You can also run [Main_app.mlapp](src/Main_app.mlapp) in App Designer.
To build a Windows installer that downloads MATLAB Runtime R2025b, use
MATLAB and MATLAB Compiler R2025b with `AIM_Build.prj`. See the
[build guide](build/README.md) for other releases.

### Use AIM with AI Agent

The **AIM MATLAB API** gives your AI agent a standard way to run reproducible
studies across all four modules. Your agent records the input files, units,
models and solver settings in a JSON **case**. You can review that file,
run it yourself in MATLAB and share it with a colleague.

Open the [AIM source folder](#run-from-source) in your agent's workspace.
Select the `aim-adsorption` skill or ask the agent to read
[`.agents/skills/aim-adsorption/SKILL.md`](.agents/skills/aim-adsorption/SKILL.md).
The skill explains how to prepare a case and interpret AIM's results. If
your agent cannot run MATLAB, it can still prepare the case and give you
the commands to run.

**Try the [CO₂ example](examples/api/isofit-example.json).** Send this
prompt to your agent.

> Use aim-adsorption to validate `examples/api/isofit-example.json` for CO₂
> on MOF-801 at 298 K. Show me the measurement count, units, models, solver
> settings, warnings and review ID. Stop before fitting.

Check that AIM found 35 measurements, absolute pressure in Pa and uptake
in mol/kg. Once you approve the inputs, send the follow-up.

> Run the case with that review ID. Compare SS-Langmuir and Toth using
> RMSE, residuals and available 95% pointwise confidence intervals. Give
> me the run ID and point me to the files that support your conclusion.

Passing the **review ID** lets AIM check whether the inputs changed after
validation. The **run ID** identifies the saved results in
`aim-runs/<run_id>/` beside the case file. Keep the original measurements
with the case, preserving their relative paths, so others can repeat the study.

[Follow the CO₂ walkthrough](https://chung-research-group.github.io/AIM/ai-assistants.html)
or [prepare a case with your own measurements](https://chung-research-group.github.io/AIM/prepare-case.html).

### MATLAB API

You and your agent use the same four commands. From the AIM repository
root, run `addpath('src')` in MATLAB. The Windows installer provides the
desktop modules only.

| Command | What it does |
| --- | --- |
| `aim.capabilities` | Lists available models, solvers and software versions. |
| `aim.validate_case` | Checks the case and reports settings, warnings and a review ID before any solver runs. |
| `aim.run_case` | Runs the case and saves the results. Pass the review ID to check for changed inputs. |
| `aim.get_result` | Reopens a saved summary by run ID and study folder without repeating the calculation. |

To try all six [example cases](tutorial/READme.md) in a separate workspace,
copy [examples/api](examples/api/) together with its `input-files/` subfolder.

[MATLAB API guide](https://chung-research-group.github.io/AIM/matlab-api.html) ·
[Command reference](https://chung-research-group.github.io/AIM/api-reference.html) ·
[Saved results and exports](https://chung-research-group.github.io/AIM/saved-results.html)

## Example data

For IsoFit and HeatFit, open a CSV file from
[examples/isotherm-data](examples/isotherm-data/). The **Try example**
button loads CO₂ measurements on MOF-801 at 298 K in IsoFit and at 273,
298 and 323 K in HeatFit.

Reproducibility inputs used in the associated publication are in [`manuscript_data`](manuscript_data/README.md). They include IsoFit and HeatFit datasets, saved isotherm parameters, mixture-prediction inputs, and BreakLab case configurations.

## Development and validation

Add only `src` to the MATLAB path. Shared helpers live under [`src/+aim`](src/+aim/).
Call them by their full names, for example `aim.examples('IsoFit')` or
`aim.io.read_bliso(filename)`. The `ui`, `io`, `fit` and `breaklab` namespaces
group interface controls, file handling, fitting and simulation helpers.

Development requires MATLAB R2025a or newer. Run these checks from the repository root.

```matlab
buildtool check
buildtool test
```

Pull requests run repository hygiene checks, MATLAB Code Analyzer on Linux, and numerical tests on Linux and Windows. All MATLAB checks use R2025b. Reports include static-analysis, JUnit, and coverage artifacts. See the [CI policy](.github/CI.md) for the merge gate and exact checks.

Sphinx builds the documentation. MyST lets it read the Markdown guides
in `tutorial/` directly. Install the versions listed in `docs/requirements.txt`.

```bash
python -m pip install -r docs/requirements.txt
sphinx-build -W --keep-going -b html docs/source docs/_build/html
```

## Documentation and support

- [User documentation on Read the Docs](https://aim-adsorption.readthedocs.io/en/latest/)
- [GitHub Pages mirror](https://chung-research-group.github.io/AIM/)
- [Video tutorials for all four modules](docs/source/tutorials.rst)
- [Input/output formats and metadata tags](docs/source/input-output.rst)
- Technical references: [IsoFit](docs/source/isofit.rst), [HeatFit](docs/source/heatfit.rst), [MixPred](docs/source/mixpred.rst), and [BreakLab](docs/source/breaklab.rst)
- [Report a bug or request a feature](https://github.com/Chung-Research-Group/AIM/issues)
- Maintainer: [Muhammad Hassan](https://github.com/hassan-azizi)

When reporting a numerical issue, include the AIM module, MATLAB or Runtime version, operating system, input files, and the smallest reproducible case that demonstrates the problem.

## Citation

If AIM contributes to published work, cite:

> M. Hassan et al., “AIM: A user-friendly GUI workflow program for isotherm fitting, mixture prediction, isosteric heat of adsorption estimation, and breakthrough simulation,” *Computer Physics Communications* **319** (2026), 109944. https://doi.org/10.1016/j.cpc.2025.109944

Machine-readable citation metadata is available in [`CITATION.cff`](CITATION.cff).

## License

AIM is distributed under the [GNU General Public License v2.0](LICENSE).
