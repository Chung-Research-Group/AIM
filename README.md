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

AIM (Adsorption Integrated Modules) is an open-source suite of MATLAB graphical applications developed by the [Chung Research Group](https://chung-research-group.github.io/) at Pusan National University. It connects the main stages of an adsorption workflow: fitting pure-component isotherms, estimating isosteric heat, predicting mixture adsorption, and simulating multicomponent fixed-bed breakthrough.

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
3. Open AIM and select a module or choose an example to try.

For the version used in the AIM paper, see the [original installer](bin/AIM_Installer_v_1.0.exe).
To run MATLAB API cases, including cases prepared by an AI agent,
[set up the source folder](#run-from-source).

### Run from source

Running the application from source requires MATLAB R2025a or newer.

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

### Use AIM with your own AI agent

Open the AIM folder in your agent's workspace. Select `aim-adsorption`
or ask the agent to read the [skill instructions](.agents/skills/aim-adsorption/SKILL.md).
Ask your agent to [prepare a case with your measurements](https://chung-research-group.github.io/AIM/prepare-case.html)
or follow the [CO₂ study](https://chung-research-group.github.io/AIM/ai-assistants.html)
to compare two fits and check the answer against the saved results.

### MATLAB API

To run a study from MATLAB, open the AIM folder and run `addpath('src')`.
Start with the [MATLAB API guide](https://chung-research-group.github.io/AIM/matlab-api.html),
[prepare your own case](https://chung-research-group.github.io/AIM/prepare-case.html)
or follow the [example guides](tutorial/READme.md). To run all six
cases in a separate workspace, copy [examples/api](examples/api/)
with its `input-files/` subfolder.

To revisit a calculation, see [saved results and exports](https://chung-research-group.github.io/AIM/saved-results.html).
Look up individual commands in the
[API reference](https://chung-research-group.github.io/AIM/api-reference.html).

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
