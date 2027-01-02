# Build the AIM Windows installer

For the **AIM 1.1.0** web installer, use MATLAB R2025b and MATLAB Compiler
R2025b on 64-bit Windows. Include Optimization Toolbox for fitting and Global
Optimization Toolbox for MultiStart.

For a local build, you can use MATLAB R2025a or newer with the matching
MATLAB Compiler. The compiler determines the Runtime release. For example,
a build made with R2025a uses Runtime R2025a.

## Package the application

1. Clone or download [AIM](https://github.com/Chung-Research-Group/AIM).
   Keep `AIM_Build.prj` in the repository root alongside `src`.
2. Start the chosen MATLAB release and set the current folder to the
   repository root. Run `addpath('src')`.
3. Open `AIM_Build.prj`. MATLAB R2025a and newer can
   [upgrade a legacy deployment project](https://www.mathworks.com/help/compiler/target-specific-compiler-apps.html)
   to a MATLAB project with a **Standalone Application Compiler** task.
   Use a separate working copy if you want to preserve the original project.
4. Check that `src/Main_app.mlapp` is the main file and that MATLAB Runtime
   delivery is set to download from the web. The project includes all four
   desktop modules, their calculation functions, icons and example inputs.
   The case API and agent skill stay in the source distribution.
5. Package the application. Check the output location in the compiler task.

### Build from the Command Window

You can also generate a deployment script directly from the supplied
`AIM_Build.prj`. Run these commands from the repository root in MATLAB
R2025b for the R2025b installer.

```matlab
addpath(fullfile(pwd,'src'))
folder = tempname;
mkdir(folder)
script = fullfile(folder,'package_aim.m');
createDeploymentScript(fullfile(pwd,'AIM_Build.prj'),script)
addpath(folder)
package_aim
rmpath(folder)
```

The script builds `AIM_Build/for_testing/AIM.exe` and packages the installer
in `AIM_Build/for_redistribution/`. Keep the repository root as the current
folder when you call `package_aim` so the packaged resource paths stay
relative to the project. Calling `run(script)` changes the working folder
to the temporary directory and can embed the local checkout path in the
executable. Regenerate the script if you move the repository. See the
MathWorks documentation for [createDeploymentScript](https://www.mathworks.com/help/compiler/createdeploymentscript.html)
and [run](https://www.mathworks.com/help/matlab/ref/run.html).

## Verify and distribute

1. Check `AIM_Build/for_testing/readme.txt` for MATLAB Runtime R2025b.
   Confirm that the version in `AIM_Build.prj` matches `aim.app_version()`
   and that the installer name and default folder (`%ProgramFiles%\AIM\1.1.0\`)
   use the same version.
   Launch `AIM.exe` and check that the launcher displays **AIM v1.1.0**.
2. Run `AIM_Installer_v_1.1.0.exe` from `AIM_Build/for_redistribution/` on
   a Windows machine without MATLAB. [Web delivery](https://www.mathworks.com/help/compiler/compiler.package.installer.html)
   needs internet access to download missing Runtime components. An existing
   [Runtime installation](https://www.mathworks.com/help/compiler/about-the-matlab-runtime.html)
   must match the release and meet or exceed the build's update level.
3. Run the examples in each installed module and compare the results with
   the same cases in MATLAB. Check MultiStart with a single isotherm model,
   import a saved `.bliso` file and reopen a BreakLab configuration.
4. Copy the verified installer to [`bin`](../bin) and record its SHA-256
   checksum in `bin/SHA256SUMS.txt`. Keep `AIM_Installer_v_1.0.exe` for
   readers reproducing the original paper. Leave intermediate build files
   under `AIM_Build/`.
5. When publishing a release, attach the verified installer and checksum
   file to the matching tag on [GitHub Releases](https://github.com/Chung-Research-Group/AIM/releases).
