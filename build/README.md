# Build the AIM Windows installer

Use MATLAB R2025a or newer on 64-bit Windows with MATLAB Compiler from the
same release. Install the toolboxes needed by the AIM features you intend
to package.

**For a web installer targeting MATLAB Runtime R2025b, build with MATLAB
and MATLAB Compiler R2025b.** The compiler determines the Runtime release.
A build made with R2025a uses Runtime R2025a.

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
   delivery is set to download from the web. The project includes the AIM
   source, icons and example inputs.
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
run(script)
```

The generated script contains local paths. Regenerate it when the checkout
moves. See MathWorks' [createDeploymentScript documentation](https://www.mathworks.com/help/compiler/createdeploymentscript.html).

## Verify and distribute

- Check `AIM_Build/for_testing/readme.txt` for the required Runtime release.
  For a build in R2025b it should say `MATLAB Runtime(R2025b)`.
- Test the installer from `AIM_Build/for_redistribution` on a Windows machine
  without MATLAB. Open each module and load its example.
- [Web delivery](https://www.mathworks.com/help/compiler/compiler.package.installer.html)
  requires internet access to download missing Runtime components during
  installation. Users with a [compatible Runtime](https://www.mathworks.com/help/compiler/about-the-matlab-runtime.html)
  can use the same release at the build's update level or later.
- The installer in [`bin`](../bin) belongs to the original AIM 1.0 release
  and uses Runtime R2024a. Keep development builds separate from that download.
