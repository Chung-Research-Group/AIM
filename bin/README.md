# Install AIM on Windows

Choose an installer for 64-bit Windows. Both run without a MATLAB license.

| Installer | MATLAB Runtime | Use for |
| --- | --- | --- |
| [AIM 1.1.0](AIM_Installer_v_1.1.0.exe) | R2025b | The four desktop modules shown in the [user guide](https://chung-research-group.github.io/AIM/modules.html) |
| [AIM 1.0.0](AIM_Installer_v_1.0.exe) | R2024a | The original interface and calculations used in the [AIM paper](https://doi.org/10.1016/j.cpc.2025.109944) |

For published versions, see [AIM releases](https://github.com/Chung-Research-Group/AIM/releases).
To run cases from MATLAB or through your own AI agent, [set up the source folder](../README.md#run-from-source).

## Check the download

Download [SHA256SUMS.txt](SHA256SUMS.txt) with the installer. To check
AIM 1.1.0, open PowerShell in the download folder and run

```powershell
(Get-FileHash -LiteralPath .\AIM_Installer_v_1.1.0.exe -Algorithm SHA256).Hash
```

Compare the result with the entry for the same filename in `SHA256SUMS.txt`.
Letter case does not matter. If the values differ, discard the file and
download it again from the official AIM repository.

## Run the installer

Open the installer and follow the prompts. AIM 1.1.0 downloads any missing
MATLAB Runtime R2025b components from MathWorks during installation, so
keep your internet connection active. An existing R2024a installation
supports the original AIM version and cannot run AIM 1.1.0.

If AIM 1.0 is already installed, keep the new default folder,
`Pusan National University\AIM 1.1.0` under Program Files. This keeps
the new application files separate from those in the original `AIM` folder.
Check the version in the lower-right corner of the launcher.

Open AIM, select a case under **Examples** and choose **Open**. Review
the inputs in the module window before you start the calculation.
