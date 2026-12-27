Installation
============

Windows standalone application
------------------------------

The repository contains a Windows installer at
``bin/AIM_Installer_v_1.0.exe``.

1. Download the installer from the
   `bin directory <https://github.com/Chung-Research-Group/AIM/tree/main/bin>`_.
2. Run it and follow the installation prompts.
3. Install the matching MATLAB Runtime if prompted.

The compiled application runs on Windows without a MATLAB license. The
version 1.0 installer has the original interface. To follow the annotated
:doc:`module previews <modules>`, run the current MATLAB source.

.. _run-from-source:

Run from source
---------------

Source use requires MATLAB R2024a or newer.

.. code-block:: console

   git clone https://github.com/Chung-Research-Group/AIM.git
   cd AIM

In MATLAB, set **Current Folder** to the repository root (the folder that
contains ``src``). Run these commands in the Command Window.

.. code-block:: matlab

   addpath('src')
   Main_app

.. figure:: _static/AIM_launcher.png
   :width: 940px
   :align: center
   :alt: AIM launcher with four module buttons above Recent files on the left and Examples on the right.

   Select a module to open its workspace. To start with sample data, choose
   a case under **Examples** and select **Open**. AIM loads the inputs and
   waits for you to run the calculation.

Select the AIM logo in a workspace to return to the launcher. **Recent files**
lists the inputs you opened during the current MATLAB session. Closing the
launcher leaves the module windows open.

Build a standalone application
------------------------------

Packaging requires MATLAB Compiler R2024a or newer. Open ``AIM_Build.prj`` and
use MATLAB's **Package** action. Standalone builds are platform-dependent and
must use a MATLAB Runtime version matching the MATLAB Compiler release and
update used for packaging.

See the repository's
`build guide <https://github.com/Chung-Research-Group/AIM/blob/main/build/README.md>`_
for deployment details.
