Installation
============

Windows standalone application
------------------------------

The repository contains a Windows installer at
``bin/AIM_Installer_v_1.0.exe``.

1. Download the installer from the
   `bin directory <https://github.com/Chung-Research-Group/AIM/tree/main/bin>`_.
2. Run it and follow the installation prompts.
3. Install MATLAB Runtime R2024a if prompted by this version 1.0 installer.

The compiled application runs on Windows without a MATLAB license. The
version 1.0 installer has the original interface. To use the interface
shown in the :doc:`module guides <modules>`, run AIM from source.

.. _run-from-source:

Run from source
---------------

Use MATLAB R2025a or newer. To fit data in IsoFit or HeatFit, install
Optimization Toolbox. If you plan to use **MultiStart**, you'll also
need Global Optimization Toolbox.

.. _aim-source-setup:

Set up the source folder
~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: console

   git clone https://github.com/Chung-Research-Group/AIM.git
   cd AIM

In MATLAB, set **Current Folder** to the AIM folder that contains
``src`` and ``examples``. Run this command once per session.

.. code-block:: matlab

   addpath('src')

You can now :doc:`use AIM with your own AI agent <ai-assistants>` or
:doc:`run a study from MATLAB <matlab-api>`.

Open the desktop app
~~~~~~~~~~~~~~~~~~~~

To open the launcher, run the following command in the same session.

.. code-block:: matlab

   Main_app

To open a module directly, enter ``IsoFit``, ``HeatFit``, ``MixPred`` or
``BreakLab`` in the Command Window. If an older script opens a module
by name, remove the ``Preview`` suffix from that call.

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

Use MATLAB R2025a or newer on Windows with the matching MATLAB Compiler.
To build the installer for **MATLAB Runtime R2025b**, open ``AIM_Build.prj``
in MATLAB R2025b. The project uses web delivery, so the installer downloads
the required Runtime components from MathWorks during installation.

The installer packages the desktop app, its calculations and the
example data. MATLAB Runtime runs the compiled app.

The compiler release determines the Runtime release. For example, a build
made in R2025a requires Runtime R2025a. An existing Runtime installation
must have the same release and an equal or later update level.

See the repository's
`build guide <https://github.com/Chung-Research-Group/AIM/blob/main/build/README.md>`_
for deployment details.
