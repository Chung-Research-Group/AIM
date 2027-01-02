Installation
============

Windows standalone application
------------------------------

Use **AIM 1.1.0** on 64-bit Windows to work with the four
:doc:`desktop modules <modules>` without a MATLAB license.

1. In the ``bin`` folder of the AIM 1.1.0 repository, locate
   ``AIM_Installer_v_1.1.0.exe`` and ``SHA256SUMS.txt``. For published
   installers, see `AIM releases <https://github.com/Chung-Research-Group/AIM/releases>`_.
2. Follow the `checksum instructions <https://github.com/Chung-Research-Group/AIM/blob/main/bin/README.md#check-the-download>`_
   and run the installer. Stay connected to the internet so it can download
   any missing MATLAB Runtime R2025b components from MathWorks.
3. The default installation folder is ``C:\Program Files\AIM\1.1.0\``.
   If AIM 1.0 is already installed, keep the two versions in separate folders.
4. Open AIM. To try a sample calculation, choose a case under **Examples**
   and select **Open**. Review the inputs before you run it.

For the version used in the :doc:`AIM paper <citation>`, choose
``AIM_Installer_v_1.0.exe`` in the
`original release <https://github.com/Chung-Research-Group/AIM/tree/v1.0.0/bin>`_.
It uses MATLAB Runtime R2024a.

To run API cases, including those prepared by an agent, follow the
MATLAB setup below.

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
