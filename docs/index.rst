ZOOM documentation
==================

ZOOM links spatial brain phenotypes to regional gene expression and single-cell
transcriptomes. It combines spatially informed gene contributions with
gene-specificity scores to identify associated cell populations.

The method is described in `Nie et al., Nature Methods (2026)
<https://doi.org/10.1038/s41592-026-03348-8>`_. Install the current analysis package
from `SpaTrek/ZOOM <https://github.com/SpaTrek/ZOOM>`_. This tutorial is maintained
in `ShuyangNie/ZOOM <https://github.com/ShuyangNie/ZOOM>`_.

.. figure:: demonstration.png
   :align: center

   Overview of the ZOOM workflow.

Choose a starting point
-----------------------

* **New users:** install ZOOM, then follow :ref:`quickstart` with prepared inputs.
* **Python analyses:** follow :ref:`usage` for preparation, PLS and cell scoring.
* **Command-line analyses:** use :ref:`cli_guide` to produce tables and a run record.
* **AI-assisted analyses:** use :ref:`agent_guide` to provide a phenotype to an agent.
* **Alternative spatial or AHBA methods:** see :ref:`modular_inputs`.
* **Published figures:** use :ref:`paper_reproduction` and its validation records.

The worked tutorial retains **FG2**, the sensorimotor-to-visual gradient, with
**14 fixed PLS components**. Its negative-pole scoring example uses 35 genes.
These settings are explicit; the paper notebooks retain their own archived
settings, including the 30-gene FG2 analysis.

.. toctree::
   :maxdepth: 2
   :caption: Getting started

   installation
   quickstart
   user_guide/inputs
   cli
   agent

.. toctree::
   :maxdepth: 2
   :caption: Analysis workflows

   usage
   user_guide/gss_cache
   user_guide/modular_inputs
   user_guide/results
   reproduction

.. toctree::
   :maxdepth: 2
   :caption: Reference and support

   troubleshooting
   compatibility
   changes
   api
   references

Support and license
-------------------

Report reproducible issues through `GitHub
<https://github.com/SpaTrek/ZOOM/issues>`_. Include the installed commit or
version, input dimensions, command or code, and the complete error message.

Developed by Shuyang Nie, Zhejiang University. Contact: 22419029@zju.edu.cn.
The source code is distributed under the MIT License.
