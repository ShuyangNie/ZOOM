Installation
============

Install the current analysis repository in a dedicated environment. Python 3.9
and 3.11 are checked in continuous integration; Python 3.11 is used below.

.. code-block:: bash

   conda create -n zoom_env python=3.11
   conda activate zoom_env
   git clone https://github.com/SpaTrek/ZOOM.git
   cd ZOOM
   python -m pip install .
   python -m pip check
   zoom --help

``python -m zoom`` is equivalent to the installed ``zoom`` command. Use this
form if another executable named ``zoom`` is already on your PATH. Install
from ``SpaTrek/ZOOM``; this site's separate documentation repository retains
historical code and is not the current package installation source.

Installation includes the core Python dependencies, including abagen and
neuromaps. Research data and atlas resources are downloaded separately.

Optional spatial models
------------------------

From the analysis repository root:

.. code-block:: bash

   python -m pip install '.[spatial]'
   python -m pip install '.[eigenstrapping]'

The ``spatial`` extra installs BrainSMASH and BrainSpace for Moran spectral
randomization. The ``eigenstrapping`` extra installs the tested Eigenstrapping
adapter dependencies. Spin tests and imported null maps need no extra.
Install both with ``python -m pip install '.[spatial,eigenstrapping]'`` to run
the complete `modular-input notebook
<https://github.com/SpaTrek/ZOOM/blob/main/examples/modular_inputs.ipynb>`_.

Eigenstrapping currently requires NumPy < 2 and SciPy < 1.14, together with
compatible LaPy and netneurotools versions. These constraints are included in
the extra. Keep this environment separate from software requiring newer
versions of those dependencies.

Jupyter and CPU allocation
--------------------------

To use this environment from Jupyter:

.. code-block:: bash

   python -m pip install ipykernel
   python -m ipykernel install --user --name zoom_env --display-name "Python (ZOOM)"

Select that kernel when opening a notebook. Confirm the imported package with
``import zoom; print(zoom.__file__)`` if an older installation appears to be used.

For Python analyses, limit nested BLAS threads before starting Python:

.. code-block:: bash

   export OPENBLAS_NUM_THREADS=1
   export OMP_NUM_THREADS=1
   export MKL_NUM_THREADS=1

Parallel tasks then use the requested ``n_jobs``. Run scheduler jobs inside
their allocated resources. ``zoom.nulls.available_cpus(-1)`` accounts for
process affinity and ``SLURM_CPUS_PER_TASK``; the CLI uses this limit and bounds
nested BLAS threads automatically. More workers also require sufficient memory.

Updating and recording the version
----------------------------------

From the analysis checkout:

.. code-block:: bash

   git pull --ff-only
   python -m pip install .
   git rev-parse HEAD

The development repository may contain changes under the same package version.
Record the commit as well as package versions for a reproducible analysis.
Use ``python -m pip install -e .`` when you intend imports to follow changes
in your local checkout.

Paper and R workflows
---------------------

Core PLS and cell scoring do not require R. The complete paper environment,
figure inputs and analysis-specific R scripts are described in
:ref:`paper_reproduction` and the analysis repository's ``paper/README.md``.

The separate ``run_hdWGCNA_py`` launcher requires the external
``Metacell.R``, ``run_hdWGCNA.R`` and ``ModulePreservation.R`` scripts, with
their expected command-line arguments. Set ``script_dir=`` or
``ZOOM_R_SCRIPTS`` and provide Rscript on PATH, or use ``rscript=``.
Use ``R=None`` without environment modules. The paper's R scripts have their
own entry points and are not drop-in replacements for this launcher.
