.. _paper_reproduction:

Reproducing published figures
=============================

The computational notebooks for the final Nature Methods article are in
`SpaTrek/ZOOM/paper <https://github.com/SpaTrek/ZOOM/tree/main/paper>`_. Work from
that analysis checkout, not the historical ``paper/`` directory in this
documentation repository.

There are 20 figure notebooks covering 5 main, 6 Extended Data and 9
Supplementary figures, plus 11 analysis notebooks. The general tutorial and
the paper workflows serve different purposes: use each figure's archived
settings for its reproduction. In particular, the tutorial's 35-gene FG2
example is separate from the archived paper's 30-gene FG2 analysis.

Install the paper environment
-----------------------------

.. code-block:: bash

   git clone https://github.com/SpaTrek/ZOOM.git
   cd ZOOM
   conda env create -f paper/environment.yml
   conda activate zoom-paper
   python -m pip install -r paper/requirements.txt
   python -m pip install --no-deps -e .

Additional spatial backends use ``paper/requirements-spatial.txt``. R analyses
have their own package and script requirements; consult the current
`paper README <https://github.com/SpaTrek/ZOOM/blob/main/paper/README.md>`_.

Set inputs and isolated outputs
-------------------------------

.. code-block:: bash

   export ZOOM_DATA_ROOT=/path/to/AHBA_sc
   export ZOOM_SOURCE_DATA=/path/to/published_source_data
   export ZOOM_OUTPUT_ROOT=/path/to/figure_results
   export OPENBLAS_NUM_THREADS=1
   export OMP_NUM_THREADS=1
   export MKL_NUM_THREADS=1
   python paper/run.py preflight
   python paper/run.py list

The `data manifest
<https://github.com/SpaTrek/ZOOM/blob/main/paper/data_manifest.json>`_ identifies
required files and generating stages. Preflight reports missing inputs instead
of replacing them. Preserve the archive's ``AHBA_sc`` directory structure.

Two routes to figures
---------------------

To replot panels supported entirely by the publisher's Source Data:

.. code-block:: bash

   python paper/run.py download-sources
   python paper/run.py figures --source-only --exclude-experiments --keep-going

To use the full prepared computational inputs:

.. code-block:: bash

   python paper/run.py figures --exclude-experiments --keep-going

The exclusion flag omits main Fig. 5 and Extended Data Fig. 6. A single figure
can be selected with, for example, ``--figure fig4``. Use ``list`` to obtain valid
panel identifiers. Results and a per-panel JSON report are written below the
configured output directory. Expensive upstream stages are separate analysis
entry points; rendering archived results does not rerun those stages.

Validation and provenance
-------------------------

The audit executed all 75 non-experimental plotting entry points using archived
and generated inputs. Source Data comparisons, bounded FG2 checks, AHBA
preparation checks and the validated software environment are documented in
`VALIDATION.md <https://github.com/SpaTrek/ZOOM/blob/main/paper/VALIDATION.md>`_.

Full reconstruction from public downloads is not yet certified. Public archive
completeness and several historical parameter differences remain documented.
The old pathway-scoring script assigned gene labels in a different order;
correctly aligned scores differ from the historical tables. This affects the
pathway displays in Fig. 3f and Extended Data Fig. 4d and requires reassessing
the pathway correlations in Fig. 3d. The released calculation preserves gene
identifiers. See `PROVENANCE.md
<https://github.com/SpaTrek/ZOOM/blob/main/paper/PROVENANCE.md>`_ before interpreting
cached plots as independently reproduced calculations.

Full null benchmarks, parameter sweeps and network fitting can exceed one hour.
Use bounded checks to establish execution and schedule full analyses separately.
Record the commit, input provenance and planned statistical settings with the
generated results.
