.. _cli_guide:

Command-line analysis
=====================

Install the current package from ``SpaTrek/ZOOM`` as described in
:doc:`installation`. Both ``zoom run`` and ``python -m zoom run`` call the
existing Python analysis methods. Inspect all options with ``zoom run --help``.

Prepare the labeled CSV and h5ad files described in :ref:`input_contract`.
The CLI consumes prepared null maps; generate them with the chosen spatial
method before running the analysis. It does not download research data or
select the PLS component count automatically.

Gene-level analysis
-------------------

Run from the directory containing the prepared input files:

.. code-block:: bash

   zoom run --expression expression.csv --sbp FG2.csv \
     --permutations FG2_nulls.csv --components 14 \
     --n-jobs -1 --output-dir results/FG2_genes

The default metric is VIP. Use ``--metric RC`` for regression coefficients or
``--metric PLS1 --bootstraps 1000`` for bootstrap-normalized PLS1 weights.
Gene-level permutation testing uses all supplied null maps.

Model-performance evaluation is optional. Add ``--prediction-repeats 101 --cv 10``
to evaluate cross-validated prediction and its spatial permutation statistic.
It is skipped by default to avoid an unrequested repeated CV stage. Components
remain fixed at the explicitly supplied value.

Single-cell scoring
-------------------

This command follows the negative-pole, 35-gene FG2 tutorial:

.. code-block:: bash

   zoom run --expression expression.csv --sbp FG2.csv \
     --permutations FG2_nulls.csv --components 14 \
     --adata adata.h5ad --ds DS.csv --processed \
     --gene-size 35 --direction negative \
     --fdr-method group_bh --group Subcluster --alpha 0.1 \
     --save-adata --n-jobs -1 --output-dir results/FG2_cells_35

``--processed`` skips raw QC for prepared data. A named GSS layer is reused;
missing GSS is calculated. Without ``--processed`` and without cached GSS, the
default QC retains cells with at least 250 genes and genes present in at least
50 cells. ``--min-genes``, ``--min-cells`` and ``--neighbors`` expose these settings.
The actual annotation column must match ``--group``.

Reuse the saved GSS for a different gene count:

.. code-block:: bash

   zoom run --expression expression.csv --sbp FG2.csv \
     --permutations FG2_nulls.csv --components 14 \
     --adata results/FG2_cells_35/scored.h5ad \
     --gene-size 40 --direction negative \
     --fdr-method group_bh --group Subcluster --alpha 0.1 \
     --n-jobs -1 --output-dir results/FG2_cells_40

The saved file contains DS, so ``--ds`` is no longer required. This refits PLS
on the retained genes and reuses GSS. Use the same Python object when repeated
scoring should also reuse fitted gene contributions; see :ref:`gss_cache`.

Outputs
-------

.. list-table:: Files written to the output directory
   :header-rows: 1
   :widths: 40 60

   * - File
     - Contents
   * - ``gene_contributions.csv``
     - Gene-level ``Weight``, ``Sign`` and ``p_perm``.
   * - ``gene_weights_null.csv``, ``gene_signs_null.csv``
     - Gene contributions from null phenotypes.
   * - ``run.json``
     - Input paths, arguments, versions, retained dimensions, CPU count,
       GSS reuse and optional model-performance statistics.
   * - ``predictions.csv``, ``prediction_correlations.csv``
     - Written when model-performance evaluation is requested.
   * - ``cell_scores.csv``
     - Written when an h5ad is supplied.
   * - ``scored.h5ad``
     - Written with ``--save-adata``; includes reusable GSS and cell scores.

The output directory must be new or empty. Input files are not overwritten.
``--n-jobs -1`` uses available CPUs subject to scheduler and affinity limits;
a positive value requests a smaller worker count. Each worker uses one BLAS
thread. The CLI returns a nonzero status for invalid inputs or failed analysis.

For a short execution check, prepare a small null file and cell subset and use
``--prediction-repeats 1`` if CV is needed. Report the full planned reference,
null count and repeat count for inference. Small execution checks are not
substitutes for the published analysis settings.
