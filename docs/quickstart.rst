.. _quickstart:

Quick start with prepared FG2 inputs
====================================

This example connects prepared data to gene contributions and cell scores.
It retains the tutorial's **FG2, 14 components, 35 genes and negative pole**.
For a new phenotype, choose and document its model settings separately.

Prepare these files using :ref:`usage_prepare`, or export equivalent labeled
inputs from an existing analysis. The names below are an input contract,
not a claim that the archive contains files with exactly these names.

.. list-table:: Input files
   :header-rows: 1
   :widths: 30 70

   * - File
     - Contents
   * - ``expression.csv``
     - Regional expression: regions × genes.
   * - ``FG2.csv``
     - Observed FG2: regions × one column.
   * - ``FG2_nulls.csv``
     - Spatial-null maps: regions × permutations.
   * - ``DS.csv``
     - Gene identifiers and a column named ``DS``.
   * - ``adata.h5ad``
     - Prepared cortical cells, gene identifiers and ``obs['Subcluster']``.
       A cached ``layers['gss']`` avoids GSS recomputation.

See :ref:`input_contract` for identifier, orientation and metadata requirements.
The small synthetic `modular-input notebook
<https://github.com/SpaTrek/ZOOM/blob/main/examples/modular_inputs.ipynb>`_
checks installation without requiring these research inputs.

Load inputs and construct the model
-----------------------------------

Set the input directory and a new output directory before starting Python:

.. code-block:: bash

   export ZOOM_TUTORIAL_DATA=/path/to/prepared_inputs
   export ZOOM_TUTORIAL_OUTPUT=/path/to/results/FG2_tutorial

.. code-block:: python

   import json
   import os
   from importlib.metadata import version
   from pathlib import Path

   import pandas as pd
   import scanpy as sc
   from zoom import ZOOM_SC
   from zoom.nulls import available_cpus

   data_root = Path(os.environ["ZOOM_TUTORIAL_DATA"])
   output = Path(os.environ["ZOOM_TUTORIAL_OUTPUT"])
   expression = pd.read_csv(data_root / "expression.csv", index_col=0)
   SBP = pd.read_csv(data_root / "FG2.csv", index_col=0)
   SBP_perm = pd.read_csv(data_root / "FG2_nulls.csv", index_col=0)
   ds = pd.read_csv(data_root / "DS.csv", index_col=0)
   adata = sc.read_h5ad(data_root / "adata.h5ad")
   n_jobs = available_cpus(-1)

   zoom_obj = ZOOM_SC(
       adata=adata, expression=expression, SBP=SBP, SBP_perm=SBP_perm,
       DS=ds, processed=True, best_comp=14, cv=10, seed=123,
       n_jobs=n_jobs,
   )

``processed=True`` is appropriate for these prepared inputs. It skips raw QC
but still computes GSS if the named layer is missing. Existing GSS is reused
with either value of ``processed``. See :ref:`gss_cache` before loading a large
RNA-only dataset or changing its preprocessing.

ZOOM aligns regions and intersects regional and single-cell genes by identifier.
Use ``ZOOM`` instead of ``ZOOM_SC`` for gene-level analysis without single-cell
data. The retained gene universe may then differ because no single-cell
intersection is performed.

Estimate gene contributions and score cells
-------------------------------------------

.. code-block:: python

   zoom_obj.get_gene_contrib(metric="VIP")
   zoom_obj.get_SBP_score(
       direction=False, gene_size=35, fdr_method="group_bh",
       alpha=0.1, group="Subcluster", min_score=3,
   )

The fixed component count is used directly. Optional model-performance
evaluation does not reselect components in this example:

.. code-block:: python

   RUN_MODEL_EVALUATION = False
   if RUN_MODEL_EVALUATION:
       zoom_obj.cv_PLSR(repeats_pred=101)
       print(zoom_obj.PLS_r, zoom_obj.PLS_Q2, zoom_obj.PLS_p_perm)

For a short execution check, use a small prepared cell file and, before
constructing the object, a small null subset such as ``SBP_perm.iloc[:, :8]``.
One prediction repeat can check the optional CV stage. These settings test
execution; they do not reproduce full-data scores or provide final inference.
For the established FG2 analysis, retain its full reference, saved null maps
and documented repeat count.

Save outputs and the GSS cache
------------------------------

.. code-block:: python

   output.mkdir(parents=True, exist_ok=False)
   zoom_obj.PLS_report.to_csv(output / "gene_contributions.csv")
   zoom_obj.SBP_scores.to_csv(output / "cell_scores.csv")
   zoom_obj.adata.write_h5ad(output / "FG2_cached.h5ad")

   settings = {
       "phenotype": "FG2", "components": 14, "metric": "VIP",
       "gene_size": 35, "direction": "negative", "seed": 123,
       "fdr_method": "group_bh", "alpha": 0.1, "group": "Subcluster",
       "permutations": SBP_perm.shape[1], "n_jobs": n_jobs,
       "input_directory": str(data_root.resolve()),
       "versions": {name: version(name) for name in
                    ["zoom", "numpy", "pandas", "scikit-learn", "anndata"]},
   }
   (output / "settings.json").write_text(json.dumps(settings, indent=2) + "\n")

The output directory must be new, so rerunning this export cannot replace
earlier results. Retain the repository commit and spatial/AHBA preparation
settings with these outputs. The saved h5ad contains GSS, gene metadata and
cell scores; it does not serialize the fitted model or its PLS permutation tables.

Continue with :ref:`gss_cache` to change the gene count, :ref:`result_interpretation`
to interpret the columns, or :ref:`cli_guide` to run this workflow from a shell.
