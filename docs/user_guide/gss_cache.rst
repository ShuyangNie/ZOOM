.. _gss_cache:

GSS reuse and repeated analyses
===============================

``ZOOM_SC`` computes GSS when ``adata.layers['gss']`` is absent and reuses it
when present. ``processed`` controls preparation of RNA input; it is not a
declaration that an unlabelled matrix contains GSS.

.. list-table:: Constructor behavior
   :header-rows: 1
   :widths: 25 20 55

   * - GSS layer
     - ``processed``
     - Action
   * - Present
     - Either value
     - Align genes and DS, reuse GSS, and skip raw-expression QC.
   * - Absent
     - ``False``
     - Apply the configured QC, prepare neighbors, and calculate GSS.
   * - Absent
     - ``True``
     - Skip raw QC, prepare missing prerequisites, and calculate GSS.

Existing neighbor graphs are reused. The ``d`` parameter controls neighborhood
construction when a graph is missing. GSS computation can be expensive for a
large RNA reference; save the prepared result for subsequent analyses.

Change the gene count on the same object
----------------------------------------

Continue from :ref:`quickstart` after ``get_gene_contrib``:

.. code-block:: python

   scores_by_size = {}
   for gene_size in [35, 40]:
       zoom_obj.get_SBP_score(
           direction=False, gene_size=gene_size, fdr_method="group_bh",
           alpha=0.1, group="Subcluster", min_score=3,
       )
       scores_by_size[gene_size] = zoom_obj.SBP_scores.copy()
       scores_by_size[gene_size].to_csv(output / f"cell_scores_{gene_size}.csv")

Only the cell-scoring stage is rerun. GSS and the fitted gene contributions are
reused. Each call replaces ``SBP_scores`` and the score columns in ``obs``, so
copy or export each result before the next call. Changing the SBP, null maps,
component count or gene-contribution metric requires the corresponding PLS
calculation again.

Resume in another session
--------------------------

.. code-block:: python

   resumed = ZOOM_SC(
       adata=output / "FG2_cached.h5ad",
       expression=expression, SBP=SBP, SBP_perm=SBP_perm,
       best_comp=14, cv=10, seed=123, n_jobs=n_jobs,
   )
   resumed.get_gene_contrib(metric="VIP")
   resumed.get_SBP_score(
       direction=False, gene_size=40, fdr_method="group_bh",
       alpha=0.1, group="Subcluster",
   )

The saved file contains DS in ``GENE_STATS`` and GSS in its named layer.
No separate ``DS`` argument is needed. PLS is refitted here because h5ad does not
store the Python model's fitted PLS attributes. The :ref:`cli_guide` supports
the same pattern through ``--save-adata`` and a subsequent ``--adata scored.h5ad``.

Keep the RNA reference and cache distinct
-----------------------------------------

Within a constructed ``ZOOM_SC``, ``adata.X`` refers to the GSS matrix and the
``gss`` layer remains available. The h5ad format stores both entries, so the
file can be larger than an X-only file. Save to a new path and retain the
original RNA reference for analyses that require expression values.

A cached GSS layer is reused as supplied; there is no automatic fingerprint
comparison with earlier RNA, normalization or graph settings. If those inputs
change, recompute GSS from the intended RNA reference. Simply removing ``gss``
from a constructed object is insufficient because its ``X`` already contains
GSS. For older objects whose GSS layer was deleted, see the explicit migration
instructions in :ref:`usage_class`.
