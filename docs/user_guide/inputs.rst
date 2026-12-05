.. _input_contract:

Input formats and alignment
===========================

ZOOM requires registered spatial inputs. Matching row identifiers establishes
correspondence; it does not perform anatomical registration, atlas conversion
or expression imputation.

Regional matrices
------------------

.. list-table:: Python inputs
   :header-rows: 1
   :widths: 25 30 45

   * - Argument
     - Shape
     - Identifiers
   * - ``expression``
     - Regions × genes
     - Unique region index and unique gene columns.
   * - ``SBP``
     - Regions × 1
     - Region index; exactly one phenotype column.
   * - ``SBP_perm``
     - Regions × permutations
     - Region index; each column is one null map.
   * - ``DS``
     - Genes × metadata
     - Unique gene index and a numeric ``DS`` column.

Supply DataFrames or CSV paths. CSV files have a header and identifiers in the
first column. Python region indices must have compatible types, such as all
integers or all strings. The CLI reads identifiers as strings and preserves
leading zeros; ``001`` and ``1`` are distinct identifiers there.

``ZOOM`` reorders phenotype and null rows to the expression index. Extra spatial
rows may be present, but every retained region must have finite expression,
phenotype and null values. A missing region is an input error, not a zero.
Gene identifiers must use a common naming system across expression, DS and h5ad.
Alias conversion is not performed automatically.

All null maps must use the same spatial domain, mask and registration as the
observed phenotype. If imported maps have permutations in rows, use
``generate_nulls(..., method='precomputed',
null_kwargs={'surrogates': maps, 'permutation_axis': 0})`` to convert their
orientation explicitly. See :ref:`modular_inputs` for complete examples.

Single-cell input
------------------

``adata`` may be an AnnData object or an h5ad path. Cells occupy rows and genes
occupy columns. Keep unique cell and gene names. ``ZOOM_SC`` retains genes shared
with ``expression`` and aligns gene metadata by name.

* Use ``layers['gss']`` for an existing GSS matrix. Its values follow
  ``obs_names`` and ``var_names`` in the same AnnData object.
* Supply DS through ``DS=`` or a gene-indexed DataFrame in
  ``adata.uns['GENE_STATS']`` with a column named ``DS``.
* ``group_bh`` requires a nonmissing cell-annotation column, such as
  ``adata.obs['Subcluster']``. Strings and categorical labels work.
* UMAP plotting additionally requires ``adata.obsm['X_umap']``. A UMAP is not
  needed for PLS or cell scoring.
* Region enrichment requires anatomical labels and, for donor-level results,
  donor identifiers. These columns are separate from the scoring group.

DS describes cross-donor spatial consistency of a gene's regional expression.
It is not a single-cell expression statistic. If another spatial-expression
resource replaces AHBA, supply its matching, justified stability estimates
for ``ZOOM_SC``; ``ZOOM`` alone does not require DS.

Saving prepared inputs
----------------------

After the preparation workflow, export the matrices for Python or CLI use:

.. code-block:: python

   hcp_expr.to_csv("expression.csv")
   hcp_ds.to_csv("DS.csv")
   SBP.to_csv("FG2.csv")
   SBP_perm.to_csv("FG2_nulls.csv")
   adata.write_h5ad("adata.h5ad")

Name the phenotype files according to the map actually prepared. Retain the
atlas, medial-wall mask, donor selection, normalization, null method, seed and
software versions alongside these files. DataFrame ``attrs`` are not retained
by CSV export; save the null-generation provenance separately.
