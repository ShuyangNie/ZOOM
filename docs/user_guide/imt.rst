.. _usage_imt:

Imaging-transcriptomics
=======================

.. _usage_class:

Construct main class of ``zoom``
--------------------------------

After preparing the required data, we construct ``ZOOM_SC``, the main object used in ``zoom`` class,
using the following code:

.. code-block:: python

    >>> from zoom import ZOOM_SC
    >>> zoom_obj = ZOOM_SC(
            adata=adata,
            DS=hcp_ds,
            processed=True,  # GSS already computed on the preparation page
            expression=hcp_expr,
            SBP=SBP,
            SBP_perm=SBP_perm,
            best_comp=14,  # fixed component count for the FG2 example
            cv=10
        )

Notably, if you only wish to explore the conventional imaging–transcriptomics paradigm and do not
intend to extend to scRNA-seq dataset, you construct a ``ZOOM`` object, in which case providing an
additional ``adata`` is unnecessary:

.. code-block:: python

    >>> from zoom import ZOOM
    >>> zoom_obj = ZOOM(
            expression=hcp_expr,
            SBP=SBP,
            SBP_perm=SBP_perm,
            best_comp=14,  # fixed component count for the FG2 example
            cv=10
        )

.. note::
    For all analyses on this page, both the ``ZOOM`` object and the ``ZOOM_SC`` object are equally
    applicable. However, if you intend to perform downstream single‑cell analyses, be sure to
    construct a ``ZOOM_SC`` object and prepare the ``adata``.

For this FG2 example, ``best_comp=14`` reuses the established component count.
For a new phenotype, the default ``best_comp=None`` enables component selection.
``DS=hcp_ds`` supplies the donor differential stability computed on the preparation
page. Alternatively, store a gene-indexed DataFrame containing ``DS`` in
``adata.uns['GENE_STATS']``. DS cannot be reconstructed from single-cell data alone.
When ``adata.layers['gss']`` is absent, GSS is computed automatically. Use
``processed=False`` for QC/preprocessing of raw RNA, or ``processed=True`` to
skip raw preprocessing. When the GSS layer is present, both modes skip raw QC
and reuse it, while still aligning genes and filling missing gene metadata.

The object's ``adata.X`` refers to the same matrix as ``adata.layers['gss']``
for downstream scoring. The layer is retained: changing ``gene_size`` on the
same object, constructing another object from ``zoom_obj.adata``, or saving
that AnnData to h5ad and reloading it does not recalculate GSS. The constructor
does not write this cache back to the original RNA file; explicitly save
``zoom_obj.adata.write_h5ad('cached_gss.h5ad')`` to reuse it in another session.
This saves single-cell data and metadata, not the object's fitted PLS results.
X and the GSS layer share memory in the constructed object; h5ad stores both
entries separately, so the saved file can be larger than an X-only file.
Keep the input RNA object/file separately if it is needed for other analyses.

Old versions deleted the GSS layer after assigning it to ``adata.X``. For an
old object **only when you know that X already contains GSS**, restore its cache
before reconstruction or saving:

.. code-block:: python

    zoom_obj.adata.layers['gss'] = zoom_obj.adata.X

Do not apply this assignment to raw RNA. Without a named GSS layer, the
constructor treats X as expression and calculates GSS.

SBP and permutation rows are aligned to the AHBA region labels, with missing
or nonfinite retained regions rejected.

Arguments to :func:`zoom.core.ZOOM` and :func:`zoom.core.ZOOM_SC`
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

.. class:: best_comp int, default None

  Optimal number of PLS-R components. If None, ``zoom`` will determine it via cross-validation.

.. class:: cv int, default 10

  Number of cross-validation folds.

.. _usage_plsr:

Partial least squares regression
--------------------------------

Partial least squares regression (PLS‑R) model is widely used to associate SBPs with AHBA gene
expression profile. ``zoom`` adopts the `cross‑validation approach used by Wang, Y. et. al.
<https://doi.org/10.1016/j.celrep.2024.113770>`_ to determine the optimal component number for
PLS-R model. Further, ``zoom`` evaluate how well weighted gene combinations predict SBPs, and
assess whether predictive performance reflects genuine biological underpinnings or spatial
autocorrelation utilizing permutated SBPs. The PLS‑R analysis can be implemented with the
following code and we can print Pearson's correlation between observed and predicted SBP,
:math:`Q^2` (cross-validation :math:`R^2`) and :math:`p_perm`:

.. code-block:: python

    >>> zoom_obj.cv_PLSR(
            repeats_pred=101
        )
    >>> print(zoom_obj.PLS_r, zoom_obj.PLS_Q2, zoom_obj.PLS_p_perm)
    0.8020500907513676  0.6419170826488139  0.001

.. figure::  images/PLSR_prediction.png
   :align:   center

   Dot plot of SBP value and PLS-R prediction, with empirical null distribution of Pearson's
   correlation between SBP value and PLS-R predictions trained on permutated SBPs shown on embedded
   histogram.

The FG2 model already has ``best_comp=14``. This call evaluates prediction
performance without searching for another component count. For a different
phenotype, construct a separate model with ``best_comp=None`` to enable
component selection using ``ncomps`` and ``repeats_cv``. Record the search design
and do not assume the FG2 count applies to another dataset.

The PLS permutation-scoring definition is retained. See
:ref:`result_interpretation` for the observed and null comparisons.

Arguments to class method :func:`ZOOM_SC.cv_PLSR`
+++++++++++++++++++++++++++++++++++++++++++++++++

.. class:: ncomps {list, numpy.ndarray} optional, default range(1,16)

  Candidate counts used only when ``best_comp`` is None.

.. class:: repeats_cv int, default 30

  Repeats for component selection, used only when ``best_comp`` is None.

.. class:: repeats_pred int, default 101

  How many times should model performance evaluation be run? The final performance is defined as the
  median Pearson's correlation among ``repeats_pred`` times repeats.

After running the above class method, the PLS‑R results are stored as attributes of ``ZOOM_SC``.

.. class:: PLS_r float

  Median Pearson's correlation between predicted SBP value and observed SBP value.

.. class:: PLS_Q2 float

  Median predictive accuracy of PLS-R model.

.. class:: PLS_p_perm float

  P-value of spatial permutation test, defined as the proportion of null distribution that exceeded the
  real model performance.

.. _usage_gene:

Gene contribution statistics
----------------------------

Next, we aim to quantify each gene's contribution in predicting SBPs using the AHBA dataset. ``zoom``
provides three PLS statistics, namely variable importance in PLS projection (VIP), regression coefficient
(RC), and normalized PLS1 weight (PLS1). VIP serves as an example here. ``zoom`` also simultaneously
evaluates whether gene contributions represent spatial‑autocorrelation‑driven false positives by comparing
to permuted SBPs:

.. code-block:: python

    >>> zoom_obj.get_gene_contrib(metric="VIP")
    >>> zoom_obj.PLS_report
                Weight  Sign  p_perm
    gene
    A1BG      0.746265    -1   0.339
    A1BG-AS1  1.040469    -1   0.244
    AAAS      0.935083    -1   0.145
    AAED1     0.790452     1   0.070
    ...            ...   ...     ...
    ZYX       0.625381    -1   0.414
    ZZEF1     0.803275    -1   0.240
    ZZZ3      0.843117    -1   0.195
    [7773 rows x  3 columns]

Here, a positive ``Sign`` indicates the gene points in the positive direction of the given SBP, and
a negative Sign indicates the opposite. ``Weight`` denotes the gene’s contribution to the PLS‑R prediction,
and ``p_perm`` is the gene‑level p‑value from the spatial permutation test. Since VIP is unsigned, the ``Sign``
reported for VIP is taken from RC.

.. note::
    You may notice that the number of genes in ``zoom_obj.PLS_report`` (7773) does not match the original
    AHBA dataset (7973). This is because when constructing a ``ZOOM_SC`` object, ``zoom`` automatically
    filters the genes in ``adata`` and the AHBA dataset, retaining only their intersection.

Arguments to class method :func:`ZOOM_SC.get_gene_contrib`
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

.. class:: metric str, default "VIP"

  The statistical metric used to quantify gene contribution to PLS-R prediction. Must be one of {"PLS1",
  "RC", "VIP"}.

  - PLS1: Normalized PLS1 weights estimated through bootstrap strategy, please also specify ``n_boot=1000``
    if you use PLS1.
  - RC: Regression coefficient.
  - VIP: Variable importance in projection.

.. _usage_size:

Optional gene-count sensitivity analysis
----------------------------------------

The worked tutorial retains ``gene_size=35``. You can explore other counts
without changing the fixed 14-component model:

.. code-block:: python

    Q2_stats = zoom_obj.test_gene_size(
        gene_sizes=[30, 40, 50, 75, 100], repeats_pred=101,
    )

Genes are ranked by ascending ``p_perm`` and descending ``Weight``. By default,
the model uses the union of up to n positive and n negative genes at each count.
Use ``direction=True`` or ``False`` to evaluate one pole. The existing CV folds,
seed and component count are retained; this method does not automatically
change the gene count used for cell scoring.

The curve is descriptive because gene selection uses the full dataset before
CV. It is not an unbiased nested evaluation of selection. The first tutorial's
historical Q2 table has not been exactly reproduced by this entry point, so it
is not presented as expected output here. The diagnostic and validated core
FG2 results are recorded separately in :doc:`../compatibility`.

This stage is optional and can be costly across many counts and prediction
repeats. It is unnecessary when repeating the established FG2 tutorial.

.. _usage_gsea:

Spatial permutation-based GSEA
------------------------------

If you wish to further test which biological pathways are more associated with a given SBP, ``zoom`` also
provides a spatial permutation–based GSEA. Conventional GSEA permutes the gene ranking to generate a
null distribution, whereas the spatial permutation–based GSEA derives control gene rankings from permuted
SBPs. Here we use the ``GO: Biological Process(2025)`` downloaded from `enrichR <https://maayanlab.cloud/
Enrichr/#libraries>`_ as an example:

Choose a contribution metric according to the biological contrast of interest.
PLS1 summarizes the first component, whereas RC and VIP summarize contributions
across the fitted model. There is no requirement that all three rankings produce
the same pathways.

The example below uses a separate PLS1 model so that the VIP contributions in
``zoom_obj`` remain available for the subsequent single-cell tutorial:

.. code-block:: python

    from zoom import ZOOM
    from zoom.nulls import available_cpus
    from gseapy import read_gmt

    BP = read_gmt("/path/to/GO_Biological_Process_2025.gmt")
    pathway_model = ZOOM(
        expression=zoom_obj.expression, SBP=zoom_obj.SBP,
        SBP_perm=zoom_obj.SBP_perm, best_comp=14, cv=10,
        seed=123, n_jobs=available_cpus(-1),
    )
    pathway_model.get_gene_contrib(metric="PLS1", n_boot=1000)
    gsea_res = pathway_model.GSEA(gene_sets=BP, min_size=50, max_size=500)

Retain the exact gene-set library and its version. Spatial GSEA uses gene
rankings from null phenotypes and is distinct from the conventional preranked
GSEA used for a downstream within-cell-class contrast.

Arguments to class method :func:`ZOOM_SC.GSEA`
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

.. class:: gene_sets dict

  Gene sets for enrichment analysis, must be organized as {'Term1': [Gene1, Gene2,...],...}, or a dict of
  the above gene sets, with keys indicating the name of dataset.

.. class:: min_size int, default 30

  Minimum size of target gene set to be included in GSEA analysis

.. class:: max_size int, default 500

  Maximum size of target gene set to be included in GSEA analysis

``GSEA`` returns its result and also saves it in ``pathway_model.gsea_res``
for the object used above.
``p_perm_fdr`` is Benjamini-Hochberg adjustment across the terms in each supplied
library. If multiple libraries are passed as a dictionary, each is a separate
correction family; raw permutation statistics are unchanged.
