.. _result_interpretation:

Interpreting results
====================

ZOOM reports model-, gene- and cell-level statistics. Columns with similar
names can refer to different null comparisons; retain their level of analysis
when reporting results.

Model and gene statistics
-------------------------

``cv_PLSR`` stores the median prediction correlation in ``PLS_r`` and predictive
accuracy in ``PLS_Q2``. The existing ``PLS_p_perm`` statistic compares the observed
median CV correlation with null correlations obtained by fitting surrogate
targets and scoring their predictions against the **original observed SBP**.
The null fits use the specified CV seed. Changing the spatial-null generator
changes the surrogate maps; it does not change this scoring definition.

``PLS_report`` contains:

* ``Weight``: the magnitude of the selected gene-contribution metric.
* ``Sign``: its association direction. VIP is unsigned, so its sign comes from
  the regression coefficient.
* ``p_perm``: the gene-level spatial permutation statistic for that metric.

PLS1, RC and VIP summarize different aspects of the fitted model and can yield
different rankings. The current default one-sided RC/VIP comparison includes
the observed sign when counting null exceedances and divides by the total
number of null maps. Model and gene permutation estimates can be zero; this
means no counted exceedance in the finite null set, not proof of a zero
population probability.

Cell-score columns
------------------

.. list-table:: ``ZOOM_SC.SBP_scores``
   :header-rows: 1
   :widths: 25 75

   * - Column
     - Interpretation
   * - ``raw_score``
     - Weighted score before control-background correction.
   * - ``norm_score``
     - Score after background correction using matched control gene sets.
   * - ``p_perm``
     - Within-cell control comparison, with the finite-sample ``+1`` correction.
   * - ``pval``
     - Comparison with the pooled normalized control scores; this is the
       default input to multiple-testing correction.
   * - ``p_adj``
     - Adjusted value from the requested correction procedure.
   * - ``p_fdr0.1``
     - String flags ``'True'``/``'False'`` at alpha 0.1; the name follows alpha.
   * - ``sig_score``
     - ``norm_score`` for cells meeting both the adjusted-p and display-score
       thresholds; NaN otherwise.

Use numeric comparisons to select cells:

.. code-block:: python

   scores = zoom_obj.SBP_scores
   selected = (scores["p_adj"] < 0.1) & (scores["norm_score"] > 3)
   selected_cells = scores.index[selected]

Do not use ``astype(bool)`` on the string flags: both nonempty strings evaluate
to true in Python. ``min_score`` changes ``sig_score`` and downstream selection;
it does not change normalized scores or p-values. A NaN display score denotes
an unselected cell, not necessarily a failed calculation.

Group BH and annotation choices
-------------------------------

``fdr_bh`` applies ordinary BH correction across the supplied cells.
``group_bh`` uses the nominated cell groups in its weighting procedure; it is
not simply independent BH correction within each group. When no raw p-value
is below alpha, the repaired implementation returns adjusted values of one.
String group labels are supported, and missing labels are rejected.

For ``group_bh``, alpha contributes to the weights. Rerun the scoring/correction
call when changing alpha rather than only thresholding adjusted values from a
different alpha. Choose and report the grouping before inspecting the result.
The tutorial uses ``Subcluster`` for correction and ``Cluster`` for downstream
within-class comparisons; these arguments have different roles.

Gene-count curves and downstream interpretation
-----------------------------------------------

``test_gene_size`` evaluates a fixed-component model after selecting genes on
the full dataset. Its Q2 curve is descriptive; it is not nested validation of
gene selection and does not automatically choose the scoring gene count.
The historical tutorial curve has not been exactly recovered. The worked
example therefore retains its stated 35-gene setting; see :doc:`../compatibility`.

The built-in downstream gene contrast delegates to Scanpy. With the validated
Scanpy 1.11 API, ``rank_genes_groups`` uses ``adata.raw`` if present, otherwise
``adata.X``. In a constructed ``ZOOM_SC``, X contains GSS. Check which matrix is
available before interpreting ``Deviation``; for logistic regression this is
a ranking coefficient, not an RNA log fold change. See `Scanpy's API reference
<https://scanpy.readthedocs.io/en/1.11.x/generated/scanpy.tl.rank_genes_groups.html>`_.

Enrichment identifies associations with the supplied phenotype and reference.
It does not itself establish causal cell functions. Preserve donor and dataset
identifiers for analyses whose replication unit is the individual rather than
the cell.
