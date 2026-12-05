Troubleshooting
===============

Use ``import zoom; print(zoom.__file__)`` to verify the imported package before
investigating an apparent interface mismatch. Install the analysis package from
``SpaTrek/ZOOM`` and restart an existing Jupyter kernel after upgrading it.

.. list-table:: Common input and execution issues
   :header-rows: 1
   :widths: 35 65

   * - Symptom
     - Check
   * - ``zoom`` is not found or launches another application.
     - Activate the installed environment and use ``python -m zoom run --help``.
   * - Unexpected keyword or missing attribute.
     - Check the import path and repository commit. See :doc:`compatibility`
       for the repaired tutorial interfaces.
   * - Missing or nonfinite expression regions.
     - Check region identifiers and types, spatial registration and CSV
       orientation. Every retained region needs an observed value and nulls.
   * - DS is missing.
     - Supply the gene-indexed ``DS`` table from the matching AHBA preparation,
       or the corresponding ``GENE_STATS`` metadata in h5ad.
   * - No common genes.
     - Match gene identifiers across expression and ``adata.var_names``.
       Duplicate identifiers and unconverted aliases require input preparation.
   * - GSS is calculated again.
     - Confirm that the loaded h5ad contains ``layers['gss']``. Save the
       constructed object's AnnData, not an earlier RNA-only object.
   * - ``processed=True`` still starts GSS computation.
     - This flag skips raw QC. Only the named GSS layer marks cached GSS.
   * - Changing ``d`` has no effect.
     - Cached GSS and existing neighbor graphs are reused. Return to the
       intended RNA reference to change the preprocessing; see :ref:`gss_cache`.
   * - Invalid correction group.
     - ``group`` must name an annotation column with no missing labels.
       It is not a single cell-type label to select.
   * - Too many PLS components for an input or CV fold.
     - Check retained gene and training-sample counts. Fourteen is the FG2
       setting, not a universal component count for every dataset.
   * - Too few genes have the requested sign.
     - Inspect ``PLS_report.Sign`` and choose a feasible gene count. Do not
       silently substitute genes from the opposite pole.
   * - No cells appear in a significance plot.
     - Inspect ``p_adj`` and ``norm_score`` separately. No discoveries is a
       valid result; unselected ``sig_score`` entries are NaN.
   * - CLI output directory is rejected.
     - Use a new or empty directory. Existing results are deliberately preserved.

Spatial resources and performance
---------------------------------

``fetch_atlas('HCP-MMP')`` does not automatically download matched donor-specific
images. Supply ``image=`` and ``info=`` as shown in :ref:`usage_ahba`.
Use ``data_dir`` for the neuromaps cache and explicit medial-wall indices when
reusing an established mask. Do not replace unavailable geometry with an
unrelated atlas merely to make a command run.

For BrainSMASH, Eigenstrapping or MSR import errors, install the corresponding
extra in the active environment. Distance matrices, spatial weights and
eigenmodes have different meanings and are not interchangeable. Check their
spatial dimensions and ordering against :ref:`modular_inputs`.

If memory or runtime is limiting, first check that cached GSS is actually being
reused. Limit nested BLAS threads and reduce ``n_jobs`` if worker copies exceed
available memory. A small cell/null subset can diagnose execution, but its
scores and p-values are not interchangeable with a full-reference analysis.
Component selection, repeated CV and large spatial eigendecompositions are
separate costs; request only the stages needed for the current analysis.

R workflows
-----------

The generic hdWGCNA launcher and the paper's R scripts are separate interfaces.
An Rscript path does not supply the three external launcher scripts. Follow
the selected workflow's entry point and package requirements, and inspect a
failed stage before treating subsequent outputs as complete.
