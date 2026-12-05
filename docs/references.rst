References
==========

If you use ZOOM in your research, cite the published article:

Nie, S., An, D., Zhao, Q. et al. Decoding molecular and cellular underpinnings of
macroscopic spatial brain phenotypes with ZOOM. *Nature Methods* (2026).
`doi:10.1038/s41592-026-03348-8 <https://doi.org/10.1038/s41592-026-03348-8>`_.
Published online 4 December 2026.

.. code-block:: bibtex

   @article{Nie2026ZOOM,
     author  = {Nie, Shuyang and An, Dadao and Zhao, Qikun and Zhou, Zhuchen
                and Zhang, Ziyi and Zhu, Jinjin and Liu, Mengting and Zhang, Shuo
                and Wang, Yifei and Chen, Zhong and Liao, Jie and Zheng, Yanrong},
     title   = {Decoding molecular and cellular underpinnings of macroscopic spatial brain phenotypes with {ZOOM}},
     journal = {Nature Methods},
     year    = {2026},
     month   = dec,
     doi     = {10.1038/s41592-026-03348-8},
     url     = {https://doi.org/10.1038/s41592-026-03348-8}
   }

Cite the relevant methods and data resources below according to the workflow
actually used.

If you use ``zoom.prepare.abagen_ctx`` for the processing of AHBA dataset, please also cite:

`[1] Markello, R. D., Arnatkeviciute, A., Poline, J. B., Fulcher, B. D., Fornito, A. & Misic, B. Standardizing workflows in imaging transcriptomics with the abagen toolbox. Elife 10, e72129 (2021). <https://elifesciences.org/articles/72129>`_

`[2] Dear, R. et al. Cortical gene expression architecture links healthy neurodevelopment to the imaging, transcriptomics and genetics of autism and schizophrenia. Nat. Neurosci. 27, 1075-1086 (2024). <https://www.nature.com/articles/s41593-024-01624-4>`_

If you used ``zoom.prepare.process_SBP`` to perform Alexander-Bloch's spatial permutation model,
please also cite:

`[1] Markello, R. D. et al. Neuromaps: structural and functional interpretation of brain maps. Nat. Methods 19, 1472-1479 (2022). <https://www.nature.com/articles/s41592-022-01625-w>`_

`[2] Alexander-Bloch, A. F. et al. On testing for spatial correspondence between maps of human brain structure and function. Neuroimage 178, 540-551 (2018). <https://www.sciencedirect.com/science/article/pii/S1053811918304968>`_

If you used ``zoom.sc_tool.compute_gss`` to get gene specificity scores, please also cite:

`Song, L., Chen, W., Hou, J., Guo, M. & Yang, J. Spatially resolved mapping of cells associated with human complex traits. Nature 641 932-941 (2025). <https://www.nature.com/articles/s41586-025-08757-x>`_

If you use a ``ZOOM`` or ``ZOOM_SC`` object to perform imaging-transcriptomics analysis, please also cite:

`Wang, Y. et al. Spatio-molecular profiles shape the human cerebellar hierarchy along the sensorimotor-association axis. Cell Rep. 43, 113770 (2024). <https://doi.org/10.1016/j.celrep.2024.113770>`_

And the idea and methodology used for single-cell scoring were adopted from:

`[1] Zhang, M. J. et al. Polygenic enrichment distinguishes disease associations of individual cells in single-cell RNA-seq data. Nat. Genet. 54, 1572-1580 (2022). <https://www.nature.com/articles/s41588-022-01167-z>`_

`[2] Fulcher, B. D., Arnatkeviciute, A. & Fornito, A. Overcoming false-positive gene-category enrichment in the analysis of spatially resolved transcriptomic brain atlas data. Nat. Commun. 12, 2669 (2021). <https://www.nature.com/articles/s41467-021-22862-1>`_

For alternative spatial-null models, also follow the citation guidance of the
backend used in the analysis:

* `BrainSMASH <https://brainsmash.readthedocs.io/en/latest/>`_
* `BrainSpace Moran spectral randomization <https://brainspace.readthedocs.io/en/latest/>`_
* `Eigenstrapping <https://eigenstrapping.readthedocs.io/en/latest/>`_

Document the selected backend and software version rather than citing every
available method as if it had been used.
