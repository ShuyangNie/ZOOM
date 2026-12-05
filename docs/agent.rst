.. _agent_guide:

Run ZOOM with an AI agent
=========================

The `ZOOM Agent Skill
<https://github.com/SpaTrek/ZOOM/tree/main/skills/zoom-analysis>`_ guides an agent
through input inspection, public reference-data acquisition, spatial preparation,
ZOOM analysis and result reporting. It uses the existing Python API and CLI;
the statistical implementation is unchanged.

The skill follows the open `Agent Skills format
<https://agentskills.io/specification>`_. Its instructions and supporting files
are maintained in ``SpaTrek/ZOOM``. This tutorial provides the user-facing entry
point. The two repositories' ``AGENTS.md`` files direct agents to the appropriate
analysis or documentation workflow.

What to provide
---------------

Provide a spatial measurement or statistic map, or a labeled regional table,
with its path, space/parcellation, resolution or density, hemisphere, and the
meaning of positive values. State the output directory and any CPU, memory,
download or runtime limits. The agent can obtain additional public references
when they are available and appropriate for the requested analysis.

.. list-table:: Input routes
   :header-rows: 1
   :widths: 30 70

   * - Input
     - Preparation
   * - Labeled regional CSV
     - Match expression-region identifiers and provide or generate spatial nulls
       with appropriate geometry.
   * - Registered surface GIFTI
     - Use the matching parcellation, atlas, density, hemisphere and medial-wall
       mask with ``process_SBP``. Current routes cover left or bilateral inputs.
   * - NIfTI or CIFTI
     - Establish spatial metadata and explicitly prepare a registered regional
       phenotype. These formats are not direct ``zoom run`` inputs.

The agent should obtain missing essential metadata from you instead of inferring
anatomical correspondence from filenames or matrix dimensions. Adult cortical
references must be replaced with suitable references for other tissues, species
or developmental periods. Subject-level MRI preprocessing is a separate workflow.

Use the skill
-------------

Download or clone the current analysis repository and retain the complete
``skills/zoom-analysis/`` directory, including ``references/``, ``scripts/`` and
``agents/``. Install that directory according to your agent client's skill
installation mechanism. The skill name is ``zoom-analysis``; its display name
is **ZOOM Agent Skill**. Client support and installation locations vary.

An agent that can read files and run commands can also follow the instructions
directly without a client-specific installation:

.. code-block:: text

   Read skills/zoom-analysis/SKILL.md in the SpaTrek/ZOOM checkout and use it
   to analyze /data/my_phenotype.csv. The first column contains left-cortical
   HCP-MMP parcel IDs; the data column contains unthresholded group t statistics.
   Positive values indicate patients > controls. Obtain matching public
   references, generate spatial nulls appropriate to this map, and run the
   core ZOOM workflow and applicable downstream analyses. Save results under
   /results/my_phenotype. Use the allocated CPUs. Record your selected analysis
   settings, ask for missing essential information, and report incomplete stages.

Replace these example details with the actual input. For clients that support
named skill invocation, begin with ``Use $zoom-analysis`` and provide the same
information. A client needs Python execution and filesystem access, plus network
access for references that are not already cached. A chat-only client cannot
execute the analysis simply by reading the page.

For the established tutorial:

.. code-block:: text

   Use the ZOOM Agent Skill to reproduce the FG2 tutorial from my prepared
   inputs. Keep 14 fixed PLS components, VIP, the negative pole, 35 genes,
   group_bh with Subcluster, alpha 0.1 and min_score 3. Reuse cached GSS.
   Do not reselect components. Use a separate output directory and state
   whether each check used the full reference or a bounded subset.

The FG2 settings are specific to this example. A new phenotype needs a recorded
parameter-selection plan and its own surrogate values. Reusing geometry or spin
indices does not mean reusing another phenotype's null maps.

Reference downloads
-------------------

The skill links the paper's `Data Availability
<https://www.nature.com/articles/s41592-026-03348-8#data-availability>`_, including
the processed Figshare archive, AHBA, donor-specific atlas images, the public
adult cortical atlas and neuromaps resources. It first checks local references
and the actual remote files, versions and resource requirements.

A bundled ``scripts/figshare_data.py`` helper lists public article metadata and
downloads selected files under an explicit byte budget. It verifies advertised
sizes/MD5 checksums, records local SHA-256 hashes and provenance, reuses valid
cached files, and preserves mismatched existing files. It does not extract
archives or assume that every required input is present. Exact commands are in
the skill's `data guide
<https://github.com/SpaTrek/ZOOM/blob/main/skills/zoom-analysis/references/data.md>`_.

An access error from one network does not establish that the dataset is private.
The agent can use another documented public source or a local copy. Rebuilding
from raw public data requires recording preprocessing and annotation differences;
it does not establish exact identity with a prepared study reference. Large GSS
calculations remain subject to the user's resource limits.

Expected results and scope
--------------------------

The agent should deliver gene and cell tables, applicable downstream results and
figures, executed commands/scripts, resolved parameters, input/version records,
and a methods/citations draft. A stage report distinguishes completed, failed
and omitted work. GSEA needs a defined gene-set library; donor/region analyses
need suitable annotations. Missing prerequisites for these stages are reported.

The skill contains a Python recipe for component selection and core analysis,
a fixed-component CLI example, and guidance for optional downstream stages.
It is an agent-guided workflow, not a new universal one-command image converter.
Full reconstruction from only a public download and an arbitrary image is not
certified across all spaces and references. See :ref:`input_contract`,
:ref:`gss_cache`, :ref:`modular_inputs` and :ref:`result_interpretation` for the
underlying requirements. Paper figure reproduction has its own
:ref:`validation and provenance scope <paper_reproduction>`.

A small execution check establishes that the selected route runs. It does not
replace the planned reference size, null count or CV repeats for inference.
