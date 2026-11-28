# Piper longum–MASH: human liver multi-omics analysis

**Code release v1.1.0** · Code author: **Shichao Wan**

This repository accompanies *Integrating Serum Pharmacochemistry and Human Liver Multi-Omics to Investigate the Potential Hepatoprotective Activity of Piper longum, a Food–Medicine Dual-Use Plant, in Metabolic Dysfunction-Associated Steatohepatitis*.

The code explores human liver cell states, spatial context and candidate mechanisms relevant to *Piper longum* (long pepper) and metabolic dysfunction-associated steatohepatitis (MASH). It brings together single-nucleus, CosMx spatial and bulk transcriptomic evidence for computational candidate prioritization.

## Included analysis modules

| Module | Code provided |
| --- | --- |
| Single-nucleus RNA-seq | Prepared-input pseudobulk edgeR comparisons, sensitivity analyses and Hallmark GSEA |
| Hepatocyte trajectories | Monocle3 trajectory construction and dynamic modules; DoRothEA/decoupleR ULM transcription-factor activity along pseudotime |
| CosMx spatial transcriptomics | Signature mapping, coordinate matching, hotspots, co-localization and cell-type/niche context from processed objects |
| Mechanism-axis analysis | Expression/detection-matched backgrounds and a curated-seed-informed 71-gene mechanism axis |
| Bulk transcriptomics | GSEA, GSVA, full-transcriptome WGCNA and independent-cohort comparisons |
| Candidate-target prioritization | Random forest, LASSO, SVM-RFE and STRING evidence within a specified 16-gene candidate set |
| Virtual perturbation | Target-specific scTenifoldKnk analyses from a prepared fixed 2,500-gene GRN count matrix |
| Figure generation | Trajectory figure layout and composition of supplied target-prioritization and molecular-docking pose panels |

See the [script catalog](docs/SCRIPT_CATALOG.md) for the 25 entries, their manuscript associations and per-script instructions. Docking-related composition uses existing pose panels. The mechanism-axis and target-selection entries retain their explicit curated seeds and candidate lists.

## Data and software

Public study records are available through GEO: [GSE202379](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE202379), [GSE292268](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE292268), [GSE135251](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE135251), [GSE130970](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE130970) and [GSE126848](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE126848). The [data guide](docs/DATA_AVAILABILITY.md) describes access and the prepared objects required by individual entries.

Nine aggregate GSEA/GSVA/WGCNA tables are included under [data/derived_data](data/derived_data/README.md), with a [data dictionary](data/data_dictionary/README.md). Study-level data and prepared Seurat/CDS/GRN objects are obtained separately under their source terms.

Analyses use R and Python. The [software guide](docs/SOFTWARE_DEPENDENCIES.md) and [environment records](environment/README.md) distinguish recorded historical versions from observed preparation environments.

## Running the code

1. Select an entry in the [script catalog](docs/SCRIPT_CATALOG.md) and read its README.
2. Prepare the specified inputs and matching software in a separate analysis workspace.
3. Set `BIBA_PROJECT_ROOT` to that workspace and follow the [execution guide](docs/RUNNING.md).

[Input and output documentation](docs/INPUT_OUTPUT_MAP.md) records object dependencies, filenames, checkpoint behavior and additional environment variables. Individual entries require their documented prepared inputs and compatible software environments.

## Citation and licensing

[CITATION.cff](CITATION.cff) records release v1.1.0, Shichao Wan as code author, and the associated manuscript's full author list and title.

Copyright © 2026 Shichao Wan. The [MIT License](LICENSE) applies to the **24 original code files** in the [authorization list](docs/MIT_LICENSED_FILES.csv). **P02 is excluded from MIT and has no reuse permission granted at present**; see [P02_LICENSE_NOTICE.md](P02_LICENSE_NOTICE.md). Third-party software, databases and data retain their own terms, as described in the [license scope](docs/LICENSE_SCOPE.md) and [third-party notices](docs/THIRD_PARTY_LICENSES.md).
