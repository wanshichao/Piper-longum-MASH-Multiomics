# C107 — script instructions

Version 1.1.0. Workspace root: `BIBA_PROJECT_ROOT` (defaults to the working directory). Use the [execution guide](../../../docs/RUNNING.md) before running an entry.

## C107 — Single-nucleus matched-null endpoints

Script: [04_scRNA_matched_null_endpoints.R](04_scRNA_matched_null_endpoints.R) · Manuscript context: Figure 6.

Endpoint comparisons for the 336-gene signature using the refined random sets, Seurat object and clean-state metadata.

### Inputs

- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/01_SC_NULL/random_gene_sets_long_refined.csv`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result10A_clean_state_annotation/tables/Step10A_allcell_metadata_with_clean_state.csv`
- `${BIBA_PROJECT_ROOT}/results/scRNA/GSE202379_BibaScore_Seurat.rds`

### Outputs and checkpoint locations

- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/01_SC_NULL/scRNA_real_endpoint_statistics.csv`
- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/01_SC_NULL/scRNA_null_endpoint_summary.csv`

### Software and execution conditions

External dependencies: `Matrix`, `Seurat`, `SeuratObject`, `data.table`, `ggplot2`.

Requires C106 refined sets, the prepared Seurat object and Step10A metadata. Preserve the cohort and score settings encoded in this entry. Its smoke/full branches are distinct; a smoke run does not represent the 5,000-set analysis.

Execution can write or replace files at the listed output paths and may reuse existing checkpoints. Supply the documented prepared objects and matching identifiers; do not substitute the aggregate result tables for count matrices. Dependency versions and resource terms are described in the repository environment and software guides.

License: MIT for this listed original code file. Copyright (c) 2026 Shichao Wan. External packages and data retain their own terms.
