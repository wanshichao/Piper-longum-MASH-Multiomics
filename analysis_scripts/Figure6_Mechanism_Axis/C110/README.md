# C110 — script instructions

Version 1.1.0. Workspace root: `BIBA_PROJECT_ROOT` (defaults to the working directory). Use the [execution guide](../../../docs/RUNNING.md) before running an entry.

## C110 — Spatial matched-null endpoints

Script: [06_spatial_matched_null_endpoints.R](06_spatial_matched_null_endpoints.R) · Manuscript context: Figure 6.

Spatial matched-null and co-localization endpoints for the 59-gene signature, with slide-level and pooled summaries.

### Inputs

- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/02_SPATIAL_NULL/spatial_random_gene_sets_long_refined.csv`
- `${BIBA_PROJECT_ROOT}/results/spatial/result12C_Biba_hotspot_colocalization/tables/Step12C_matched_genes_for_Biba_and_mechanism_modules.csv`
- `${BIBA_PROJECT_ROOT}/results/spatial/result12C_Biba_hotspot_colocalization/tables/Step12C_cell_level_Biba_hotspot_scores.csv`
- `${BIBA_PROJECT_ROOT}/results/spatial/result12H_spatial_clean_state_signature_mapping/tables/Step12H_cell_level_clean_state_scores_with_spatial_niche_FIXED_v2.csv`
- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/02_SPATIAL_NULL/spatial_null_5000_statistics.csv`

### Outputs and checkpoint locations

- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/02_SPATIAL_NULL/spatial_real_endpoint_statistics.csv`
- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/02_SPATIAL_NULL/spatial_null_5000_statistics.csv`
- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/02_SPATIAL_NULL/spatial_null_endpoint_summary.csv`

### Software and execution conditions

External dependencies: `Matrix`, `Seurat`, `data.table`.

Requires C109 refined sets, C091 scores/matched genes, the Step12H clean-state score table and processed spatial objects. Preserve slide-level/pooled endpoints and the encoded overlap handling.

Execution can write or replace files at the listed output paths and may reuse existing checkpoints. Supply the documented prepared objects and matching identifiers; do not substitute the aggregate result tables for count matrices. Dependency versions and resource terms are described in the repository environment and software guides.

License: MIT for this listed original code file. Copyright (c) 2026 Shichao Wan. External packages and data retain their own terms.
