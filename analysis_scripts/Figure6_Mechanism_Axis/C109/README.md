# C109 — script instructions

Version 1.1.0. Workspace root: `BIBA_PROJECT_ROOT` (defaults to the working directory). Use the [execution guide](../../../docs/RUNNING.md) before running an entry.

## C109 — Spatial matched backgrounds

Script: [05b_refine_spatial_matched_sets.R](05b_refine_spatial_matched_sets.R) · Manuscript context: Figure 6.

Expression/detection matching for the 59 spatially detected genes against the 941-gene background, with 5,000 refined sets.

### Inputs

- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/02_SPATIAL_NULL/spatial_real_gene_metrics.csv`
- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/02_SPATIAL_NULL/spatial_background_gene_metrics.csv`
- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/02_SPATIAL_NULL/spatial_matching_QC_refined.csv`
- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/02_SPATIAL_NULL/spatial_random_gene_sets_long_refined.csv`

### Outputs and checkpoint locations

- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/02_SPATIAL_NULL/spatial_random_gene_sets_long_refined.csv`
- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/02_SPATIAL_NULL/spatial_matching_QC_refined.csv`
- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/02_SPATIAL_NULL/spatial_matching_summary_refined.md`

### Software and execution conditions

External dependencies: `data.table`.

Requires the prepared spatial real/background metrics. Existing refined set/QC files can be reused. The spatial signature contains 59 detected genes; it is separate from the single-nucleus 336-gene and mechanism-axis 71-gene sets.

Execution can write or replace files at the listed output paths and may reuse existing checkpoints. Supply the documented prepared objects and matching identifiers; do not substitute the aggregate result tables for count matrices. Dependency versions and resource terms are described in the repository environment and software guides.

License: MIT for this listed original code file. Copyright (c) 2026 Shichao Wan. External packages and data retain their own terms.
