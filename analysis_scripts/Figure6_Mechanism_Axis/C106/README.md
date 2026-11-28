# C106 — script instructions

Version 1.1.0. Workspace root: `BIBA_PROJECT_ROOT` (defaults to the working directory). Use the [execution guide](../../../docs/RUNNING.md) before running an entry.

## C106 — Single-nucleus matched backgrounds

Script: [03b_refine_scRNA_matched_sets.R](03b_refine_scRNA_matched_sets.R) · Manuscript context: Figure 6.

Expression/detection matching for the 336 detected target genes against the 29,781-gene background, with 5,000 refined sets.

### Inputs

- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/01_SC_NULL/scRNA_real_gene_metrics.csv`
- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/01_SC_NULL/scRNA_background_gene_metrics.csv`
- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/01_SC_NULL/random_matching_QC_refined.csv`
- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/01_SC_NULL/random_gene_sets_long_refined.csv`

### Outputs and checkpoint locations

- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/01_SC_NULL/random_gene_sets_long_refined.csv`
- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/01_SC_NULL/random_matching_QC_refined.csv`
- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/01_SC_NULL/random_matching_summary_refined.md`

### Software and execution conditions

External dependencies: `data.table`.

Requires prepared real/background gene-metric tables. Existing refined set/QC files can be reused. The 336-gene single-nucleus set is distinct from the 59-gene spatial set and the curated 71-gene mechanism axis.

Execution can write or replace files at the listed output paths and may reuse existing checkpoints. Supply the documented prepared objects and matching identifiers; do not substitute the aggregate result tables for count matrices. Dependency versions and resource terms are described in the repository environment and software guides.

License: MIT for this listed original code file. Copyright (c) 2026 Shichao Wan. External packages and data retain their own terms.
