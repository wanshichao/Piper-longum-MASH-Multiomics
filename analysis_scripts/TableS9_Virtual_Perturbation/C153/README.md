# C153 — script instructions

Version 1.1.0. Workspace root: `BIBA_PROJECT_ROOT` (defaults to the working directory). Use the [execution guide](../../../docs/RUNNING.md) before running an entry.

## C153 — ALDH1A1 virtual perturbation

Script: [RUN_ALDH1A1_FORMAL_CHILD.R](RUN_ALDH1A1_FORMAL_CHILD.R) · Manuscript context: Table S9.

scTenifoldKnk target-specific computation using the prepared fixed 2,500-gene GRN count matrix.

### Inputs

- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/02_Fixed_GRN_Input/FORMAL_FIXED_GRN_RAW_COUNTS_2500genes.rds`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/ALDH1A1/ALDH1A1_FORMAL_KNK_OUTPUT.rds`

### Outputs and checkpoint locations

- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/ALDH1A1/ALDH1A1_FORMAL_KNK_OUTPUT.rds`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/ALDH1A1/ALDH1A1_FORMAL_diffRegulation.csv`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/ALDH1A1/ALDH1A1_FORMAL_FDR05_genes.csv`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/ALDH1A1/ALDH1A1_FORMAL_TOP50.csv`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/ALDH1A1/ALDH1A1_FORMAL_STATUS.txt`

### Software and execution conditions

External dependencies: `Matrix`, `scTenifoldKnk`, `scTenifoldNet`.

Requires the parent-prepared FORMAL_FIXED_GRN_RAW_COUNTS_2500genes.rds: a nonnegative integer sparse count matrix (dgCMatrix), with the target row and fixed 2,500-gene selection. Parent matrix preparation, patient balancing and gene selection are prerequisites outside this entry. Supply scTenifoldKnk/scTenifoldNet and the required R library. Existing formal output RDS files may be reused. Keep formal and smoke outputs distinct; these are inferred computational perturbations.

Execution can write or replace files at the listed output paths and may reuse existing checkpoints. Supply the documented prepared objects and matching identifiers; do not substitute the aggregate result tables for count matrices. Dependency versions and resource terms are described in the repository environment and software guides.

License: MIT for this listed original code file. Copyright (c) 2026 Shichao Wan. External packages and data retain their own terms.
