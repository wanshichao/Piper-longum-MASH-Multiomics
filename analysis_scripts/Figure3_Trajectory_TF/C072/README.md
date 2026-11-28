# C072 — script instructions

Version 1.1.0. Workspace root: `BIBA_PROJECT_ROOT` (defaults to the working directory). Use the [execution guide](../../../docs/RUNNING.md) before running an entry.

## C072 — TF activity along pseudotime

Script: [18I_TF_regulon_activity_along_Monocle3_pseudotime.R](18I_TF_regulon_activity_along_Monocle3_pseudotime.R) · Manuscript context: Figure 3; Table S3.

DoRothEA confidence A-C and decoupleR ULM TF activity on pseudotime-decile pseudobulk expression.

### Inputs

- `${BIBA_PROJECT_ROOT}/results/scRNA/result18D_formal_Monocle3_hepatocyte_pseudotime/tables/Step18D_Monocle3_cell_level_pseudotime_scores.csv`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result18H_formal_pseudotime_result_lock/tables/Step18H_TF_regulon_input_plan.csv`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result10A_clean_state_annotation/GSE202379_AllCells_with_clean_state.rds`

### Outputs and checkpoint locations

- `${BIBA_PROJECT_ROOT}/results/scRNA/result18I_TF_regulon_activity_along_Monocle3_pseudotime/tables/Step18I_TF_regulon_activity_by_pseudotime_decile.csv`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result18I_TF_regulon_activity_along_Monocle3_pseudotime/tables/Step18I_cell_table_used_for_TF_activity.csv`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result18I_TF_regulon_activity_along_Monocle3_pseudotime/tables/Step18I_dorothea_TF_target_coverage.csv`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result18I_TF_regulon_activity_along_Monocle3_pseudotime/tables/Step18I_pseudotime_decile_average_expression_for_regulon.csv`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result18I_TF_regulon_activity_along_Monocle3_pseudotime/tables/Step18I_TF_regulon_pseudotime_trend_audit.csv`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result18I_TF_regulon_activity_along_Monocle3_pseudotime/tables/Step18I_selected_TFs_for_manuscript_interpretation.csv`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result18I_TF_regulon_activity_along_Monocle3_pseudotime/figures/Fig18I_A_TF_regulon_activity_dot_heatmap.png`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result18I_TF_regulon_activity_along_Monocle3_pseudotime/figures/Fig18I_A_TF_regulon_activity_dot_heatmap.pdf`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result18I_TF_regulon_activity_along_Monocle3_pseudotime/figures/Fig18I_B_priority_TF_regulon_trajectories.png`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result18I_TF_regulon_activity_along_Monocle3_pseudotime/figures/Fig18I_B_priority_TF_regulon_trajectories.pdf`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result18I_TF_regulon_activity_along_Monocle3_pseudotime/figures/Fig18I_C_TF_regulon_pseudotime_association_audit.png`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result18I_TF_regulon_activity_along_Monocle3_pseudotime/figures/Fig18I_C_TF_regulon_pseudotime_association_audit.pdf`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result18I_TF_regulon_activity_along_Monocle3_pseudotime/text/Step18I_TF_regulon_pseudotime_interpretation.txt`

### Software and execution conditions

External dependencies: `Matrix`, `Seurat`, `SeuratObject`, `decoupleR`, `dorothea`, `dplyr`, `ggplot2`, `readr`, `scales`, `stringr`, `tibble`, `tidyr`.

Requires C035 cell-level pseudotime, the Step18H TF input plan and the clean-state Seurat object. Uses DoRothEA/decoupleR ULM, rather than pySCENIC.

Execution can write or replace files at the listed output paths and may reuse existing checkpoints. Supply the documented prepared objects and matching identifiers; do not substitute the aggregate result tables for count matrices. Dependency versions and resource terms are described in the repository environment and software guides.

License: MIT for this listed original code file. Copyright (c) 2026 Shichao Wan. External packages and data retain their own terms.
