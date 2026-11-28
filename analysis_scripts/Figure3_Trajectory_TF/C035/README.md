# C035 — script instructions

Version 1.1.0. Workspace root: `BIBA_PROJECT_ROOT` (defaults to the working directory). Use the [execution guide](../../../docs/RUNNING.md) before running an entry.

## C035 — Monocle3 hepatocyte trajectory

Script: [18D_formal_Monocle3_hepatocyte_pseudotime.R](18D_formal_Monocle3_hepatocyte_pseudotime.R) · Manuscript context: Figure 3.

Monocle3 learn_graph/order_cells trajectory and pseudotime on a prepared clean-state Seurat object.

### Inputs

- `${BIBA_PROJECT_ROOT}/results/scRNA/result10A_clean_state_annotation/GSE202379_AllCells_with_clean_state.rds`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result8_step8_Biba_leading_edge_mechanism/tables/Step8_prioritized_Biba_targets_clean.csv`

### Outputs and checkpoint locations

- `${BIBA_PROJECT_ROOT}/results/scRNA/result18D_formal_Monocle3_hepatocyte_pseudotime/rds/Step18D_Monocle3_hepatocyte_cds.rds`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result18D_formal_Monocle3_hepatocyte_pseudotime/tables/Step18D_clean_state_distribution_before_filtering.csv`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result18D_formal_Monocle3_hepatocyte_pseudotime/tables/Step18D_selected_hepatocyte_clean_state_distribution.csv`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result18D_formal_Monocle3_hepatocyte_pseudotime/tables/Step18D_Monocle3_cell_level_pseudotime_scores.csv`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result18D_formal_Monocle3_hepatocyte_pseudotime/tables/Step18D_Monocle3_clean_state_pseudotime_summary.csv`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result18D_formal_Monocle3_hepatocyte_pseudotime/tables/Step18D_Monocle3_pseudotime_decile_Biba_summary.csv`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result18D_formal_Monocle3_hepatocyte_pseudotime/tables/Step18D_Monocle3_core_target_decile_trends.csv`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result18D_formal_Monocle3_hepatocyte_pseudotime/tables/Step18D_Monocle3_core_target_pseudotime_correlation.csv`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result18D_formal_Monocle3_hepatocyte_pseudotime/figures/Fig18D_A_Monocle3_trajectory_by_clean_state.png`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result18D_formal_Monocle3_hepatocyte_pseudotime/figures/Fig18D_A_Monocle3_trajectory_by_clean_state.pdf`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result18D_formal_Monocle3_hepatocyte_pseudotime/figures/Fig18D_B_Monocle3_trajectory_by_pseudotime.png`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result18D_formal_Monocle3_hepatocyte_pseudotime/figures/Fig18D_B_Monocle3_trajectory_by_pseudotime.pdf`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result18D_formal_Monocle3_hepatocyte_pseudotime/figures/Fig18D_C_Monocle3_trajectory_by_Biba_score.png`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result18D_formal_Monocle3_hepatocyte_pseudotime/figures/Fig18D_C_Monocle3_trajectory_by_Biba_score.pdf`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result18D_formal_Monocle3_hepatocyte_pseudotime/figures/Fig18D_D_core_target_expression_on_trajectory.png`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result18D_formal_Monocle3_hepatocyte_pseudotime/figures/Fig18D_D_core_target_expression_on_trajectory.pdf`

### Software and execution conditions

External dependencies: `Matrix`, `Seurat`, `SeuratObject`, `dplyr`, `ggplot2`, `monocle3`, `readr`, `scales`, `stringr`, `tibble`, `tidyr`.

Requires the clean-state Seurat object and Step8 target table. This entry uses Monocle3, including graph learning and cell ordering.

Execution can write or replace files at the listed output paths and may reuse existing checkpoints. Supply the documented prepared objects and matching identifiers; do not substitute the aggregate result tables for count matrices. Dependency versions and resource terms are described in the repository environment and software guides.

License: MIT for this listed original code file. Copyright (c) 2026 Shichao Wan. External packages and data retain their own terms.
