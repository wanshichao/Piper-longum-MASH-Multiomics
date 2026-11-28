# P01 / P02 — script instructions

Version 1.1.0. Workspace root: `BIBA_PROJECT_ROOT` (defaults to the working directory). Use the [execution guide](../../docs/RUNNING.md) before running an entry.

## P01 — Trajectory figure layout

Script: [Figure3_FINAL_REVISED_v13_FOOD_FUNCTION_SIZE_FOR_WINDOWS.R](Figure3_FINAL_REVISED_v13_FOOD_FUNCTION_SIZE_FOR_WINDOWS.R) · Manuscript context: Figure 3.

Figure composition from existing trajectory, dynamic-module and TF-activity tables and panels.

### Inputs

- `Clean_subcluster_Biba_score_long.csv`
- `Fig18D_A_Monocle3_trajectory_by_clean_state.pdf`
- `Fig18D_A_Monocle3_trajectory_by_clean_state.png`
- `Fig18D_B_Monocle3_trajectory_by_pseudotime.pdf`
- `Fig18D_B_Monocle3_trajectory_by_pseudotime.png`
- `Fig18D_C_Monocle3_trajectory_by_Biba_score.pdf`
- `Fig18D_C_Monocle3_trajectory_by_Biba_score.png`
- `Fig18E_A_clean_Monocle3_trajectory_by_clean_state.pdf`
- `Fig18E_A_clean_Monocle3_trajectory_by_clean_state.png`
- `Fig18E_B_clean_Monocle3_trajectory_by_pseudotime.pdf`
- `Fig18E_B_clean_Monocle3_trajectory_by_pseudotime.png`
- `Fig18E_C_clean_Monocle3_trajectory_by_Biba_score.pdf`
- `Fig18E_C_clean_Monocle3_trajectory_by_Biba_score.png`
- `PanelC_Biba_target_activity_UMAP_v12.pdf`
- `PanelC_Biba_target_activity_UMAP_v12.png`
- `Pseudotime_Module_G_selected_module_trends.pdf`
- `Pseudotime_Module_G_selected_module_trends.png`
- `Pseudotime_Module_H_selected_module_heatmap.pdf`
- `Pseudotime_Module_H_selected_module_heatmap.png`
- `Pseudotime_Module_I_selected_module_enrichment.pdf`
- `Pseudotime_Module_I_selected_module_enrichment.png`
- `Step18E_state_level_pseudotime_Biba_lock_table.csv`
- `Step18F_pseudotime_decile_mechanism_module_dynamics_long.csv`
- `Step18I_TF_regulon_activity_by_pseudotime_decile.csv`
- `Step18I_selected_TFs_for_manuscript_interpretation.csv`
- `pseudotime_module_temporal_scores.csv`
- `pseudotime_selected_module_axis_map.csv`
- `pseudotime_selected_module_enrichment.csv`

### Outputs and checkpoint locations

- `results/_FINAL_SUBMISSION_REVISED/Figure3_FINAL_V13_FOOD_FUNCTION_SIZE/Figure3_FINAL.pdf; Figure3_FINAL_600dpi.tiff; Figure3_FINAL_review.png; PanelF/G/H_FINAL_QC.pdf`

### Software and execution conditions

External dependencies: `data.table`, `ggplot2`, `grid`, `magick`, `patchwork`, `pdftools`, `scales`, `tools`.

Reads existing tables and panel assets through recursive filename discovery and fallback branches. Use a workspace containing an unambiguous set of intended assets. This is a layout entry point, rather than an upstream inference entry point.

Execution can write or replace files at the listed output paths and may reuse existing checkpoints. Supply the documented prepared objects and matching identifiers; do not substitute the aggregate result tables for count matrices. Dependency versions and resource terms are described in the repository environment and software guides.

License: MIT for this listed original code file. Copyright (c) 2026 Shichao Wan. External packages and data retain their own terms.

## P02 — Target and docking panel composition

Script: [Figure8_TARGET_DOCKING_6PANEL_MAIN.R](Figure8_TARGET_DOCKING_6PANEL_MAIN.R) · Manuscript context: Figure 7.

Composition of existing ML/STRING panels and docking pose panels; the historical filename uses Figure8.

### Inputs

- `Fig7_Fig8_SUBMISSION/01_FIGURES_FINAL/Figure8_FINAL_REVIEW.pdf`
- `Fig7_Fig8_SUBMISSION/01_FIGURES_FINAL/Figure9_Main_Submission_Candidate(1).pdf`
- `Fig7_Fig8_SUBMISSION/01_FIGURES_FINAL/Figure9_Main_Submission_Candidate.pdf`

### Outputs and checkpoint locations

- `Fig7_Fig8_SUBMISSION/01_FIGURES_FINAL/Figure8_TARGET_DOCKING_6PANEL_REVIEW.pdf; Figure8_TARGET_DOCKING_6PANEL_REVIEW_600dpi.tiff; Figure8_TARGET_DOCKING_6PANEL_Legend_EN.txt`

### Software and execution conditions

External dependencies: `PyMuPDF`, `pdftools`.

Retained for manuscript code context. The R wrapper and embedded Python require pdftools and PyMuPDF, and read existing review/docking PDFs. The entire entry is outside MIT; consult P02_LICENSE_NOTICE.md before any reuse. The script performs composition, rather than docking simulation.

Execution can write or replace files at the listed output paths and may reuse existing checkpoints. Supply the documented prepared objects and matching identifiers; do not substitute the aggregate result tables for count matrices. Dependency versions and resource terms are described in the repository environment and software guides.

License: excluded from MIT; see the root P02_LICENSE_NOTICE.md. No reuse permission is currently granted.
