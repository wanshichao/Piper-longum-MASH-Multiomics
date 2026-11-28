# C140 — script instructions

Version 1.1.0. Workspace root: `BIBA_PROJECT_ROOT` (defaults to the working directory). Use the [execution guide](../../../docs/RUNNING.md) before running an entry.

## C140 — Machine-learning candidate prioritization

Script: [run_ml_locked_axis_target_selection.py](run_ml_locked_axis_target_selection.py) · Manuscript context: Figure 7; Table S8.

Random forest, LASSO and SVM-RFE evidence within the specified 16-gene candidate set.

### Inputs

- `${BIBA_PROJECT_ROOT}/results/_bulk_GSE135251_round2_preparation/03_expression_matrix/GSE135251_log2CPM_matrix.csv`
- `${BIBA_PROJECT_ROOT}/results/_bulk_GSE135251_round2_preparation/02_metadata/GSE135251_metadata_clean.csv`
- `${BIBA_PROJECT_ROOT}/results/_Bulk_round2_locked_mechanism_axis/04_target_expression/bulk_Tier1_target_expression_stats.csv`
- `${BIBA_PROJECT_ROOT}/results/_Multiomics_locked_axis_consistency/05_priority/multiomics_Tier1_priority_for_ML_docking.csv`
- `${BIBA_PROJECT_ROOT}/results/_Bulk_round2_locked_mechanism_axis/00_audit/bulk_round2_dataset_audit.csv`
- `${BIBA_PROJECT_ROOT}/results/_Mechanism_axis_lock/05_gene_set/Biba_MASLD_locked_mechanism_gene_set.csv`

### Outputs and checkpoint locations

- `${BIBA_PROJECT_ROOT}/results/_ML_locked_axis_target_selection/00_audit/ML_input_audit.csv`
- `${BIBA_PROJECT_ROOT}/results/_ML_locked_axis_target_selection/00_audit/ML_input_audit.md`
- `${BIBA_PROJECT_ROOT}/results/_ML_locked_axis_target_selection/01_feature_matrix/ML_Tier1_expression_matrix.csv`
- `${BIBA_PROJECT_ROOT}/results/_ML_locked_axis_target_selection/01_feature_matrix/ML_sample_metadata_used.csv`
- `${BIBA_PROJECT_ROOT}/results/_ML_locked_axis_target_selection/02_LASSO/LASSO_selected_genes.csv`
- `${BIBA_PROJECT_ROOT}/results/_ML_locked_axis_target_selection/03_RF/RF_feature_importance.csv`
- `${BIBA_PROJECT_ROOT}/results/_ML_locked_axis_target_selection/05_model_performance/ML_model_performance_summary.csv`
- `${BIBA_PROJECT_ROOT}/results/_ML_locked_axis_target_selection/06_final_core_targets/ML_final_core_target_table.csv`
- `${BIBA_PROJECT_ROOT}/results/_ML_locked_axis_target_selection/06_final_core_targets/ML_final_core_targets_for_docking.txt`
- `${BIBA_PROJECT_ROOT}/results/_ML_locked_axis_target_selection/08_summary/ML_locked_axis_target_selection_summary.md`
- `${BIBA_PROJECT_ROOT}/results/_ML_locked_axis_target_selection/04_SVM_RFE/SVM_RFE_selected_genes.csv`

### Software and execution conditions

External dependencies: `matplotlib`, `numpy`, `pandas`, `scikit-learn`.

Requires prepared GSE135251 expression/metadata, C116 and multi-omics evidence. Preserve the original 16-candidate range, including PIK3R1. Algorithm-specific selections support prioritization and do not uniquely determine the final four targets.

Execution can write or replace files at the listed output paths and may reuse existing checkpoints. Supply the documented prepared objects and matching identifiers; do not substitute the aggregate result tables for count matrices. Dependency versions and resource terms are described in the repository environment and software guides.

License: MIT for this listed original code file. Copyright (c) 2026 Shichao Wan. External packages and data retain their own terms.
