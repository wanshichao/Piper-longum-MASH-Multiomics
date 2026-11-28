# C118 — script instructions

Version 1.1.0. Workspace root: `BIBA_PROJECT_ROOT` (defaults to the working directory). Use the [execution guide](../../../docs/RUNNING.md) before running an entry.

## C118 — External bulk support and target evidence

Script: [run_external_bulk_validation_v3.R](run_external_bulk_validation_v3.R) · Manuscript context: Figures 6-7.

Prepared GSE130970/GSE126848 analyses and existing bulk/module evidence, with an explicit four-gene evidence export.

### Inputs

- `Prepared GSE130970/GSE126848 count and phenotype caches; bulk/WGCNA/target-evidence tables`
- `${BIBA_PROJECT_ROOT}/results/_Mechanism_axis_lock/05_gene_set/Biba_MASLD_locked_mechanism_gene_set.csv`
- `${BIBA_PROJECT_ROOT}/results/_MainFigure_Publication_Additions/16_Figure4_Formal_FullTranscriptome_WGCNA_v2/04_network_modules/gene_module_assignment.csv`
- `${BIBA_PROJECT_ROOT}/results/_bulk_GSE135251_round2_preparation/03_expression_matrix/GSE135251_gene_symbol_matrix.csv`
- `${BIBA_PROJECT_ROOT}/results/_FINAL_TARGET_PRIORITIZATION/02_Target_Evidence_Matrix/final_target_evidence_matrix.csv`
- `${BIBA_PROJECT_ROOT}/results/_Bulk_round2_locked_mechanism_axis/03_condition_trend/bulk_locked_axis_condition_stats.csv`
- `${BIBA_PROJECT_ROOT}/results/_bulk_GSE135251_round2_formal_validation/03_candidate_targets/GSE135251_candidate_target_statistics.csv`
- `${BIBA_PROJECT_ROOT}/results/_MainFigure_Publication_Additions/18_Figure4_Independent_ExternalBulk_Validation_v3/00_input_audit/input_cache_ascii/GSE130970_counts.csv.gz`
- `${BIBA_PROJECT_ROOT}/results/_MainFigure_Publication_Additions/18_Figure4_Independent_ExternalBulk_Validation_v3/00_input_audit/input_cache_ascii/GSE130970_phenotype.csv`
- `${BIBA_PROJECT_ROOT}/results/_MainFigure_Publication_Additions/18_Figure4_Independent_ExternalBulk_Validation_v3/00_input_audit/input_cache_ascii/GSE126848_counts.txt.gz`
- `${BIBA_PROJECT_ROOT}/results/_MainFigure_Publication_Additions/18_Figure4_Independent_ExternalBulk_Validation_v3/00_input_audit/input_cache_ascii/GSE126848_phenotype.csv`

### Outputs and checkpoint locations

- `${BIBA_PROJECT_ROOT}/results/_MainFigure_Publication_Additions/18_Figure4_Independent_ExternalBulk_Validation_v3/03_signature_validation/external_signature_validation_statistics.csv`
- `${BIBA_PROJECT_ROOT}/results/_FINAL_TARGET_PRIORITIZATION_V3/final_docking_candidates_v3_PRE_DOCKING.csv`
- `${BIBA_PROJECT_ROOT}/results/_MainFigure_Publication_Additions/18_Figure4_Independent_ExternalBulk_Validation_v3/08_figure_candidates/Figure4F_external_signature_forest.png`
- `${BIBA_PROJECT_ROOT}/results/_MainFigure_Publication_Additions/18_Figure4_Independent_ExternalBulk_Validation_v3/08_figure_candidates/Figure4F_external_signature_forest.pdf`
- `${BIBA_PROJECT_ROOT}/results/_MainFigure_Publication_Additions/18_Figure4_Independent_ExternalBulk_Validation_v3/08_figure_candidates/Figure4G_external_target_forest.png`
- `${BIBA_PROJECT_ROOT}/results/_MainFigure_Publication_Additions/18_Figure4_Independent_ExternalBulk_Validation_v3/08_figure_candidates/Figure4G_external_target_forest.pdf`
- `${BIBA_PROJECT_ROOT}/results/_MainFigure_Publication_Additions/18_Figure4_Independent_ExternalBulk_Validation_v3/07_module_preservation/module_preservation_summary.csv`
- `${BIBA_PROJECT_ROOT}/results/_MainFigure_Publication_Additions/18_Figure4_Independent_ExternalBulk_Validation_v3/07_module_preservation/module_preservation_object.rds`
- `${BIBA_PROJECT_ROOT}/results/_MainFigure_Publication_Additions/18_Figure4_Independent_ExternalBulk_Validation_v3/00_input_audit/external_cohort_inventory.csv`
- `${BIBA_PROJECT_ROOT}/results/_MainFigure_Publication_Additions/18_Figure4_Independent_ExternalBulk_Validation_v3/00_input_audit/sample_metadata_audit.csv`
- `${BIBA_PROJECT_ROOT}/results/_MainFigure_Publication_Additions/18_Figure4_Independent_ExternalBulk_Validation_v3/00_input_audit/expression_matrix_audit.csv`
- `${BIBA_PROJECT_ROOT}/results/_MainFigure_Publication_Additions/18_Figure4_Independent_ExternalBulk_Validation_v3/00_input_audit/GSE130970_sample_id_matching.csv`
- `${BIBA_PROJECT_ROOT}/results/_MainFigure_Publication_Additions/18_Figure4_Independent_ExternalBulk_Validation_v3/00_input_audit/GSE126848_sample_id_matching.csv`
- `${BIBA_PROJECT_ROOT}/results/_MainFigure_Publication_Additions/18_Figure4_Independent_ExternalBulk_Validation_v3/00_input_audit/sample_id_matching.csv`
- `${BIBA_PROJECT_ROOT}/results/_MainFigure_Publication_Additions/18_Figure4_Independent_ExternalBulk_Validation_v3/00_input_audit/gene_identifier_audit.csv`
- `${BIBA_PROJECT_ROOT}/results/_MainFigure_Publication_Additions/18_Figure4_Independent_ExternalBulk_Validation_v3/00_input_audit/old_vst_matrix_overlap_audit.csv`
- `${BIBA_PROJECT_ROOT}/results/_MainFigure_Publication_Additions/18_Figure4_Independent_ExternalBulk_Validation_v3/00_input_audit/cohort_usability_decision.csv`

### Software and execution conditions

External dependencies: `AnnotationDbi`, `WGCNA`, `edgeR`, `fgsea`, `ggplot2`, `limma`, `org.Hs.eg.db`.

Requires prepared count/phenotype caches, the curated axis, WGCNA module assignments and existing bulk/target-evidence tables. PIK3R1 remains in the competing candidate evidence; the final evidence export explicitly selects NR3C1, ALDH1A1, MAPK14 and ROCK2. This is not an automatic Top4 threshold.

Execution can write or replace files at the listed output paths and may reuse existing checkpoints. Supply the documented prepared objects and matching identifiers; do not substitute the aggregate result tables for count matrices. Dependency versions and resource terms are described in the repository environment and software guides.

License: MIT for this listed original code file. Copyright (c) 2026 Shichao Wan. External packages and data retain their own terms.
