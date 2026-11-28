# C116 — script instructions

Version 1.1.0. Workspace root: `BIBA_PROJECT_ROOT` (defaults to the working directory). Use the [execution guide](../../../docs/RUNNING.md) before running an entry.

## C116 — Curated 71-gene mechanism axis

Script: [build_mechanism_axis_lock.py](build_mechanism_axis_lock.py) · Manuscript context: Figure 6.

Knowledge-guided curated seeds, enrichment overlap and existing multi-omics support, with explicit tier rules for the frozen 71-gene axis.

### Inputs

- `biba_core_targets2.txt and prepared enrichment/multi-omics evidence; curated seeds are encoded in the script`
- `${BIBA_TARGET_ENRICHMENT_DIR}/{GO_result_all.csv,KEGG_result_all.csv,DisGeNET_result.csv,gene_symbol_to_entrez.csv}`
- `${BIBA_PROJECT_ROOT}/results/_scRNA_Biba_high_low_state_lock_22B_formal_validation/03_target_consistency/refined_locked_focus_targets.csv`
- `${BIBA_PROJECT_ROOT}/results/spatial/result12C_Biba_hotspot_colocalization/tables/Step12C_Biba_high_vs_low_mechanism_effect_GLOBAL_coordinates.csv`
- `${BIBA_PROJECT_ROOT}/results/_Figure3_spatial_Biba_hotspot_niche_validation/04_target_spatial_support/spatial_candidate_target_priority.csv`
- `${BIBA_PROJECT_ROOT}/results/_bulk_GSE135251_round2_formal_validation/03_candidate_targets/GSE135251_candidate_target_statistics.csv`
- `${BIBA_PROJECT_ROOT}/results/_bulk_validation_round1_fix_signature_scoring/05_support_classification_fixed/bulk_signature_support_classification_fixed.csv`
- `${BIBA_PROJECT_ROOT}/results/_bulk_GSE135251_round2_formal_validation/02_signature_scoring/GSE135251_signature_statistics.csv`
- `${BIBA_PROJECT_ROOT}/bulkGEO基础验证/biba_core_targets2.txt`
- `${BIBA_TARGET_ENRICHMENT_DIR}/GO_result_all.csv`
- `${BIBA_TARGET_ENRICHMENT_DIR}/KEGG_result_all.csv`
- `${BIBA_TARGET_ENRICHMENT_DIR}/DisGeNET_result.csv`
- `${BIBA_PROJECT_ROOT}/疾病富集分析/全预测靶点结果/Biba_EnrichDO_DO_enrichment_all_results.csv`
- `${BIBA_TARGET_ENRICHMENT_DIR}/gene_symbol_to_entrez.csv`

### Outputs and checkpoint locations

- `${BIBA_PROJECT_ROOT}/results/_Mechanism_axis_lock/05_gene_set/Biba_MASLD_locked_mechanism_gene_set.csv`
- `${BIBA_PROJECT_ROOT}/results/_Mechanism_axis_lock/00_audit/mechanism_axis_input_file_audit.csv`
- `${BIBA_PROJECT_ROOT}/results/_Mechanism_axis_lock/00_audit/mechanism_axis_input_file_audit.md`
- `${BIBA_PROJECT_ROOT}/results/_Mechanism_axis_lock/01_target_enrichment/Biba_target_enrichment_mechanism_summary.csv`
- `${BIBA_PROJECT_ROOT}/results/_Mechanism_axis_lock/01_target_enrichment/Biba_target_enrichment_mechanism_summary.md`
- `${BIBA_PROJECT_ROOT}/results/_Mechanism_axis_lock/02_multiomics_existing_support/scRNA_spatial_existing_mechanism_support.csv`
- `${BIBA_PROJECT_ROOT}/results/_Mechanism_axis_lock/02_multiomics_existing_support/scRNA_spatial_existing_candidate_targets.csv`
- `${BIBA_PROJECT_ROOT}/results/_Mechanism_axis_lock/03_axis_selection/candidate_mechanism_axis_score_table.csv`
- `${BIBA_PROJECT_ROOT}/results/_Mechanism_axis_lock/03_axis_selection/candidate_mechanism_axis_selection_report.md`
- `${BIBA_PROJECT_ROOT}/results/_Mechanism_axis_lock/05_gene_set/Biba_MASLD_locked_mechanism_gene_set_by_tier.csv`
- `${BIBA_PROJECT_ROOT}/results/_Mechanism_axis_lock/05_gene_set/Biba_MASLD_locked_mechanism_gene_set.txt`
- `${BIBA_PROJECT_ROOT}/results/_Mechanism_axis_lock/05_gene_set/Biba_MASLD_locked_mechanism_gene_set_notes.md`
- `${BIBA_PROJECT_ROOT}/results/_Mechanism_axis_lock/04_locked_axis/locked_mechanism_axis_decision.md`
- `${BIBA_PROJECT_ROOT}/results/_Mechanism_axis_lock/06_downstream_plan/mechanism_gene_set_downstream_usage_plan.md`
- `${BIBA_PROJECT_ROOT}/results/_Mechanism_axis_lock/08_summary/Mechanism_axis_lock_summary.md`

### Software and execution conditions

External dependencies: `matplotlib`, `numpy`, `pandas`.

Requires biba_core_targets2.txt, enrichment/mapping tables and prepared single-nucleus/spatial/bulk evidence. CURATED_AXIS_GENES supplies knowledge-guided seeds; tier and overlap rules extend them. The 71-gene set is not an unbiased automatic Top71. BIBA_TARGET_ENRICHMENT_DIR selects the directory containing the four enrichment/mapping CSVs.

Execution can write or replace files at the listed output paths and may reuse existing checkpoints. Supply the documented prepared objects and matching identifiers; do not substitute the aggregate result tables for count matrices. Dependency versions and resource terms are described in the repository environment and software guides.

License: MIT for this listed original code file. Copyright (c) 2026 Shichao Wan. External packages and data retain their own terms.
