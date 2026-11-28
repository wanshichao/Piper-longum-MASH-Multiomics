# Input and output map — v1.1.0

References are relative to the prepared workspace selected by `BIBA_PROJECT_ROOT`, unless an environment variable or filename-discovery rule is shown. They are runtime input/output references, not an original-source path mapping. Dynamic discovery and conditional inputs should be read together with each script. The bundled nine aggregate tables are outputs rather than replacements for input matrices or objects.

Use a separate analysis workspace. Outputs/checkpoints can be reused or overwritten at the listed paths. Patient/sample-level outputs generated during an analysis require their own data-use review before sharing.

## A01 — Pseudobulk differential expression and sensitivity

edgeR comparisons and patient-level fraction sensitivity from prepared GSE202379 counts and clinical mappings.

Requires frozen pseudobulk counts, patient/sample crosswalks and clinical covariates. Set SENS_OUT to an existing writable directory. The script retains its prepared-input comparisons and sensitivity branches.

Inputs:

- `results/_FOUR_GEO_CLINICAL_AUDIT_FINAL/04_GSE202379_PATIENT_SAMPLE_CROSSWALK.csv`
- `results/_Figure2_core_hepatocyte_formal_v3/02_pseudobulk/core_primary_metadata_cell50.csv`
- `results/_Figure2_core_hepatocyte_formal_v3/02_pseudobulk/core_primary_raw_counts_cell50.rds`
- `results/_Figure2_core_hepatocyte_formal_v3/04_edgeR/core_fibrosis_ordinal_edgeR.csv`
- `results/_Figure2_core_identity_plasticity_audit_v4/05_patient_level_fractions/patient_category_fractions_A_B.csv`
- `results/_Figure2_core_identity_plasticity_audit_v4/05_patient_level_fractions/patient_fraction_fibrosis_trend_statistics.csv`
- `results/_Figure2_hepatocyte_state_deepening_v1/02_patient_state_abundance/patient_state_fractions.csv`
- `results/_Figure2_hepatocyte_state_deepening_v1/03_patient_state_pseudobulk/pseudobulk_sample_metadata.csv`
- `results/_Figure2_hepatocyte_state_deepening_v1/04_patient_level_scores/patient_state_signature_scores.csv`

Outputs and checkpoint locations:

- `SENS_OUT/03_GSE202379_PATIENT_INPUT_AUDIT.csv; 09_FIGURE2_CORE_DEG_SENSITIVITY.csv; 10_FIGURE2_ordinal_TRUE_edgeR.csv; 10_FIGURE2_binary_TRUE_edgeR.csv; 11_FIGURE2_PATIENT_FRACTION_SENSITIVITY.csv`

## A02 — Pseudobulk Hallmark enrichment

Hallmark fgsea using the prepared original and case-only edgeR rank tables.

Requires both original and A01 case-only edgeR rank tables. Keep SENS_OUT at the relative location expected by the script. This entry uses msigdbr(db_species, collection); the bulk historical msigdbr 7.5.1 environment uses a different API.

Inputs:

- `results/_FINAL_CONTROL_EXCLUSION_SENSITIVITY_V1/10_FIGURE2_ordinal_TRUE_edgeR.csv`
- `results/_Figure2_core_hepatocyte_formal_v3/04_edgeR/core_fibrosis_ordinal_edgeR.csv`

Outputs and checkpoint locations:

- `SENS_OUT/16_FIGURE2_HALLMARK_GSEA_SENSITIVITY.csv`

## A03 — Bulk mechanism-axis scoring

GSE135251 scoring and condition trends using the curated 71-gene mechanism axis.

Requires prepared bulk log2CPM/counts/metadata and C116 axis/evidence tables. Its exploratory file checks do not constitute the formal WGCNA computation; A05 provides the WGCNA entry point.

Inputs:

- `results/_Mechanism_axis_lock/05_gene_set/Biba_MASLD_locked_mechanism_gene_set.csv`
- `results/_bulk_GSE135251_round2_preparation/02_metadata/GSE135251_metadata_clean.csv`
- `results/_bulk_GSE135251_round2_preparation/03_expression_matrix/GSE135251_gene_symbol_count_matrix.csv`
- `results/_bulk_GSE135251_round2_preparation/03_expression_matrix/GSE135251_log2CPM_matrix.csv`

Outputs and checkpoint locations:

- `results/_Bulk_round2_locked_mechanism_axis/{00_audit..09_summary}; 02_module_score/bulk_locked_mechanism_module_scores.csv; 03_condition_trend/bulk_locked_axis_condition_stats.csv`

## A04 — Bulk GSEA and GSVA

Formal limma-voom, Hallmark/Reactome/KEGG fgsea, and GSVA on prepared bulk inputs.

Requires prepared bulk matrices/metadata and gene-set resources. Checkpoint files may be reused. formal_analysis_objects.rds is consumed by A05.

Inputs:

- `results/_bulk_GSE135251_round2_preparation/01_counts_matrix/GSE135251_raw_count_matrix.csv`
- `results/_bulk_GSE135251_round2_preparation/02_metadata/GSE135251_metadata_clean.csv`
- `results/_bulk_GSE135251_round2_preparation/03_expression_matrix/GSE135251_log2CPM_matrix.csv`

Outputs and checkpoint locations:

- `results/_MainFigure_Publication_Additions/15_Figure4_Formal_GSEA_GSVA_v2/{00_input_audit..09_summary}; 01_DEG_rank/formal_analysis_objects.rds`

## A05 — Full-transcriptome WGCNA

WGCNA modules, module-trait relationships, enrichment and hub-gene summaries from the formal bulk objects.

Requires A04 formal_analysis_objects.rds, separately prepared expanded_bulk_signature_scores.csv and the curated axis table. Network gene selection is full-transcriptome, rather than limited to the 71-gene axis.

Inputs:

- `results/_MainFigure_Publication_Additions/02_Figure4_Formal_WGCNA_and_ScoreExpansion_v1/01_expanded_signature_scores/expanded_bulk_signature_scores.csv`
- `results/_MainFigure_Publication_Additions/15_Figure4_Formal_GSEA_GSVA_v2/01_DEG_rank/formal_analysis_objects.rds`
- `results/_Mechanism_axis_lock/05_gene_set/Biba_MASLD_locked_mechanism_gene_set.csv`

Outputs and checkpoint locations:

- `results/_MainFigure_Publication_Additions/16_Figure4_Formal_FullTranscriptome_WGCNA_v2/{00_input_QC..11_summary}; 04_network_modules/gene_module_assignment.csv; 05_module_trait/module_trait_correlations_long.csv`

## P01 — Trajectory figure layout

Figure composition from existing trajectory, dynamic-module and TF-activity tables and panels.

Reads existing tables and panel assets through recursive filename discovery and fallback branches. Use a workspace containing an unambiguous set of intended assets. This is a layout entry point, rather than an upstream inference entry point.

Inputs:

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

Outputs and checkpoint locations:

- `results/_FINAL_SUBMISSION_REVISED/Figure3_FINAL_V13_FOOD_FUNCTION_SIZE/Figure3_FINAL.pdf; Figure3_FINAL_600dpi.tiff; Figure3_FINAL_review.png; PanelF/G/H_FINAL_QC.pdf`

## P02 — Target and docking panel composition

Composition of existing ML/STRING panels and docking pose panels; the historical filename uses Figure8.

Retained for manuscript code context. The R wrapper and embedded Python require pdftools and PyMuPDF, and read existing review/docking PDFs. The entire entry is outside MIT; consult P02_LICENSE_NOTICE.md before any reuse. The script performs composition, rather than docking simulation.

Inputs:

- `Fig7_Fig8_SUBMISSION/01_FIGURES_FINAL/Figure8_FINAL_REVIEW.pdf`
- `Fig7_Fig8_SUBMISSION/01_FIGURES_FINAL/Figure9_Main_Submission_Candidate(1).pdf`
- `Fig7_Fig8_SUBMISSION/01_FIGURES_FINAL/Figure9_Main_Submission_Candidate.pdf`

Outputs and checkpoint locations:

- `Fig7_Fig8_SUBMISSION/01_FIGURES_FINAL/Figure8_TARGET_DOCKING_6PANEL_REVIEW.pdf; Figure8_TARGET_DOCKING_6PANEL_REVIEW_600dpi.tiff; Figure8_TARGET_DOCKING_6PANEL_Legend_EN.txt`

## C035 — Monocle3 hepatocyte trajectory

Monocle3 learn_graph/order_cells trajectory and pseudotime on a prepared clean-state Seurat object.

Requires the clean-state Seurat object and Step8 target table. This entry uses Monocle3, including graph learning and cell ordering.

Inputs:

- `${BIBA_PROJECT_ROOT}/results/scRNA/result10A_clean_state_annotation/GSE202379_AllCells_with_clean_state.rds`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result8_step8_Biba_leading_edge_mechanism/tables/Step8_prioritized_Biba_targets_clean.csv`

Outputs and checkpoint locations:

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

## C069 — Monocle3 dynamic modules

Native graph_test, dynamic modules and enrichment on an existing Monocle3 CDS, retaining its graph and root.

Requires the existing C035 CDS and the validated normalized Seurat object. Retains the supplied trajectory graph/root; it does not recompute learn_graph/order_cells.

Inputs:

- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/00_Normalization_Audit/GSE202379_AllCells_ADVANCED_VALIDATED_NORMALIZED.rds`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result18D_formal_Monocle3_hepatocyte_pseudotime/rds/Step18D_Monocle3_hepatocyte_cds.rds`

Outputs and checkpoint locations:

- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/02_Pseudotime_Modules/pseudotime_graph_test_native.csv`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/02_Pseudotime_Modules/pseudotime_gene_modules_native.csv`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/02_Pseudotime_Modules/pseudotime_module_enrichment_native.csv`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/02_Pseudotime_Modules/frozen_pseudotime_cells.csv`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/02_Pseudotime_Modules/CDS_gene_identifier_map.csv`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/02_Pseudotime_Modules/pseudotime_dynamic_genes_FDR005.csv`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/02_Pseudotime_Modules/Pseudotime_Module_A_graph_test_summary.pdf`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/02_Pseudotime_Modules/Pseudotime_Module_A_graph_test_summary.png`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/02_Pseudotime_Modules/MONOCLE3_DYNAMIC_MODULE_REPORT.txt`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/02_Pseudotime_Modules/pseudotime_module_sizes.csv`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/02_Pseudotime_Modules/pseudotime_visualization_bins.csv`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/02_Pseudotime_Modules/pseudotime_module_temporal_scores.csv`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/02_Pseudotime_Modules/Pseudotime_Module_B_module_trends.pdf`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/02_Pseudotime_Modules/Pseudotime_Module_B_module_trends.png`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/02_Pseudotime_Modules/pseudotime_module_top_enrichment_FDR005.csv`

## C072 — TF activity along pseudotime

DoRothEA confidence A-C and decoupleR ULM TF activity on pseudotime-decile pseudobulk expression.

Requires C035 cell-level pseudotime, the Step18H TF input plan and the clean-state Seurat object. Uses DoRothEA/decoupleR ULM, rather than pySCENIC.

Inputs:

- `${BIBA_PROJECT_ROOT}/results/scRNA/result18D_formal_Monocle3_hepatocyte_pseudotime/tables/Step18D_Monocle3_cell_level_pseudotime_scores.csv`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result18H_formal_pseudotime_result_lock/tables/Step18H_TF_regulon_input_plan.csv`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result10A_clean_state_annotation/GSE202379_AllCells_with_clean_state.rds`

Outputs and checkpoint locations:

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

## C090 — CosMx signature mapping

Signature scoring and coordinate matching on public processed CosMx Seurat objects and accompanying metadata/polygons.

Requires public processed GSE292268 Seurat objects, metadata/polygon files and frozen Step8/bulk signatures. Discovery is dynamic and depends on filenames and metadata keys; this entry starts from processed spatial data.

Inputs:

- `${BIBA_PROJECT_ROOT}/data/spatial_GSE292268/GSE292268_RAW (public processed Seurat RDS, metadata and polygons)`
- `Prepared Step8 / Result2_Biba_* signature tables (dynamic discovery)`

Outputs and checkpoint locations:

- `Result2_Biba_NASH_disease_state_signature.csv`
- `Result2_Biba_fibrosis_progression_signature.csv`
- `Result2_Biba_liver_bulk_candidate_targets_summary.csv`
- `Step12B_Biba_mechanism_spatial_score_correlations.csv`
- `Step12B_all_spatial_cell_scores.csv`
- `Step12B_coordinate_matching_diagnostic.csv`

## C091 — CosMx hotspots and co-localization

Global-coordinate signature scores, mechanism co-localization, hotspots and spatial grid summaries.

Requires processed CosMx objects with global coordinates, matching metadata/polygons and the Step8 target table. Coordinate and cell identifiers must align across files.

Inputs:

- `${BIBA_PROJECT_ROOT}/data/spatial_GSE292268/GSE292268_RAW (processed objects, metadata and polygons)`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result8_step8_Biba_leading_edge_mechanism/tables/Step8_prioritized_Biba_targets_clean.csv`

Outputs and checkpoint locations:

- `${BIBA_PROJECT_ROOT}/results/spatial/result12C_Biba_hotspot_colocalization/tables/Step12C_cell_level_Biba_and_mechanism_scores_GLOBAL_coordinates.csv`
- `${BIBA_PROJECT_ROOT}/results/spatial/result12C_Biba_hotspot_colocalization/tables/Step12C_matched_genes_for_Biba_and_mechanism_modules.csv`
- `${BIBA_PROJECT_ROOT}/results/spatial/result12C_Biba_hotspot_colocalization/tables/Step12C_coordinate_source_diagnostic.csv`
- `${BIBA_PROJECT_ROOT}/results/spatial/result12C_Biba_hotspot_colocalization/tables/Step12C_Biba_high_vs_low_mechanism_effect_GLOBAL_coordinates.csv`
- `${BIBA_PROJECT_ROOT}/results/spatial/result12C_Biba_hotspot_colocalization/tables/Step12C_pixel_like_grid_Biba_hotspot_summary_GLOBAL_coordinates.csv`
- `${BIBA_PROJECT_ROOT}/results/spatial/result12C_Biba_hotspot_colocalization/tables/Step12C_Biba_high_annotation_enrichment_GLOBAL_coordinates.csv`

## C092 — CosMx cell-type and niche context

Cell-type programs and niche/domain annotation using prepared CosMx scores and niche assignments.

Requires C091 scores, the prepared Step12F grid-level niche assignments/summary and processed CosMx objects. Preserve matching cell/grid identifiers; niche assignment preparation is a separate input prerequisite.

Inputs:

- `${BIBA_PROJECT_ROOT}/results/spatial/result12C_Biba_hotspot_colocalization/tables/Step12C_cell_level_Biba_and_mechanism_scores_GLOBAL_coordinates.csv`
- `${BIBA_PROJECT_ROOT}/results/spatial/result12F_spatial_niche_biological_annotation/tables/Step12F_grid_level_spatial_niche_assignment.csv`
- `${BIBA_PROJECT_ROOT}/results/spatial/result12F_spatial_niche_biological_annotation/tables/Step12F_spatial_niche_biological_annotation_summary.csv`
- `Processed GSE292268 CosMx Seurat objects and matching metadata`

Outputs and checkpoint locations:

- `${BIBA_PROJECT_ROOT}/results/spatial/result12G_spatial_cell_type_domain_annotation/tables/Step12G_celltype_marker_match_diagnostic.csv`
- `${BIBA_PROJECT_ROOT}/results/spatial/result12G_spatial_cell_type_domain_annotation/tables/Step12G_cell_level_celltype_scores_and_spatial_niche.csv`
- `${BIBA_PROJECT_ROOT}/results/spatial/result12G_spatial_cell_type_domain_annotation/tables/Step12G_grid_level_celltype_composition.csv`
- `${BIBA_PROJECT_ROOT}/results/spatial/result12G_spatial_cell_type_domain_annotation/tables/Step12G_spatial_niche_celltype_annotation_summary.csv`
- `${BIBA_PROJECT_ROOT}/results/spatial/result12G_spatial_cell_type_domain_annotation/tables/Step12G_Biba_high_celltype_enrichment.csv`
- `${BIBA_PROJECT_ROOT}/results/spatial/result12G_spatial_cell_type_domain_annotation/figures/Fig12G_A_celltype_domain_map.png`
- `${BIBA_PROJECT_ROOT}/results/spatial/result12G_spatial_cell_type_domain_annotation/figures/Fig12G_B_celltype_composition_across_spatial_niches.png`
- `${BIBA_PROJECT_ROOT}/results/spatial/result12G_spatial_cell_type_domain_annotation/figures/Fig12G_C_Biba_high_celltype_enrichment.png`
- `${BIBA_PROJECT_ROOT}/results/spatial/result12G_spatial_cell_type_domain_annotation/figures/Fig12G_D_integrated_spatial_niche_annotation.png`
- `${BIBA_PROJECT_ROOT}/results/spatial/result12G_spatial_cell_type_domain_annotation/figures/Figure12G_spatial_celltype_domain_annotation.png`

## C106 — Single-nucleus matched backgrounds

Expression/detection matching for the 336 detected target genes against the 29,781-gene background, with 5,000 refined sets.

Requires prepared real/background gene-metric tables. Existing refined set/QC files can be reused. The 336-gene single-nucleus set is distinct from the 59-gene spatial set and the curated 71-gene mechanism axis.

Inputs:

- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/01_SC_NULL/scRNA_real_gene_metrics.csv`
- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/01_SC_NULL/scRNA_background_gene_metrics.csv`
- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/01_SC_NULL/random_matching_QC_refined.csv`
- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/01_SC_NULL/random_gene_sets_long_refined.csv`

Outputs and checkpoint locations:

- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/01_SC_NULL/random_gene_sets_long_refined.csv`
- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/01_SC_NULL/random_matching_QC_refined.csv`
- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/01_SC_NULL/random_matching_summary_refined.md`

## C107 — Single-nucleus matched-null endpoints

Endpoint comparisons for the 336-gene signature using the refined random sets, Seurat object and clean-state metadata.

Requires C106 refined sets, the prepared Seurat object and Step10A metadata. Preserve the cohort and score settings encoded in this entry. Its smoke/full branches are distinct; a smoke run does not represent the 5,000-set analysis.

Inputs:

- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/01_SC_NULL/random_gene_sets_long_refined.csv`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result10A_clean_state_annotation/tables/Step10A_allcell_metadata_with_clean_state.csv`
- `${BIBA_PROJECT_ROOT}/results/scRNA/GSE202379_BibaScore_Seurat.rds`

Outputs and checkpoint locations:

- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/01_SC_NULL/scRNA_real_endpoint_statistics.csv`
- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/01_SC_NULL/scRNA_null_endpoint_summary.csv`

## C109 — Spatial matched backgrounds

Expression/detection matching for the 59 spatially detected genes against the 941-gene background, with 5,000 refined sets.

Requires the prepared spatial real/background metrics. Existing refined set/QC files can be reused. The spatial signature contains 59 detected genes; it is separate from the single-nucleus 336-gene and mechanism-axis 71-gene sets.

Inputs:

- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/02_SPATIAL_NULL/spatial_real_gene_metrics.csv`
- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/02_SPATIAL_NULL/spatial_background_gene_metrics.csv`
- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/02_SPATIAL_NULL/spatial_matching_QC_refined.csv`
- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/02_SPATIAL_NULL/spatial_random_gene_sets_long_refined.csv`

Outputs and checkpoint locations:

- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/02_SPATIAL_NULL/spatial_random_gene_sets_long_refined.csv`
- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/02_SPATIAL_NULL/spatial_matching_QC_refined.csv`
- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/02_SPATIAL_NULL/spatial_matching_summary_refined.md`

## C110 — Spatial matched-null endpoints

Spatial matched-null and co-localization endpoints for the 59-gene signature, with slide-level and pooled summaries.

Requires C109 refined sets, C091 scores/matched genes, the Step12H clean-state score table and processed spatial objects. Preserve slide-level/pooled endpoints and the encoded overlap handling.

Inputs:

- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/02_SPATIAL_NULL/spatial_random_gene_sets_long_refined.csv`
- `${BIBA_PROJECT_ROOT}/results/spatial/result12C_Biba_hotspot_colocalization/tables/Step12C_matched_genes_for_Biba_and_mechanism_modules.csv`
- `${BIBA_PROJECT_ROOT}/results/spatial/result12C_Biba_hotspot_colocalization/tables/Step12C_cell_level_Biba_hotspot_scores.csv`
- `${BIBA_PROJECT_ROOT}/results/spatial/result12H_spatial_clean_state_signature_mapping/tables/Step12H_cell_level_clean_state_scores_with_spatial_niche_FIXED_v2.csv`
- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/02_SPATIAL_NULL/spatial_null_5000_statistics.csv`

Outputs and checkpoint locations:

- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/02_SPATIAL_NULL/spatial_real_endpoint_statistics.csv`
- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/02_SPATIAL_NULL/spatial_null_5000_statistics.csv`
- `${BIBA_PROJECT_ROOT}/results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/02_SPATIAL_NULL/spatial_null_endpoint_summary.csv`

## C116 — Curated 71-gene mechanism axis

Knowledge-guided curated seeds, enrichment overlap and existing multi-omics support, with explicit tier rules for the frozen 71-gene axis.

Requires biba_core_targets2.txt, enrichment/mapping tables and prepared single-nucleus/spatial/bulk evidence. CURATED_AXIS_GENES supplies knowledge-guided seeds; tier and overlap rules extend them. The 71-gene set is not an unbiased automatic Top71. BIBA_TARGET_ENRICHMENT_DIR selects the directory containing the four enrichment/mapping CSVs.

Inputs:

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

Outputs and checkpoint locations:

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

## C118 — External bulk support and target evidence

Prepared GSE130970/GSE126848 analyses and existing bulk/module evidence, with an explicit four-gene evidence export.

Requires prepared count/phenotype caches, the curated axis, WGCNA module assignments and existing bulk/target-evidence tables. PIK3R1 remains in the competing candidate evidence; the final evidence export explicitly selects NR3C1, ALDH1A1, MAPK14 and ROCK2. This is not an automatic Top4 threshold.

Inputs:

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

Outputs and checkpoint locations:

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

## C140 — Machine-learning candidate prioritization

Random forest, LASSO and SVM-RFE evidence within the specified 16-gene candidate set.

Requires prepared GSE135251 expression/metadata, C116 and multi-omics evidence. Preserve the original 16-candidate range, including PIK3R1. Algorithm-specific selections support prioritization and do not uniquely determine the final four targets.

Inputs:

- `${BIBA_PROJECT_ROOT}/results/_bulk_GSE135251_round2_preparation/03_expression_matrix/GSE135251_log2CPM_matrix.csv`
- `${BIBA_PROJECT_ROOT}/results/_bulk_GSE135251_round2_preparation/02_metadata/GSE135251_metadata_clean.csv`
- `${BIBA_PROJECT_ROOT}/results/_Bulk_round2_locked_mechanism_axis/04_target_expression/bulk_Tier1_target_expression_stats.csv`
- `${BIBA_PROJECT_ROOT}/results/_Multiomics_locked_axis_consistency/05_priority/multiomics_Tier1_priority_for_ML_docking.csv`
- `${BIBA_PROJECT_ROOT}/results/_Bulk_round2_locked_mechanism_axis/00_audit/bulk_round2_dataset_audit.csv`
- `${BIBA_PROJECT_ROOT}/results/_Mechanism_axis_lock/05_gene_set/Biba_MASLD_locked_mechanism_gene_set.csv`

Outputs and checkpoint locations:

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

## C142 — STRING network prioritization

Local STRING tables or API responses for the specified 16 candidates, with score-400/700 edges and integrated network evidence.

Requires the existing convergence evidence/score tables and local STRING files or the external STRING API. Keep the original 16 candidates, including PIK3R1. API responses depend on the database version; use the intended retained response for a version-specific comparison.

Inputs:

- `${BIBA_PROJECT_ROOT}/results/_Final_target_convergence/01_evidence_matrix/final_target_evidence_matrix.csv`
- `${BIBA_PROJECT_ROOT}/results/_Final_target_convergence/02_score/final_target_score_table.csv`
- `Local STRING network files or STRING API response for the specified human candidates`

Outputs and checkpoint locations:

- `${BIBA_PROJECT_ROOT}/results/_Final_STRING_PPI_target_lock/01_STRING_input/STRING_candidate_targets_human.txt`
- `${BIBA_PROJECT_ROOT}/results/_Final_STRING_PPI_target_lock/01_STRING_input/STRING_manual_upload_instruction.md`
- `${BIBA_PROJECT_ROOT}/results/_Final_STRING_PPI_target_lock/03_network_score/STRING_PPI_edges_score400.csv`
- `${BIBA_PROJECT_ROOT}/results/_Final_STRING_PPI_target_lock/03_network_score/STRING_PPI_edges_score700.csv`
- `${BIBA_PROJECT_ROOT}/results/_Final_STRING_PPI_target_lock/03_network_score/STRING_PPI_node_centrality.csv`
- `${BIBA_PROJECT_ROOT}/results/_Final_STRING_PPI_target_lock/04_final_integrated_lock/STRING_integrated_target_score_table.csv`
- `${BIBA_PROJECT_ROOT}/results/_Final_STRING_PPI_target_lock/04_final_integrated_lock/final_STRING_Top3_core_targets.txt`
- `${BIBA_PROJECT_ROOT}/results/_Final_STRING_PPI_target_lock/04_final_integrated_lock/final_STRING_Top5_docking_targets.txt`
- `${BIBA_PROJECT_ROOT}/results/_Final_STRING_PPI_target_lock/04_final_integrated_lock/final_STRING_Top10_backup_targets.txt`
- `${BIBA_PROJECT_ROOT}/results/_Final_STRING_PPI_target_lock/04_final_integrated_lock/final_STRING_target_lock_reason_table.csv`
- `${BIBA_PROJECT_ROOT}/results/_Final_STRING_PPI_target_lock/06_summary/final_STRING_PPI_target_lock_summary.md`

## C153 — ALDH1A1 virtual perturbation

scTenifoldKnk target-specific computation using the prepared fixed 2,500-gene GRN count matrix.

Requires the parent-prepared FORMAL_FIXED_GRN_RAW_COUNTS_2500genes.rds: a nonnegative integer sparse count matrix (dgCMatrix), with the target row and fixed 2,500-gene selection. Parent matrix preparation, patient balancing and gene selection are prerequisites outside this entry. Supply scTenifoldKnk/scTenifoldNet and the required R library. Existing formal output RDS files may be reused. Keep formal and smoke outputs distinct; these are inferred computational perturbations.

Inputs:

- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/02_Fixed_GRN_Input/FORMAL_FIXED_GRN_RAW_COUNTS_2500genes.rds`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/ALDH1A1/ALDH1A1_FORMAL_KNK_OUTPUT.rds`

Outputs and checkpoint locations:

- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/ALDH1A1/ALDH1A1_FORMAL_KNK_OUTPUT.rds`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/ALDH1A1/ALDH1A1_FORMAL_diffRegulation.csv`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/ALDH1A1/ALDH1A1_FORMAL_FDR05_genes.csv`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/ALDH1A1/ALDH1A1_FORMAL_TOP50.csv`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/ALDH1A1/ALDH1A1_FORMAL_STATUS.txt`

## C154 — MAPK14 virtual perturbation

scTenifoldKnk target-specific computation using the prepared fixed 2,500-gene GRN count matrix.

Requires the parent-prepared FORMAL_FIXED_GRN_RAW_COUNTS_2500genes.rds: a nonnegative integer sparse count matrix (dgCMatrix), with the target row and fixed 2,500-gene selection. Parent matrix preparation, patient balancing and gene selection are prerequisites outside this entry. Supply scTenifoldKnk/scTenifoldNet and the required R library. Existing formal output RDS files may be reused. Keep formal and smoke outputs distinct; these are inferred computational perturbations.

Inputs:

- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/02_Fixed_GRN_Input/FORMAL_FIXED_GRN_RAW_COUNTS_2500genes.rds`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/MAPK14/MAPK14_FORMAL_KNK_OUTPUT.rds`

Outputs and checkpoint locations:

- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/MAPK14/MAPK14_FORMAL_KNK_OUTPUT.rds`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/MAPK14/MAPK14_FORMAL_diffRegulation.csv`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/MAPK14/MAPK14_FORMAL_FDR05_genes.csv`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/MAPK14/MAPK14_FORMAL_TOP50.csv`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/MAPK14/MAPK14_FORMAL_STATUS.txt`

## C155 — NR3C1 virtual perturbation

scTenifoldKnk target-specific computation using the prepared fixed 2,500-gene GRN count matrix.

Requires the parent-prepared FORMAL_FIXED_GRN_RAW_COUNTS_2500genes.rds: a nonnegative integer sparse count matrix (dgCMatrix), with the target row and fixed 2,500-gene selection. Parent matrix preparation, patient balancing and gene selection are prerequisites outside this entry. Supply scTenifoldKnk/scTenifoldNet and the required R library. Existing formal output RDS files may be reused. Keep formal and smoke outputs distinct; these are inferred computational perturbations.

Inputs:

- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/02_Fixed_GRN_Input/FORMAL_FIXED_GRN_RAW_COUNTS_2500genes.rds`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/NR3C1/NR3C1_FORMAL_KNK_OUTPUT.rds`

Outputs and checkpoint locations:

- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/NR3C1/NR3C1_FORMAL_KNK_OUTPUT.rds`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/NR3C1/NR3C1_FORMAL_diffRegulation.csv`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/NR3C1/NR3C1_FORMAL_FDR05_genes.csv`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/NR3C1/NR3C1_FORMAL_TOP50.csv`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/NR3C1/NR3C1_FORMAL_STATUS.txt`

## C156 — ROCK2 virtual perturbation

scTenifoldKnk target-specific computation using the prepared fixed 2,500-gene GRN count matrix.

Requires the parent-prepared FORMAL_FIXED_GRN_RAW_COUNTS_2500genes.rds: a nonnegative integer sparse count matrix (dgCMatrix), with the target row and fixed 2,500-gene selection. Parent matrix preparation, patient balancing and gene selection are prerequisites outside this entry. Supply scTenifoldKnk/scTenifoldNet and the required R library. Existing formal output RDS files may be reused. Keep formal and smoke outputs distinct; these are inferred computational perturbations.

Inputs:

- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/02_Fixed_GRN_Input/FORMAL_FIXED_GRN_RAW_COUNTS_2500genes.rds`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/ROCK2/ROCK2_FORMAL_KNK_OUTPUT.rds`

Outputs and checkpoint locations:

- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/ROCK2/ROCK2_FORMAL_KNK_OUTPUT.rds`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/ROCK2/ROCK2_FORMAL_diffRegulation.csv`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/ROCK2/ROCK2_FORMAL_FDR05_genes.csv`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/ROCK2/ROCK2_FORMAL_TOP50.csv`
- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/ROCK2/ROCK2_FORMAL_STATUS.txt`
