# Script catalog — v1.1.0

Entry identifiers are stable navigation labels. Each link opens the corresponding script and its input, output and execution requirements. Figure/table associations describe the supplied analytical stage; figure-layout entries consume existing assets.

| Entry | Manuscript context | Purpose | Source file |
| --- | --- | --- | --- |
| A01 | Figure 2 | Pseudobulk differential expression and sensitivity | [run_fig2_case_sensitivity.R](../analysis_scripts/02_Single_Nucleus_RNAseq/run_fig2_case_sensitivity.R) · [README](../analysis_scripts/02_Single_Nucleus_RNAseq/README.md) |
| A02 | Figure 2 | Pseudobulk Hallmark enrichment | [run_fig2_gsea_sensitivity.R](../analysis_scripts/02_Single_Nucleus_RNAseq/run_fig2_gsea_sensitivity.R) · [README](../analysis_scripts/02_Single_Nucleus_RNAseq/README.md) |
| A03 | Figure 6 | Bulk mechanism-axis scoring | [run_bulk_round2_locked_mechanism_axis.py](../analysis_scripts/06_Bulk_WGCNA/run_bulk_round2_locked_mechanism_axis.py) · [README](../analysis_scripts/06_Bulk_WGCNA/README.md) |
| A04 | Figure 6; Table S6 | Bulk GSEA and GSVA | [run_formal_gsea_gsva_v2.R](../analysis_scripts/06_Bulk_WGCNA/run_formal_gsea_gsva_v2.R) · [README](../analysis_scripts/06_Bulk_WGCNA/README.md) |
| A05 | Figure 6; Table S7 | Full-transcriptome WGCNA | [run_formal_fulltranscriptome_wgcna_v2.R](../analysis_scripts/06_Bulk_WGCNA/run_formal_fulltranscriptome_wgcna_v2.R) · [README](../analysis_scripts/06_Bulk_WGCNA/README.md) |
| P01 | Figure 3 | Trajectory figure layout | [Figure3_FINAL_REVISED_v13_FOOD_FUNCTION_SIZE_FOR_WINDOWS.R](../analysis_scripts/10_Figure_Generation/Figure3_FINAL_REVISED_v13_FOOD_FUNCTION_SIZE_FOR_WINDOWS.R) · [README](../analysis_scripts/10_Figure_Generation/README.md) |
| P02 | Figure 7 | Target and docking panel composition | [Figure8_TARGET_DOCKING_6PANEL_MAIN.R](../analysis_scripts/10_Figure_Generation/Figure8_TARGET_DOCKING_6PANEL_MAIN.R) · [README](../analysis_scripts/10_Figure_Generation/README.md) |
| C035 | Figure 3 | Monocle3 hepatocyte trajectory | [18D_formal_Monocle3_hepatocyte_pseudotime.R](../analysis_scripts/Figure3_Trajectory_TF/C035/18D_formal_Monocle3_hepatocyte_pseudotime.R) · [README](../analysis_scripts/Figure3_Trajectory_TF/C035/README.md) |
| C069 | Figure 3; Table S3 | Monocle3 dynamic modules | [run_Monocle3_dynamic_modules_publication_v1.R](../analysis_scripts/Figure3_Trajectory_TF/C069/run_Monocle3_dynamic_modules_publication_v1.R) · [README](../analysis_scripts/Figure3_Trajectory_TF/C069/README.md) |
| C072 | Figure 3; Table S3 | TF activity along pseudotime | [18I_TF_regulon_activity_along_Monocle3_pseudotime.R](../analysis_scripts/Figure3_Trajectory_TF/C072/18I_TF_regulon_activity_along_Monocle3_pseudotime.R) · [README](../analysis_scripts/Figure3_Trajectory_TF/C072/README.md) |
| C090 | Figure 5 | CosMx signature mapping | [12B_spatial_Biba_score_mapping.R](../analysis_scripts/Figure5_Spatial/C090/12B_spatial_Biba_score_mapping.R) · [README](../analysis_scripts/Figure5_Spatial/C090/README.md) |
| C091 | Figure 5 | CosMx hotspots and co-localization | [12C_spatial_Biba_hotspot_colocalization.R](../analysis_scripts/Figure5_Spatial/C091/12C_spatial_Biba_hotspot_colocalization.R) · [README](../analysis_scripts/Figure5_Spatial/C091/README.md) |
| C092 | Figure 5 | CosMx cell-type and niche context | [12G_spatial_cell_type_domain_annotation.R](../analysis_scripts/Figure5_Spatial/C092/12G_spatial_cell_type_domain_annotation.R) · [README](../analysis_scripts/Figure5_Spatial/C092/README.md) |
| C106 | Figure 6 | Single-nucleus matched backgrounds | [03b_refine_scRNA_matched_sets.R](../analysis_scripts/Figure6_Mechanism_Axis/C106/03b_refine_scRNA_matched_sets.R) · [README](../analysis_scripts/Figure6_Mechanism_Axis/C106/README.md) |
| C107 | Figure 6 | Single-nucleus matched-null endpoints | [04_scRNA_matched_null_endpoints.R](../analysis_scripts/Figure6_Mechanism_Axis/C107/04_scRNA_matched_null_endpoints.R) · [README](../analysis_scripts/Figure6_Mechanism_Axis/C107/README.md) |
| C109 | Figure 6 | Spatial matched backgrounds | [05b_refine_spatial_matched_sets.R](../analysis_scripts/Figure6_Mechanism_Axis/C109/05b_refine_spatial_matched_sets.R) · [README](../analysis_scripts/Figure6_Mechanism_Axis/C109/README.md) |
| C110 | Figure 6 | Spatial matched-null endpoints | [06_spatial_matched_null_endpoints.R](../analysis_scripts/Figure6_Mechanism_Axis/C110/06_spatial_matched_null_endpoints.R) · [README](../analysis_scripts/Figure6_Mechanism_Axis/C110/README.md) |
| C116 | Figure 6 | Curated 71-gene mechanism axis | [build_mechanism_axis_lock.py](../analysis_scripts/Figure6_Mechanism_Axis/C116/build_mechanism_axis_lock.py) · [README](../analysis_scripts/Figure6_Mechanism_Axis/C116/README.md) |
| C118 | Figures 6-7 | External bulk support and target evidence | [run_external_bulk_validation_v3.R](../analysis_scripts/Figure6_Mechanism_Axis/C118/run_external_bulk_validation_v3.R) · [README](../analysis_scripts/Figure6_Mechanism_Axis/C118/README.md) |
| C140 | Figure 7; Table S8 | Machine-learning candidate prioritization | [run_ml_locked_axis_target_selection.py](../analysis_scripts/Figure7_Target_Prioritization/C140/run_ml_locked_axis_target_selection.py) · [README](../analysis_scripts/Figure7_Target_Prioritization/C140/README.md) |
| C142 | Figure 7; Table S8 | STRING network prioritization | [run_final_string_ppi_target_lock.py](../analysis_scripts/Figure7_Target_Prioritization/C142/run_final_string_ppi_target_lock.py) · [README](../analysis_scripts/Figure7_Target_Prioritization/C142/README.md) |
| C153 | Table S9 | ALDH1A1 virtual perturbation | [RUN_ALDH1A1_FORMAL_CHILD.R](../analysis_scripts/TableS9_Virtual_Perturbation/C153/RUN_ALDH1A1_FORMAL_CHILD.R) · [README](../analysis_scripts/TableS9_Virtual_Perturbation/C153/README.md) |
| C154 | Table S9 | MAPK14 virtual perturbation | [RUN_MAPK14_FORMAL_CHILD.R](../analysis_scripts/TableS9_Virtual_Perturbation/C154/RUN_MAPK14_FORMAL_CHILD.R) · [README](../analysis_scripts/TableS9_Virtual_Perturbation/C154/README.md) |
| C155 | Table S9 | NR3C1 virtual perturbation | [RUN_NR3C1_FORMAL_CHILD.R](../analysis_scripts/TableS9_Virtual_Perturbation/C155/RUN_NR3C1_FORMAL_CHILD.R) · [README](../analysis_scripts/TableS9_Virtual_Perturbation/C155/README.md) |
| C156 | Table S9 | ROCK2 virtual perturbation | [RUN_ROCK2_FORMAL_CHILD.R](../analysis_scripts/TableS9_Virtual_Perturbation/C156/RUN_ROCK2_FORMAL_CHILD.R) · [README](../analysis_scripts/TableS9_Virtual_Perturbation/C156/README.md) |

## Analytical interpretation

Monocle3 entries describe inferred cell-state trajectories. DoRothEA/ULM estimates TF activity. Spatial associations, bulk comparisons, WGCNA, ML/STRING prioritization, virtual perturbations and docking-related panels provide computational evidence; they do not establish a causal mechanism or experimentally validate a drug target.

C116 includes curated seeds. C140/C142 retain the 16-candidate scope. C118 retains PIK3R1 in competing evidence and uses an explicit four-gene export list. Detailed conditions are stated in the entry READMEs.

P01 is a figure-layout entry; P02 is a PDF-composition entry with a separate license notice. Historical Figure8 filenames in P02 refer to supplied assets used for the current Figure 7 composition.
