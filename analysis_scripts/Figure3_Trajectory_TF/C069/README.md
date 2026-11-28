# C069 — script instructions

Version 1.1.0. Workspace root: `BIBA_PROJECT_ROOT` (defaults to the working directory). Use the [execution guide](../../../docs/RUNNING.md) before running an entry.

## C069 — Monocle3 dynamic modules

Script: [run_Monocle3_dynamic_modules_publication_v1.R](run_Monocle3_dynamic_modules_publication_v1.R) · Manuscript context: Figure 3; Table S3.

Native graph_test, dynamic modules and enrichment on an existing Monocle3 CDS, retaining its graph and root.

### Inputs

- `${BIBA_PROJECT_ROOT}/results/_ADVANCED_SC_REPAIR_RERUN_V2/00_Normalization_Audit/GSE202379_AllCells_ADVANCED_VALIDATED_NORMALIZED.rds`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result18D_formal_Monocle3_hepatocyte_pseudotime/rds/Step18D_Monocle3_hepatocyte_cds.rds`

### Outputs and checkpoint locations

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

### Software and execution conditions

External dependencies: `Matrix`, `Seurat`, `clusterProfiler`, `dplyr`, `ggplot2`, `monocle3`, `msigdbr`, `org.Hs.eg.db`, `pheatmap`.

Requires the existing C035 CDS and the validated normalized Seurat object. Retains the supplied trajectory graph/root; it does not recompute learn_graph/order_cells.

Execution can write or replace files at the listed output paths and may reuse existing checkpoints. Supply the documented prepared objects and matching identifiers; do not substitute the aggregate result tables for count matrices. Dependency versions and resource terms are described in the repository environment and software guides.

License: MIT for this listed original code file. Copyright (c) 2026 Shichao Wan. External packages and data retain their own terms.
