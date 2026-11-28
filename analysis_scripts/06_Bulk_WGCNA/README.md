# A03 / A04 / A05 — script instructions

Version 1.1.0. Workspace root: `BIBA_PROJECT_ROOT` (defaults to the working directory). Use the [execution guide](../../docs/RUNNING.md) before running an entry.

## A03 — Bulk mechanism-axis scoring

Script: [run_bulk_round2_locked_mechanism_axis.py](run_bulk_round2_locked_mechanism_axis.py) · Manuscript context: Figure 6.

GSE135251 scoring and condition trends using the curated 71-gene mechanism axis.

### Inputs

- `results/_Mechanism_axis_lock/05_gene_set/Biba_MASLD_locked_mechanism_gene_set.csv`
- `results/_bulk_GSE135251_round2_preparation/02_metadata/GSE135251_metadata_clean.csv`
- `results/_bulk_GSE135251_round2_preparation/03_expression_matrix/GSE135251_gene_symbol_count_matrix.csv`
- `results/_bulk_GSE135251_round2_preparation/03_expression_matrix/GSE135251_log2CPM_matrix.csv`

### Outputs and checkpoint locations

- `results/_Bulk_round2_locked_mechanism_axis/{00_audit..09_summary}; 02_module_score/bulk_locked_mechanism_module_scores.csv; 03_condition_trend/bulk_locked_axis_condition_stats.csv`

### Software and execution conditions

External dependencies: `matplotlib`, `numpy`, `pandas`, `scipy`.

Requires prepared bulk log2CPM/counts/metadata and C116 axis/evidence tables. Its exploratory file checks do not constitute the formal WGCNA computation; A05 provides the WGCNA entry point.

Execution can write or replace files at the listed output paths and may reuse existing checkpoints. Supply the documented prepared objects and matching identifiers; do not substitute the aggregate result tables for count matrices. Dependency versions and resource terms are described in the repository environment and software guides.

License: MIT for this listed original code file. Copyright (c) 2026 Shichao Wan. External packages and data retain their own terms.

## A04 — Bulk GSEA and GSVA

Script: [run_formal_gsea_gsva_v2.R](run_formal_gsea_gsva_v2.R) · Manuscript context: Figure 6; Table S6.

Formal limma-voom, Hallmark/Reactome/KEGG fgsea, and GSVA on prepared bulk inputs.

### Inputs

- `results/_bulk_GSE135251_round2_preparation/01_counts_matrix/GSE135251_raw_count_matrix.csv`
- `results/_bulk_GSE135251_round2_preparation/02_metadata/GSE135251_metadata_clean.csv`
- `results/_bulk_GSE135251_round2_preparation/03_expression_matrix/GSE135251_log2CPM_matrix.csv`

### Outputs and checkpoint locations

- `results/_MainFigure_Publication_Additions/15_Figure4_Formal_GSEA_GSVA_v2/{00_input_audit..09_summary}; 01_DEG_rank/formal_analysis_objects.rds`

### Software and execution conditions

External dependencies: `BiocParallel`, `GSVA`, `cowplot`, `data.table`, `edgeR`, `fgsea`, `ggplot2`, `grid`, `limma`, `msigdbr`, `pheatmap`.

Requires prepared bulk matrices/metadata and gene-set resources. Checkpoint files may be reused. formal_analysis_objects.rds is consumed by A05.

Execution can write or replace files at the listed output paths and may reuse existing checkpoints. Supply the documented prepared objects and matching identifiers; do not substitute the aggregate result tables for count matrices. Dependency versions and resource terms are described in the repository environment and software guides.

License: MIT for this listed original code file. Copyright (c) 2026 Shichao Wan. External packages and data retain their own terms.

## A05 — Full-transcriptome WGCNA

Script: [run_formal_fulltranscriptome_wgcna_v2.R](run_formal_fulltranscriptome_wgcna_v2.R) · Manuscript context: Figure 6; Table S7.

WGCNA modules, module-trait relationships, enrichment and hub-gene summaries from the formal bulk objects.

### Inputs

- `results/_MainFigure_Publication_Additions/02_Figure4_Formal_WGCNA_and_ScoreExpansion_v1/01_expanded_signature_scores/expanded_bulk_signature_scores.csv`
- `results/_MainFigure_Publication_Additions/15_Figure4_Formal_GSEA_GSVA_v2/01_DEG_rank/formal_analysis_objects.rds`
- `results/_Mechanism_axis_lock/05_gene_set/Biba_MASLD_locked_mechanism_gene_set.csv`

### Outputs and checkpoint locations

- `results/_MainFigure_Publication_Additions/16_Figure4_Formal_FullTranscriptome_WGCNA_v2/{00_input_QC..11_summary}; 04_network_modules/gene_module_assignment.csv; 05_module_trait/module_trait_correlations_long.csv`

### Software and execution conditions

External dependencies: `AnnotationDbi`, `WGCNA`, `data.table`, `ggplot2`, `igraph`, `msigdbr`, `org.Hs.eg.db`.

Requires A04 formal_analysis_objects.rds, separately prepared expanded_bulk_signature_scores.csv and the curated axis table. Network gene selection is full-transcriptome, rather than limited to the 71-gene axis.

Execution can write or replace files at the listed output paths and may reuse existing checkpoints. Supply the documented prepared objects and matching identifiers; do not substitute the aggregate result tables for count matrices. Dependency versions and resource terms are described in the repository environment and software guides.

License: MIT for this listed original code file. Copyright (c) 2026 Shichao Wan. External packages and data retain their own terms.
