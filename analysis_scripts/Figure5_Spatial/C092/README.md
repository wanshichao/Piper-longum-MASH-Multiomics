# C092 — script instructions

Version 1.1.0. Workspace root: `BIBA_PROJECT_ROOT` (defaults to the working directory). Use the [execution guide](../../../docs/RUNNING.md) before running an entry.

## C092 — CosMx cell-type and niche context

Script: [12G_spatial_cell_type_domain_annotation.R](12G_spatial_cell_type_domain_annotation.R) · Manuscript context: Figure 5.

Cell-type programs and niche/domain annotation using prepared CosMx scores and niche assignments.

### Inputs

- `${BIBA_PROJECT_ROOT}/results/spatial/result12C_Biba_hotspot_colocalization/tables/Step12C_cell_level_Biba_and_mechanism_scores_GLOBAL_coordinates.csv`
- `${BIBA_PROJECT_ROOT}/results/spatial/result12F_spatial_niche_biological_annotation/tables/Step12F_grid_level_spatial_niche_assignment.csv`
- `${BIBA_PROJECT_ROOT}/results/spatial/result12F_spatial_niche_biological_annotation/tables/Step12F_spatial_niche_biological_annotation_summary.csv`
- `Processed GSE292268 CosMx Seurat objects and matching metadata`

### Outputs and checkpoint locations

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

### Software and execution conditions

External dependencies: `Matrix`, `Seurat`, `dplyr`, `ggplot2`, `patchwork`, `readr`, `scales`, `stringr`, `tidyr`.

Requires C091 scores, the prepared Step12F grid-level niche assignments/summary and processed CosMx objects. Preserve matching cell/grid identifiers; niche assignment preparation is a separate input prerequisite.

Execution can write or replace files at the listed output paths and may reuse existing checkpoints. Supply the documented prepared objects and matching identifiers; do not substitute the aggregate result tables for count matrices. Dependency versions and resource terms are described in the repository environment and software guides.

License: MIT for this listed original code file. Copyright (c) 2026 Shichao Wan. External packages and data retain their own terms.
