# C091 — script instructions

Version 1.1.0. Workspace root: `BIBA_PROJECT_ROOT` (defaults to the working directory). Use the [execution guide](../../../docs/RUNNING.md) before running an entry.

## C091 — CosMx hotspots and co-localization

Script: [12C_spatial_Biba_hotspot_colocalization.R](12C_spatial_Biba_hotspot_colocalization.R) · Manuscript context: Figure 5.

Global-coordinate signature scores, mechanism co-localization, hotspots and spatial grid summaries.

### Inputs

- `${BIBA_PROJECT_ROOT}/data/spatial_GSE292268/GSE292268_RAW (processed objects, metadata and polygons)`
- `${BIBA_PROJECT_ROOT}/results/scRNA/result8_step8_Biba_leading_edge_mechanism/tables/Step8_prioritized_Biba_targets_clean.csv`

### Outputs and checkpoint locations

- `${BIBA_PROJECT_ROOT}/results/spatial/result12C_Biba_hotspot_colocalization/tables/Step12C_cell_level_Biba_and_mechanism_scores_GLOBAL_coordinates.csv`
- `${BIBA_PROJECT_ROOT}/results/spatial/result12C_Biba_hotspot_colocalization/tables/Step12C_matched_genes_for_Biba_and_mechanism_modules.csv`
- `${BIBA_PROJECT_ROOT}/results/spatial/result12C_Biba_hotspot_colocalization/tables/Step12C_coordinate_source_diagnostic.csv`
- `${BIBA_PROJECT_ROOT}/results/spatial/result12C_Biba_hotspot_colocalization/tables/Step12C_Biba_high_vs_low_mechanism_effect_GLOBAL_coordinates.csv`
- `${BIBA_PROJECT_ROOT}/results/spatial/result12C_Biba_hotspot_colocalization/tables/Step12C_pixel_like_grid_Biba_hotspot_summary_GLOBAL_coordinates.csv`
- `${BIBA_PROJECT_ROOT}/results/spatial/result12C_Biba_hotspot_colocalization/tables/Step12C_Biba_high_annotation_enrichment_GLOBAL_coordinates.csv`

### Software and execution conditions

External dependencies: `Matrix`, `Seurat`, `data.table`, `dplyr`, `ggplot2`, `patchwork`, `readr`, `scales`, `stringr`, `tidyr`.

Requires processed CosMx objects with global coordinates, matching metadata/polygons and the Step8 target table. Coordinate and cell identifiers must align across files.

Execution can write or replace files at the listed output paths and may reuse existing checkpoints. Supply the documented prepared objects and matching identifiers; do not substitute the aggregate result tables for count matrices. Dependency versions and resource terms are described in the repository environment and software guides.

License: MIT for this listed original code file. Copyright (c) 2026 Shichao Wan. External packages and data retain their own terms.
