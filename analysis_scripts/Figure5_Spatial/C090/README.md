# C090 — script instructions

Version 1.1.0. Workspace root: `BIBA_PROJECT_ROOT` (defaults to the working directory). Use the [execution guide](../../../docs/RUNNING.md) before running an entry.

## C090 — CosMx signature mapping

Script: [12B_spatial_Biba_score_mapping.R](12B_spatial_Biba_score_mapping.R) · Manuscript context: Figure 5.

Signature scoring and coordinate matching on public processed CosMx Seurat objects and accompanying metadata/polygons.

### Inputs

- `${BIBA_PROJECT_ROOT}/data/spatial_GSE292268/GSE292268_RAW (public processed Seurat RDS, metadata and polygons)`
- `Prepared Step8 / Result2_Biba_* signature tables (dynamic discovery)`

### Outputs and checkpoint locations

- `Result2_Biba_NASH_disease_state_signature.csv`
- `Result2_Biba_fibrosis_progression_signature.csv`
- `Result2_Biba_liver_bulk_candidate_targets_summary.csv`
- `Step12B_Biba_mechanism_spatial_score_correlations.csv`
- `Step12B_all_spatial_cell_scores.csv`
- `Step12B_coordinate_matching_diagnostic.csv`

### Software and execution conditions

External dependencies: `Matrix`, `Seurat`, `data.table`, `ggplot2`.

Requires public processed GSE292268 Seurat objects, metadata/polygon files and frozen Step8/bulk signatures. Discovery is dynamic and depends on filenames and metadata keys; this entry starts from processed spatial data.

Execution can write or replace files at the listed output paths and may reuse existing checkpoints. Supply the documented prepared objects and matching identifiers; do not substitute the aggregate result tables for count matrices. Dependency versions and resource terms are described in the repository environment and software guides.

License: MIT for this listed original code file. Copyright (c) 2026 Shichao Wan. External packages and data retain their own terms.
