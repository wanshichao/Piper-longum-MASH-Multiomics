# A01 / A02 — script instructions

Version 1.1.0. Workspace root: `BIBA_PROJECT_ROOT` (defaults to the working directory). Use the [execution guide](../../docs/RUNNING.md) before running an entry.

## A01 — Pseudobulk differential expression and sensitivity

Script: [run_fig2_case_sensitivity.R](run_fig2_case_sensitivity.R) · Manuscript context: Figure 2.

edgeR comparisons and patient-level fraction sensitivity from prepared GSE202379 counts and clinical mappings.

### Inputs

- `results/_FOUR_GEO_CLINICAL_AUDIT_FINAL/04_GSE202379_PATIENT_SAMPLE_CROSSWALK.csv`
- `results/_Figure2_core_hepatocyte_formal_v3/02_pseudobulk/core_primary_metadata_cell50.csv`
- `results/_Figure2_core_hepatocyte_formal_v3/02_pseudobulk/core_primary_raw_counts_cell50.rds`
- `results/_Figure2_core_hepatocyte_formal_v3/04_edgeR/core_fibrosis_ordinal_edgeR.csv`
- `results/_Figure2_core_identity_plasticity_audit_v4/05_patient_level_fractions/patient_category_fractions_A_B.csv`
- `results/_Figure2_core_identity_plasticity_audit_v4/05_patient_level_fractions/patient_fraction_fibrosis_trend_statistics.csv`
- `results/_Figure2_hepatocyte_state_deepening_v1/02_patient_state_abundance/patient_state_fractions.csv`
- `results/_Figure2_hepatocyte_state_deepening_v1/03_patient_state_pseudobulk/pseudobulk_sample_metadata.csv`
- `results/_Figure2_hepatocyte_state_deepening_v1/04_patient_level_scores/patient_state_signature_scores.csv`

### Outputs and checkpoint locations

- `SENS_OUT/03_GSE202379_PATIENT_INPUT_AUDIT.csv; 09_FIGURE2_CORE_DEG_SENSITIVITY.csv; 10_FIGURE2_ordinal_TRUE_edgeR.csv; 10_FIGURE2_binary_TRUE_edgeR.csv; 11_FIGURE2_PATIENT_FRACTION_SENSITIVITY.csv`

### Software and execution conditions

External dependencies: `edgeR`.

Requires frozen pseudobulk counts, patient/sample crosswalks and clinical covariates. Set SENS_OUT to an existing writable directory. The script retains its prepared-input comparisons and sensitivity branches.

Execution can write or replace files at the listed output paths and may reuse existing checkpoints. Supply the documented prepared objects and matching identifiers; do not substitute the aggregate result tables for count matrices. Dependency versions and resource terms are described in the repository environment and software guides.

License: MIT for this listed original code file. Copyright (c) 2026 Shichao Wan. External packages and data retain their own terms.

## A02 — Pseudobulk Hallmark enrichment

Script: [run_fig2_gsea_sensitivity.R](run_fig2_gsea_sensitivity.R) · Manuscript context: Figure 2.

Hallmark fgsea using the prepared original and case-only edgeR rank tables.

### Inputs

- `results/_FINAL_CONTROL_EXCLUSION_SENSITIVITY_V1/10_FIGURE2_ordinal_TRUE_edgeR.csv`
- `results/_Figure2_core_hepatocyte_formal_v3/04_edgeR/core_fibrosis_ordinal_edgeR.csv`

### Outputs and checkpoint locations

- `SENS_OUT/16_FIGURE2_HALLMARK_GSEA_SENSITIVITY.csv`

### Software and execution conditions

External dependencies: `BiocParallel`, `fgsea`, `msigdbr`.

Requires both original and A01 case-only edgeR rank tables. Keep SENS_OUT at the relative location expected by the script. This entry uses msigdbr(db_species, collection); the bulk historical msigdbr 7.5.1 environment uses a different API.

Execution can write or replace files at the listed output paths and may reuse existing checkpoints. Supply the documented prepared objects and matching identifiers; do not substitute the aggregate result tables for count matrices. Dependency versions and resource terms are described in the repository environment and software guides.

License: MIT for this listed original code file. Copyright (c) 2026 Shichao Wan. External packages and data retain their own terms.
