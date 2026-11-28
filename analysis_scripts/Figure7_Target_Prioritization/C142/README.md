# C142 — script instructions

Version 1.1.0. Workspace root: `BIBA_PROJECT_ROOT` (defaults to the working directory). Use the [execution guide](../../../docs/RUNNING.md) before running an entry.

## C142 — STRING network prioritization

Script: [run_final_string_ppi_target_lock.py](run_final_string_ppi_target_lock.py) · Manuscript context: Figure 7; Table S8.

Local STRING tables or API responses for the specified 16 candidates, with score-400/700 edges and integrated network evidence.

### Inputs

- `${BIBA_PROJECT_ROOT}/results/_Final_target_convergence/01_evidence_matrix/final_target_evidence_matrix.csv`
- `${BIBA_PROJECT_ROOT}/results/_Final_target_convergence/02_score/final_target_score_table.csv`
- `Local STRING network files or STRING API response for the specified human candidates`

### Outputs and checkpoint locations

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

### Software and execution conditions

External dependencies: `matplotlib`, `networkx`, `numpy`, `pandas`, `requests`.

Requires the existing convergence evidence/score tables and local STRING files or the external STRING API. Keep the original 16 candidates, including PIK3R1. API responses depend on the database version; use the intended retained response for a version-specific comparison.

Execution can write or replace files at the listed output paths and may reuse existing checkpoints. Supply the documented prepared objects and matching identifiers; do not substitute the aggregate result tables for count matrices. Dependency versions and resource terms are described in the repository environment and software guides.

License: MIT for this listed original code file. Copyright (c) 2026 Shichao Wan. External packages and data retain their own terms.
