# Execution guide

Select the entry in [SCRIPT_CATALOG.md](SCRIPT_CATALOG.md), read its README and prepare its [inputs](INPUT_OUTPUT_MAP.md). Keep the code repository separate from an analysis workspace containing the required project-relative data and result objects. Use a fresh workspace when comparing outputs: existing files can be reused as checkpoints or overwritten by the original entry-point logic.

## Workspace configuration

`BIBA_PROJECT_ROOT` selects the input/output workspace; the default is the current directory. First record your downloaded repository location in PowerShell, from the repository root:

```powershell
$repo = (Get-Location).Path
```

Then change to your prepared analysis workspace and set its root:

```powershell
$env:BIBA_PROJECT_ROOT = (Get-Location).Path.Replace('\', '/')
```

Invoke an entry using the recorded repository location, for example:

```powershell
Rscript --vanilla (Join-Path $repo 'analysis_scripts/Figure3_Trajectory_TF/C035/18D_formal_Monocle3_hepatocyte_pseudotime.R')
python (Join-Path $repo 'analysis_scripts/Figure6_Mechanism_Axis/C116/build_mechanism_axis_lock.py')
```

These are entry-point examples; prepared data and compatible dependencies must already be in place. P02 has separate reuse restrictions in the root license notice.

## Additional variables

| Variable | Entries and purpose |
| --- | --- |
| `SENS_OUT` | A01/A02: existing output directory; use the original workspace-relative sensitivity location expected by A02 |
| `BIBA_R_LIBRARY` | R entries that configure a library: optional R base-library override; default `.Library` |
| `BIBA_R_USER_LIBRARY` | C153–C156: optional user-library override; default first current R library |
| `BIBA_TARGET_ENRICHMENT_DIR` | C116: enrichment/mapping CSV directory; default workspace `data/target_enrichment` |

A01/A02 setup, from the prepared workspace:

```powershell
$env:SENS_OUT = Join-Path $env:BIBA_PROJECT_ROOT 'results/_FINAL_CONTROL_EXCLUSION_SENSITIVITY_V1'
New-Item -ItemType Directory -Path $env:SENS_OUT -Force
```

## Input and execution dependencies

- A01 provides case-only edgeR results read by A02. A02 also reads the original rank tables and uses the newer `msigdbr(db_species, collection)` API. Keep that API requirement distinct from the historical bulk `msigdbr` 7.5.1 record.
- C035 creates the Monocle3 CDS. C069 additionally needs a normalized Seurat object; C072 additionally needs the prepared Step18H TF input plan. Preserve the matching cell identities.
- C090–C092 start from public processed CosMx objects. C092 also needs prepared Step12F niche/grid assignments; C110 needs Step12H clean-state scores. GEO downloads alone do not establish these workspace objects.
- C106/C107 use the 336-gene single-nucleus signature; C109/C110 use the 59-gene spatial signature. Their metric tables and matched sets must agree with the expression objects and score definitions.
- C116 builds a knowledge-guided axis containing curated seeds. A03–A05 and C118 require the appropriate prepared bulk and axis inputs. A05 consumes A04's `formal_analysis_objects.rds` and separately prepared expanded signature scores.
- C140/C142 retain the specified 16-gene candidate range. C142 can access the external STRING API or read retained local network tables; preserve the intended database response for version-specific comparisons.
- C153–C156 require the parent-prepared fixed 2,500-gene integer GRN count matrix. Matrix preparation, balancing and selection must be completed before using these target-specific child entries. Formal outputs and smoke checks have different scopes.
- P01 resolves existing panel assets and tables by filename discovery. Prepare an unambiguous input set. P02 also reads existing PDFs and has the independent license notice.

## Environment and output handling

Read [SOFTWARE_DEPENDENCIES.md](SOFTWARE_DEPENDENCIES.md) and [environment/README.md](../environment/README.md). The environment records are scoped observations, not a tested unified lockfile. Use separate environments where package APIs differ. No execution of scientific entries or complete end-to-end reproduction is asserted by this packaging release.

Scripts may generate sample/patient-level intermediate tables, logs and local paths inside the analysis workspace. Review their data-use conditions before sharing generated files. The upload directory contains only source code, documentation, software metadata and the nine aggregate tables described in the data dictionary.
