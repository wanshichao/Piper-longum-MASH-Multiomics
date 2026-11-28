# Software environment records

- [historical/Bulk_GSEA_GSVA_software_versions.csv](historical/Bulk_GSEA_GSVA_software_versions.csv) preserves the recorded bulk-analysis versions: R 4.4.1, edgeR 4.4.2, limma 3.62.2, fgsea 1.32.4, GSVA 2.0.7, msigdbr 7.5.1 and BiocParallel 1.40.0.
- [current/R_sessionInfo_packaging.txt](current/R_sessionInfo_packaging.txt) is the recorded release-preparation R session, not an analysis session. [R_PACKAGE_METADATA.csv](current/R_PACKAGE_METADATA.csv) contains observed installed package versions/license fields from the preparation records; multiple versions reflect different reviewed libraries, not one resolved environment.
- [current/python_version.txt](current/python_version.txt) records the preparation interpreter. [PYTHON_PACKAGE_METADATA.csv](current/PYTHON_PACKAGE_METADATA.csv) and [requirements.observed.txt](current/requirements.observed.txt) describe installed distributions observed on 2026-11-29. They are observational records rather than a tested historical lockfile.
- [DEPENDENCIES.csv](DEPENDENCIES.csv) maps entries to external packages. Database/gene-set resources and license exceptions are described in [third-party notices](../docs/THIRD_PARTY_LICENSES.md).

Monocle3, decoupleR and DoRothEA versions were not recorded in the reviewed installed-library metadata; no version is inferred for them. A02 uses the newer msigdbr argument interface, which should be configured separately from the recorded bulk 7.5.1 environment. Select compatible R/Bioconductor packages for each entry and its prepared object format.

No scientific analysis was executed to produce this packaging release, and these records do not certify complete reproduction. No dependency source trees, R libraries, Python environments or binaries are distributed.
