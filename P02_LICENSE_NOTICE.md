# P02 license notice

Version 1.1.0 | Copyright (c) 2026 Shichao Wan

**P02 is excluded from the project MIT license.** This exception applies to the entire file, including its R wrapper and embedded Python PDF-composition code:

`analysis_scripts/10_Figure_Generation/Figure8_TARGET_DOCKING_6PANEL_MAIN.R`

The file is retained with the author's authorization as part of the manuscript code record. No permission is currently granted to reuse, modify or redistribute the project-original contributions in P02. All such rights are reserved by Shichao Wan. Contact the copyright holder for permission before reuse. The MIT grant for the 24 files listed in [MIT_LICENSED_FILES.csv](docs/MIT_LICENSED_FILES.csv) does not extend to P02.

P02 calls the externally installed PyMuPDF package from Python to compose existing PDF panels. PyMuPDF is offered under AGPL-3.0 or a commercial license; see the [official licensing information](https://pymupdf.readthedocs.io/en/latest/about.html) and [version 1.27.2.3 COPYING](https://github.com/pymupdf/PyMuPDF/blob/1.27.2.3/COPYING). No PyMuPDF package source, library or binary is included. PyMuPDF and other third-party components retain their own terms; this notice does not remove or restrict rights independently granted by those components' licenses.

This release makes no claim that P02 has received an AGPL-compliance or combined-license approval. See [third-party notices](docs/THIRD_PARTY_LICENSES.md) for dependency terms. P02 combines supplied ML/STRING and docking panels for the current Figure 7; its historical filename uses Figure8.
