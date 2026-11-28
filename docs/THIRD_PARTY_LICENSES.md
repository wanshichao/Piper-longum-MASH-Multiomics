# Third-party software and resource notices

Project MIT authorization is limited to the 24 listed original code files. External software imports and API calls do not convert those dependencies or their data to MIT. Package source, library directories, executable binaries and complete databases are not included. The script dependency table is [environment/DEPENDENCIES.csv](../environment/DEPENDENCIES.csv); installed package license metadata are recorded separately from historical runtime versions.

## P02 and PyMuPDF

P02, including its embedded Python, is excluded from MIT and has no current reuse grant; read [P02_LICENSE_NOTICE.md](../P02_LICENSE_NOTICE.md). The observed external PyMuPDF distribution is 1.27.2.3. PyMuPDF offers AGPL-3.0 or an Artifex commercial license: [official licensing information](https://pymupdf.readthedocs.io/en/latest/about.html), [1.27.2.3 COPYING](https://github.com/pymupdf/PyMuPDF/blob/1.27.2.3/COPYING). No PyMuPDF source or binary is bundled. No AGPL-compliance or combined-license approval for P02 is asserted.

## R and Python packages

Observed installed metadata identify **cowplot and pheatmap as GPL-2**, without adding an “or later” clause. Other recorded terms include GPL (>= 2) for edgeR, limma, WGCNA and scTenifold packages; GPL-2 | GPL-3 for BiocParallel; Artistic-2.0 for annotation/enrichment packages; and package-specific MIT/MPL/BSD terms. The exact license fields, versions and attached-license-file references in the environment tables should be read together with the installed distributions. Do not replace any dependency's terms with project MIT.

Principal upstream references: [cowplot](https://cran.r-project.org/package=cowplot), [pheatmap](https://cran.r-project.org/package=pheatmap), [Monocle3 DESCRIPTION](https://github.com/cole-trapnell-lab/monocle3/blob/master/DESCRIPTION), [decoupleR](https://bioconductor.org/packages/decoupleR/), [DoRothEA](https://bioconductor.org/packages/dorothea/), [scTenifoldKnk](https://cran.r-project.org/package=scTenifoldKnk) and [scTenifoldNet](https://cran.r-project.org/package=scTenifoldNet). Upstream terms and attached LICENSE/LICENCE files apply independently. Current upstream releases are not substituted for recorded analysis versions. This repository does not assert a blanket licensing approval for every combined work, platform binary or transitive dependency.

## Databases, gene sets and study data

GEO study records, MSigDB/Hallmark, KEGG, Reactome, STRING, DoRothEA regulatory resources, disease-enrichment tables and org.Hs.eg.db annotations retain their source terms and attribution requirements. Resource terms may depend on the version and route of access. Consult [GEO](https://www.ncbi.nlm.nih.gov/geo/), [MSigDB terms](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp), [KEGG legal information](https://www.kegg.jp/kegg/legal.html), [Reactome licensing](https://reactome.org/license) and [STRING access](https://string-db.org/cgi/access). Database/gene-set data and the nine bundled aggregate tables are outside the project code MIT grant.

Static review of the retained scripts did not identify an embedded third-party implementation requiring inclusion of a third-party source tree. This observation is not an exhaustive authorship or combined-license certification. All third-party rights and conditions remain effective.
