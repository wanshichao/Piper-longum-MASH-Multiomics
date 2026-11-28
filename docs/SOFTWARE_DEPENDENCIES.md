# Software dependencies

Scripts use R and Python with external packages installed separately. [DEPENDENCIES.csv](../environment/DEPENDENCIES.csv) maps packages to entry points; the per-entry README records object and execution prerequisites.

| Analytical area | Principal software |
| --- | --- |
| Pseudobulk / enrichment | edgeR, limma, fgsea, msigdbr, GSVA, BiocParallel |
| Single-nucleus objects / trajectory | Seurat, SeuratObject, Matrix, Monocle3 |
| TF activity | DoRothEA, decoupleR ULM |
| Spatial objects / figures | Seurat, data.table, dplyr, ggplot2, patchwork |
| Bulk networks / annotation | WGCNA, igraph, AnnotationDbi, org.Hs.eg.db |
| Python scoring / ML / STRING | numpy, pandas, scipy, matplotlib, scikit-learn, networkx, requests |
| Virtual perturbation | scTenifoldKnk, scTenifoldNet, Matrix |
| Figure assets | pdftools, magick; P02 separately uses PyMuPDF |

Historical bulk version records and release-preparation observations are separated in [environment/README.md](../environment/README.md). The package observations are not a single tested environment lock. Monocle3/decoupleR/DoRothEA version numbers are left unspecified where no historical or installed record establishes them. A02's newer msigdbr API differs from the bulk historical 7.5.1 record; use entry-specific environments.

P01 can require the external facilities used by pdftools/magick for PDF/image handling. P02 invokes Python and PyMuPDF to combine supplied panels. Exact external-tool versions are not assigned where no record establishes them. C142 may access STRING over the network. R/Bioconductor annotation and gene-set packages can supply further resource dependencies; follow their own installation and use instructions.

The code MIT grant does not relicense dependencies or resource data. See [THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md) and [P02_LICENSE_NOTICE.md](../P02_LICENSE_NOTICE.md).
