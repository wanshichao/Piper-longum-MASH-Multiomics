# ============================================================
# Biba-MASH Project
# Monocle3 Dynamic Gene / Module Deepening
# Publication Version v1
#
# IMPORTANT:
# - Reuse frozen Monocle3 trajectory
# - Do NOT recluster
# - Do NOT learn_graph()
# - Do NOT order_cells()
# - Do NOT change root
# - Current CDS feature universe = 3,172 genes
# ============================================================

rm(list = ls())
gc()

options(stringsAsFactors = FALSE)

# ------------------------------------------------------------
# 0. Packages
# ------------------------------------------------------------

library(monocle3)
library(Seurat)
library(dplyr)
library(ggplot2)
library(Matrix)

set.seed(20260907)

# ------------------------------------------------------------
# 1. Paths
# ------------------------------------------------------------

project_root <- Sys.getenv("BIBA_PROJECT_ROOT", unset=".")

seurat_path <- file.path(
  project_root,
  "results",
  "_ADVANCED_SC_REPAIR_RERUN_V2",
  "00_Normalization_Audit",
  "GSE202379_AllCells_ADVANCED_VALIDATED_NORMALIZED.rds"
)

cds_path <- file.path(
  project_root,
  "results",
  "scRNA",
  "result18D_formal_Monocle3_hepatocyte_pseudotime",
  "rds",
  "Step18D_Monocle3_hepatocyte_cds.rds"
)

outdir <- file.path(
  project_root,
  "results",
  "_ADVANCED_SC_REPAIR_RERUN_V2",
  "02_Pseudotime_Modules"
)

dir.create(
  outdir,
  recursive = TRUE,
  showWarnings = FALSE
)

cat(
  "\n=====================================================\n",
  "MONOCLE3 DYNAMIC MODULE ANALYSIS\n",
  "=====================================================\n"
)

# ------------------------------------------------------------
# 2. Load frozen objects
# ------------------------------------------------------------

cat("\nLoading Seurat object...\n")
obj <- readRDS(seurat_path)

cat("Loading frozen Monocle3 CDS...\n")
cds <- readRDS(cds_path)

cat("\nSeurat:", nrow(obj), "features x",
    ncol(obj), "cells\n")

cat(
  "CDS:",
  nrow(cds),
  "features x",
  ncol(cds),
  "cells\n"
)

# ------------------------------------------------------------
# 3. Input lock / barcode validation
# ------------------------------------------------------------

common_cells <- base::intersect(
  colnames(cds),
  colnames(obj)
)

match_fraction <- length(common_cells) / ncol(cds)

cat(
  "\nCDS -> Seurat barcode match:",
  length(common_cells),
  "/",
  ncol(cds),
  "=",
  round(match_fraction, 4),
  "\n"
)

if (match_fraction != 1) {
  stop(
    "Barcode match is not 100%. STOP before analysis."
  )
}

# ------------------------------------------------------------
# 4. Frozen pseudotime audit
# ------------------------------------------------------------

pt <- pseudotime(cds)

if (any(!is.finite(pt))) {
  warning(
    "Some cells have non-finite pseudotime. They will be excluded from visualization."
  )
}

cat("\nFrozen pseudotime:\n")
print(summary(pt))

# Save pseudotime before any analysis
pt_df <- data.frame(
  cell = names(pt),
  pseudotime = as.numeric(pt)
)

write.csv(
  pt_df,
  file.path(
    outdir,
    "frozen_pseudotime_cells.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 5. Map Seurat metadata into CDS
# ------------------------------------------------------------

metadata_cols <- c(
  "Patient.ID",
  "Disease.status",
  "Fibrosis.score..F0.4.",
  "cell.annotation",
  "clean_state",
  "clean_major_type"
)

metadata_cols <- metadata_cols[
  metadata_cols %in%
    colnames(obj@meta.data)
]

md <- obj@meta.data[
  colnames(cds),
  metadata_cols,
  drop = FALSE
]

for (x in metadata_cols) {
  colData(cds)[[x]] <- md[[x]]
}

# ------------------------------------------------------------
# 6. Gene identifier audit
# ------------------------------------------------------------

rd <- as.data.frame(rowData(cds))

if (
  "gene_short_name" %in% colnames(rd)
) {
  
  gene_symbol <- as.character(
    rd$gene_short_name
  )
  
} else {
  
  gene_symbol <- rownames(cds)
  
}

gene_symbol[
  is.na(gene_symbol) |
    gene_symbol == ""
] <- rownames(cds)[
  is.na(gene_symbol) |
    gene_symbol == ""
]

gene_map <- data.frame(
  gene_id = rownames(cds),
  gene_symbol = gene_symbol,
  stringsAsFactors = FALSE
)

write.csv(
  gene_map,
  file.path(
    outdir,
    "CDS_gene_identifier_map.csv"
  ),
  row.names = FALSE
)

cat(
  "\nCurrent trajectory feature universe:",
  nrow(cds),
  "genes\n"
)

cat(
  "NOTE: This is a RESTRICTED_TRAJECTORY_FEATURE_UNIVERSE.\n"
)

# ------------------------------------------------------------
# 7. Native Monocle3 graph_test
# ------------------------------------------------------------

n_cores <- max(
  1,
  min(
    4,
    parallel::detectCores() - 1
  )
)

cat(
  "\nRunning graph_test on",
  nrow(cds),
  "genes using",
  n_cores,
  "cores...\n"
)

graph_res <- graph_test(
  cds,
  neighbor_graph = "principal_graph",
  cores = n_cores
)

graph_res <- as.data.frame(graph_res)

graph_res$gene_id <- rownames(graph_res)

graph_res$gene_symbol <-
  gene_map$gene_symbol[
    match(
      graph_res$gene_id,
      gene_map$gene_id
    )
  ]

graph_res <- graph_res %>%
  dplyr::select(
    gene_id,
    gene_symbol,
    everything()
  ) %>%
  dplyr::arrange(
    q_value,
    dplyr::desc(morans_I)
  )

write.csv(
  graph_res,
  file.path(
    outdir,
    "pseudotime_graph_test_native.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 8. Significant dynamic genes
# ------------------------------------------------------------

sig_dynamic <- graph_res %>%
  dplyr::filter(
    !is.na(q_value),
    q_value < 0.05,
    !is.na(morans_I),
    morans_I > 0
  )

write.csv(
  sig_dynamic,
  file.path(
    outdir,
    "pseudotime_dynamic_genes_FDR005.csv"
  ),
  row.names = FALSE
)

cat(
  "\nFDR < 0.05 + Moran's I > 0 dynamic genes:",
  nrow(sig_dynamic),
  "\n"
)

# ------------------------------------------------------------
# 9. Basic graph_test summary plot
# ------------------------------------------------------------

graph_plot_df <- graph_res %>%
  dplyr::mutate(
    neglog10FDR =
      -log10(
        pmax(q_value, 1e-300)
      ),
    significant =
      q_value < 0.05 &
      morans_I > 0
  )

p_graph <- ggplot(
  graph_plot_df,
  aes(
    x = morans_I,
    y = neglog10FDR
  )
) +
  geom_point(
    aes(
      alpha = significant
    ),
    size = 1.2
  ) +
  scale_alpha_manual(
    values = c(
      `FALSE` = 0.25,
      `TRUE` = 0.85
    ),
    guide = "none"
  ) +
  labs(
    x = "Moran's I",
    y = "-log10(BH FDR)",
    title = "Trajectory-associated genes",
    subtitle = paste0(
      "Monocle3 principal-graph test; ",
      nrow(sig_dynamic),
      " genes at FDR < 0.05"
    )
  ) +
  theme_classic(base_size = 12)

ggsave(
  file.path(
    outdir,
    "Pseudotime_Module_A_graph_test_summary.pdf"
  ),
  p_graph,
  width = 6.5,
  height = 5.5
)

ggsave(
  file.path(
    outdir,
    "Pseudotime_Module_A_graph_test_summary.png"
  ),
  p_graph,
  width = 6.5,
  height = 5.5,
  dpi = 400
)

# ------------------------------------------------------------
# 10. Stop gracefully if insufficient dynamic genes
# ------------------------------------------------------------

if (nrow(sig_dynamic) < 20) {
  
  report <- c(
    "MONOCLE3 DYNAMIC MODULE REPORT",
    "",
    paste(
      "Trajectory feature universe:",
      nrow(cds)
    ),
    paste(
      "FDR-significant positive Moran genes:",
      nrow(sig_dynamic)
    ),
    "",
    "Fewer than 20 significant dynamic genes were detected.",
    "Gene-module inference was not forced.",
    "No dynamic-module biological claim should be made."
  )
  
  writeLines(
    report,
    file.path(
      outdir,
      "MONOCLE3_DYNAMIC_MODULE_REPORT.txt"
    )
  )
  
  stop(
    "Fewer than 20 dynamic genes. Module inference stopped safely."
  )
}

# ------------------------------------------------------------
# 11. Native Monocle3 gene modules
# Fixed resolution BEFORE inspecting biological enrichment
# ------------------------------------------------------------

module_resolution <- 1e-2

cat(
  "\nRunning find_gene_modules()...\n",
  "Locked resolution:",
  module_resolution,
  "\n"
)

sig_ids <- sig_dynamic$gene_id

gene_modules <- find_gene_modules(
  cds[sig_ids, ],
  resolution = module_resolution,
  random_seed = 20260907,
  cores = n_cores,
  verbose = TRUE
)

gene_modules <- as.data.frame(
  gene_modules
)

# Usually gene_modules contains:
# id / module

if (!"id" %in% colnames(gene_modules)) {
  gene_modules$id <- rownames(gene_modules)
}

gene_modules$gene_symbol <-
  gene_map$gene_symbol[
    match(
      gene_modules$id,
      gene_map$gene_id
    )
  ]

gene_modules$morans_I <-
  graph_res$morans_I[
    match(
      gene_modules$id,
      graph_res$gene_id
    )
  ]

gene_modules$q_value <-
  graph_res$q_value[
    match(
      gene_modules$id,
      graph_res$gene_id
    )
  ]

write.csv(
  gene_modules,
  file.path(
    outdir,
    "pseudotime_gene_modules_native.csv"
  ),
  row.names = FALSE
)

module_size <- gene_modules %>%
  count(
    module,
    name = "n_genes"
  ) %>%
  arrange(
    desc(n_genes)
  )

write.csv(
  module_size,
  file.path(
    outdir,
    "pseudotime_module_sizes.csv"
  ),
  row.names = FALSE
)

cat(
  "\nNumber of native dynamic modules:",
  nrow(module_size),
  "\n"
)

print(module_size)

# ------------------------------------------------------------
# 12. Obtain normalized RNA expression for visualization
# ------------------------------------------------------------

rna_data <- LayerData(
  obj,
  assay = "RNA",
  layer = "data"
)

pt_valid <- pt[
  is.finite(pt)
]

ordered_cells <- names(
  sort(pt_valid)
)

# Ensure all cells exist
ordered_cells <- base::intersect(
  ordered_cells,
  colnames(rna_data)
)

# ------------------------------------------------------------
# 13. Create 30 equal-cell pseudotime bins
# VISUALIZATION ONLY
# This is NOT patient-aware inferential analysis
# ------------------------------------------------------------

pt_ord <- pt[
  ordered_cells
]

n_bins <- 30

rank_fraction <- rank(
  pt_ord,
  ties.method = "average"
) / length(pt_ord)

vis_bin <- cut(
  rank_fraction,
  breaks = seq(
    0,
    1,
    length.out = n_bins + 1
  ),
  include.lowest = TRUE,
  labels = FALSE
)

cell_bin_df <- data.frame(
  cell = ordered_cells,
  pseudotime = as.numeric(pt_ord),
  vis_bin = vis_bin
)

write.csv(
  cell_bin_df,
  file.path(
    outdir,
    "pseudotime_visualization_bins.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 14. Select dynamic genes present in RNA matrix
# ------------------------------------------------------------

dynamic_symbols <- unique(
  gene_modules$gene_symbol
)

dynamic_symbols <- dynamic_symbols[
  dynamic_symbols %in%
    rownames(rna_data)
]

cat(
  "\nDynamic genes available in RNA data:",
  length(dynamic_symbols),
  "\n"
)

expr_dynamic <- rna_data[
  dynamic_symbols,
  ordered_cells,
  drop = FALSE
]

# ------------------------------------------------------------
# 15. Aggregate gene expression by pseudotime bin
# ------------------------------------------------------------

bin_levels <- sort(
  unique(vis_bin)
)

bin_expr <- sapply(
  bin_levels,
  function(b) {
    
    cells_b <- ordered_cells[
      vis_bin == b
    ]
    
    Matrix::rowMeans(
      expr_dynamic[
        ,
        cells_b,
        drop = FALSE
      ]
    )
  }
)

colnames(bin_expr) <-
  paste0(
    "PT",
    sprintf(
      "%02d",
      bin_levels
    )
  )

# row-wise Z score
gene_z <- t(
  scale(
    t(
      as.matrix(
        bin_expr
      )
    )
  )
)

gene_z[
  !is.finite(gene_z)
] <- 0

# ------------------------------------------------------------
# 16. Map module labels to gene symbols
# ------------------------------------------------------------

symbol_module <- gene_modules %>%
  dplyr::filter(
    gene_symbol %in%
      rownames(gene_z)
  ) %>%
  dplyr::select(
    gene_symbol,
    module,
    morans_I
  ) %>%
  distinct(
    gene_symbol,
    .keep_all = TRUE
  )

# ------------------------------------------------------------
# 17. Module-level temporal score matrix
# ------------------------------------------------------------

module_ids <- sort(
  unique(
    symbol_module$module
  )
)

module_bin_z <- lapply(
  module_ids,
  function(m) {
    
    genes_m <-
      symbol_module$gene_symbol[
        symbol_module$module == m
      ]
    
    genes_m <- base::intersect(
      genes_m,
      rownames(gene_z)
    )
    
    if (length(genes_m) == 1) {
      out <- gene_z[
        genes_m,
        ,
        drop = TRUE
      ]
    } else {
      out <- colMeans(
        gene_z[
          genes_m,
          ,
          drop = FALSE
        ]
      )
    }
    
    data.frame(
      module = m,
      bin = seq_along(out),
      score = as.numeric(out),
      n_genes = length(genes_m)
    )
  }
)

module_trend_df <- bind_rows(
  module_bin_z
)

write.csv(
  module_trend_df,
  file.path(
    outdir,
    "pseudotime_module_temporal_scores.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 18. Module trend figure
# ------------------------------------------------------------

p_trend <- ggplot(
  module_trend_df,
  aes(
    x = bin,
    y = score,
    group = factor(module)
  )
) +
  geom_line(
    linewidth = 0.8
  ) +
  facet_wrap(
    ~ module,
    scales = "free_y"
  ) +
  labs(
    x = "Pseudotime progression (30 equal-cell visualization bins)",
    y = "Mean within-gene standardized expression",
    title = "Dynamic gene-module trajectories",
    subtitle = "Frozen Monocle3 trajectory; descriptive visualization"
  ) +
  theme_classic(
    base_size = 11
  )

ggsave(
  file.path(
    outdir,
    "Pseudotime_Module_B_module_trends.pdf"
  ),
  p_trend,
  width = 11,
  height = max(
    6,
    ceiling(
      length(module_ids) / 3
    ) * 2.4
  ),
  limitsize = FALSE
)

ggsave(
  file.path(
    outdir,
    "Pseudotime_Module_B_module_trends.png"
  ),
  p_trend,
  width = 11,
  height = max(
    6,
    ceiling(
      length(module_ids) / 3
    ) * 2.4
  ),
  dpi = 350,
  limitsize = FALSE
)

# ------------------------------------------------------------
# 19. Module-level heatmap
# ------------------------------------------------------------

module_heat <- do.call(
  rbind,
  lapply(
    module_ids,
    function(m) {
      
      temp <- module_trend_df[
        module_trend_df$module == m,
      ]
      
      temp <- temp[
        order(temp$bin),
      ]
      
      temp$score
    }
  )
)

rownames(module_heat) <-
  paste0(
    "Module ",
    module_ids
  )

colnames(module_heat) <-
  paste0(
    "PT",
    sprintf(
      "%02d",
      seq_len(n_bins)
    )
  )

if (
  requireNamespace(
    "pheatmap",
    quietly = TRUE
  )
) {
  
  pdf(
    file.path(
      outdir,
      "Pseudotime_Module_C_module_score_heatmap.pdf"
    ),
    width = 10,
    height = max(
      5,
      length(module_ids) * 0.35
    )
  )
  
  pheatmap::pheatmap(
    module_heat,
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    border_color = NA,
    fontsize_row = 9,
    fontsize_col = 7,
    main = "Dynamic modules across frozen pseudotime"
  )
  
  dev.off()
}

# ------------------------------------------------------------
# 20. Representative dynamic-gene heatmap
# Top genes per module by Moran's I
# ------------------------------------------------------------

top_per_module <- 20

representative_genes <-
  symbol_module %>%
  group_by(
    module
  ) %>%
  arrange(
    desc(morans_I),
    .by_group = TRUE
  ) %>%
  slice_head(
    n = top_per_module
  ) %>%
  ungroup()

rep_symbols <- representative_genes$gene_symbol

rep_z <- gene_z[
  rep_symbols,
  ,
  drop = FALSE
]

# order modules then peak position
peak_bin <- apply(
  rep_z,
  1,
  which.max
)

row_info <- representative_genes %>%
  mutate(
    peak_bin =
      peak_bin[
        match(
          gene_symbol,
          names(peak_bin)
        )
      ]
  ) %>%
  arrange(
    module,
    peak_bin
  )

rep_z <- rep_z[
  row_info$gene_symbol,
  ,
  drop = FALSE
]

annotation_row <- data.frame(
  Module = factor(
    row_info$module
  )
)

rownames(annotation_row) <-
  row_info$gene_symbol

if (
  requireNamespace(
    "pheatmap",
    quietly = TRUE
  )
) {
  
  pdf(
    file.path(
      outdir,
      "Pseudotime_Module_D_dynamic_gene_heatmap.pdf"
    ),
    width = 10,
    height = max(
      8,
      nrow(rep_z) * 0.11
    )
  )
  
  pheatmap::pheatmap(
    rep_z,
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    show_rownames = TRUE,
    border_color = NA,
    fontsize_row = 5,
    fontsize_col = 7,
    annotation_row = annotation_row,
    main = "Representative trajectory-associated genes"
  )
  
  dev.off()
}

# ------------------------------------------------------------
# 21. Functional enrichment
# GO BP + Hallmark + Reactome
# Background = tested CDS feature universe
# ------------------------------------------------------------

enrichment_list <- list()

universe_symbols <-
  unique(
    gene_map$gene_symbol
  )

universe_symbols <-
  universe_symbols[
    !is.na(universe_symbols) &
      universe_symbols != ""
  ]

if (
  requireNamespace(
    "clusterProfiler",
    quietly = TRUE
  ) &&
  requireNamespace(
    "org.Hs.eg.db",
    quietly = TRUE
  )
) {
  
  cat("\nRunning GO BP enrichment...\n")
  
  for (m in module_ids) {
    
    genes_m <-
      symbol_module$gene_symbol[
        symbol_module$module == m
      ]
    
    genes_m <- unique(
      genes_m
    )
    
    if (length(genes_m) < 5) next
    
    ego <- tryCatch(
      clusterProfiler::enrichGO(
        gene = genes_m,
        universe = universe_symbols,
        OrgDb = org.Hs.eg.db::org.Hs.eg.db,
        keyType = "SYMBOL",
        ont = "BP",
        pAdjustMethod = "BH",
        pvalueCutoff = 1,
        qvalueCutoff = 1,
        readable = FALSE
      ),
      error = function(e) NULL
    )
    
    if (!is.null(ego)) {
      
      temp <- as.data.frame(
        ego
      )
      
      if (nrow(temp) > 0) {
        
        temp$module <- m
        temp$database <- "GO_BP"
        
        enrichment_list[[
          length(enrichment_list) + 1
        ]] <- temp
      }
    }
  }
}

# ------------------------------------------------------------
# Hallmark / Reactome using MSigDB
# ------------------------------------------------------------

if (
  requireNamespace(
    "msigdbr",
    quietly = TRUE
  ) &&
  requireNamespace(
    "clusterProfiler",
    quietly = TRUE
  )
) {
  
  cat("\nLoading MSigDB Hallmark...\n")
  
  hallmark <- tryCatch(
    msigdbr::msigdbr(
      species = "Homo sapiens",
      collection = "H"
    ),
    error = function(e) {
      msigdbr::msigdbr(
        species = "Homo sapiens",
        category = "H"
      )
    }
  )
  
  h_term_col <-
    if (
      "gs_name" %in%
      colnames(hallmark)
    ) {
      "gs_name"
    } else {
      stop(
        "Unable to find gs_name in Hallmark table."
      )
    }
  
  hallmark_t2g <- hallmark %>%
    dplyr::select(
      all_of(h_term_col),
      gene_symbol
    ) %>%
    distinct()
  
  colnames(hallmark_t2g) <-
    c(
      "term",
      "gene"
    )
  
  # Reactome
  cat("\nLoading MSigDB Reactome...\n")
  
  reactome <- tryCatch(
    msigdbr::msigdbr(
      species = "Homo sapiens",
      collection = "C2",
      subcollection = "CP:REACTOME"
    ),
    error = function(e) {
      
      msigdbr::msigdbr(
        species = "Homo sapiens",
        category = "C2",
        subcategory = "CP:REACTOME"
      )
    }
  )
  
  reactome_t2g <- reactome %>%
    dplyr::select(
      gs_name,
      gene_symbol
    ) %>%
    distinct()
  
  colnames(reactome_t2g) <-
    c(
      "term",
      "gene"
    )
  
  for (m in module_ids) {
    
    genes_m <-
      unique(
        symbol_module$gene_symbol[
          symbol_module$module == m
        ]
      )
    
    if (length(genes_m) < 5) next
    
    # Hallmark
    eh <- tryCatch(
      clusterProfiler::enricher(
        gene = genes_m,
        universe = universe_symbols,
        TERM2GENE = hallmark_t2g,
        pAdjustMethod = "BH",
        pvalueCutoff = 1,
        qvalueCutoff = 1
      ),
      error = function(e) NULL
    )
    
    if (!is.null(eh)) {
      
      temp <- as.data.frame(
        eh
      )
      
      if (nrow(temp) > 0) {
        temp$module <- m
        temp$database <- "Hallmark"
        
        enrichment_list[[
          length(enrichment_list) + 1
        ]] <- temp
      }
    }
    
    # Reactome
    er <- tryCatch(
      clusterProfiler::enricher(
        gene = genes_m,
        universe = universe_symbols,
        TERM2GENE = reactome_t2g,
        pAdjustMethod = "BH",
        pvalueCutoff = 1,
        qvalueCutoff = 1
      ),
      error = function(e) NULL
    )
    
    if (!is.null(er)) {
      
      temp <- as.data.frame(
        er
      )
      
      if (nrow(temp) > 0) {
        temp$module <- m
        temp$database <- "Reactome"
        
        enrichment_list[[
          length(enrichment_list) + 1
        ]] <- temp
      }
    }
  }
}

# ------------------------------------------------------------
# 22. Save enrichment
# ------------------------------------------------------------

if (length(enrichment_list) > 0) {
  
  enrichment_df <- bind_rows(
    enrichment_list
  )
  
  write.csv(
    enrichment_df,
    file.path(
      outdir,
      "pseudotime_module_enrichment_native.csv"
    ),
    row.names = FALSE
  )
  
  top_enrich <- enrichment_df %>%
    dplyr::filter(
      !is.na(p.adjust),
      p.adjust < 0.05
    ) %>%
    group_by(
      module,
      database
    ) %>%
    arrange(
      p.adjust,
      .by_group = TRUE
    ) %>%
    slice_head(
      n = 5
    ) %>%
    ungroup()
  
  write.csv(
    top_enrich,
    file.path(
      outdir,
      "pseudotime_module_top_enrichment_FDR005.csv"
    ),
    row.names = FALSE
  )
  
  if (nrow(top_enrich) > 0) {
    
    plot_enrich <-
      top_enrich %>%
      mutate(
        logFDR =
          -log10(
            pmax(
              p.adjust,
              1e-300
            )
          ),
        module_label =
          paste0(
            "Module ",
            module
          )
      )
    
    p_enrich <- ggplot(
      plot_enrich,
      aes(
        x = logFDR,
        y = reorder(
          Description,
          logFDR
        )
      )
    ) +
      geom_point(
        aes(
          size = Count
        )
      ) +
      facet_grid(
        module_label ~ database,
        scales = "free_y",
        space = "free_y"
      ) +
      labs(
        x = "-log10(BH FDR)",
        y = NULL,
        size = "Gene count",
        title = "Functional annotation of dynamic pseudotime modules"
      ) +
      theme_bw(
        base_size = 10
      )
    
    ggsave(
      file.path(
        outdir,
        "Pseudotime_Module_E_module_enrichment.pdf"
      ),
      p_enrich,
      width = 13,
      height = max(
        7,
        length(
          unique(
            plot_enrich$module
          )
        ) * 2
      ),
      limitsize = FALSE
    )
  }
  
} else {
  
  enrichment_df <- data.frame()
  
  write.csv(
    enrichment_df,
    file.path(
      outdir,
      "pseudotime_module_enrichment_native.csv"
    ),
    row.names = FALSE
  )
}

# ------------------------------------------------------------
# 23. Final Tier1 / AHR descriptive pseudotime curves
# IMPORTANT:
# Descriptive only.
# Patient-aware negative results remain primary statistical boundary.
# ------------------------------------------------------------

final_targets <- c(
  "NR3C1",
  "MAPK14",
  "ROCK2",
  "ALDH1A1",
  "AHR"
)

targets_present <- base::intersect(
  final_targets,
  rownames(rna_data)
)

target_expr <- rna_data[
  targets_present,
  ordered_cells,
  drop = FALSE
]

target_bin <- lapply(
  targets_present,
  function(g) {
    
    vals <- as.numeric(
      target_expr[
        g,
        ,
        drop = TRUE
      ]
    )
    
    data.frame(
      gene = g,
      pseudotime = as.numeric(pt_ord),
      bin = vis_bin,
      expression = vals
    ) %>%
      group_by(
        gene,
        bin
      ) %>%
      summarise(
        mean_expression =
          mean(expression),
        .groups = "drop"
      )
  }
)

target_bin_df <- bind_rows(
  target_bin
)

write.csv(
  target_bin_df,
  file.path(
    outdir,
    "final_target_pseudotime_descriptive_bins.csv"
  ),
  row.names = FALSE
)

p_target <- ggplot(
  target_bin_df,
  aes(
    x = bin,
    y = mean_expression
  )
) +
  geom_line(
    linewidth = 0.9
  ) +
  facet_wrap(
    ~ gene,
    scales = "free_y",
    ncol = 3
  ) +
  labs(
    x = "Pseudotime progression",
    y = "Mean normalized RNA expression",
    title = "Final target expression across frozen pseudotime",
    subtitle = paste0(
      "Descriptive visualization only; ",
      "patient-aware associations were not FDR significant"
    )
  ) +
  theme_classic(
    base_size = 11
  )

ggsave(
  file.path(
    outdir,
    "Pseudotime_Module_F_final_target_curves.pdf"
  ),
  p_target,
  width = 9,
  height = 6.5
)

ggsave(
  file.path(
    outdir,
    "Pseudotime_Module_F_final_target_curves.png"
  ),
  p_target,
  width = 9,
  height = 6.5,
  dpi = 400
)

# ------------------------------------------------------------
# 24. Final summary report
# ------------------------------------------------------------

n_modules <- length(
  unique(
    gene_modules$module
  )
)

n_enrich_sig <- 0

if (
  exists("enrichment_df") &&
  nrow(enrichment_df) > 0 &&
  "p.adjust" %in%
  colnames(enrichment_df)
) {
  
  n_enrich_sig <-
    sum(
      enrichment_df$p.adjust < 0.05,
      na.rm = TRUE
    )
}

report <- c(
  "MONOCLE3 DYNAMIC MODULE ANALYSIS REPORT",
  "========================================",
  "",
  paste0(
    "Seurat cells: ",
    ncol(obj)
  ),
  paste0(
    "CDS cells: ",
    ncol(cds)
  ),
  paste0(
    "CDS genes tested: ",
    nrow(cds)
  ),
  paste0(
    "Barcode matching fraction: ",
    match_fraction
  ),
  "",
  "Trajectory status: FROZEN / REUSED",
  "Root status: NOT CHANGED",
  "Graph status: NOT RELEARNED",
  "",
  paste0(
    "Dynamic genes q<0.05 and Moran I>0: ",
    nrow(sig_dynamic)
  ),
  paste0(
    "Native gene modules: ",
    n_modules
  ),
  paste0(
    "FDR-significant enrichment rows: ",
    n_enrich_sig
  ),
  "",
  "Feature-universe warning:",
  paste0(
    "graph_test was restricted to the ",
    nrow(cds),
    " genes retained in the frozen Monocle3 CDS."
  ),
  "This must not be described as whole-transcriptome graph testing.",
  "",
  "Statistical boundary:",
  "Patient-aware pseudotime analyses from the prior audit remain non-significant after BH correction.",
  "The present dynamic module analysis must not be used to overwrite that result.",
  "",
  "Next decision:",
  "Review dynamic modules, enrichment and heatmaps before deciding whether any panel belongs in the main Figure 2."
)

writeLines(
  report,
  file.path(
    outdir,
    "MONOCLE3_DYNAMIC_MODULE_REPORT.txt"
  )
)

cat(
  "\n=====================================================\n",
  "MONOCLE3 ANALYSIS COMPLETED\n",
  "=====================================================\n"
)

cat(
  "\nDynamic genes:",
  nrow(sig_dynamic),
  "\n"
)

cat(
  "Dynamic modules:",
  n_modules,
  "\n"
)

cat(
  "Significant enrichment rows:",
  n_enrich_sig,
  "\n"
)

cat(
  "\nOutput directory:\n",
  outdir,
  "\n"
)