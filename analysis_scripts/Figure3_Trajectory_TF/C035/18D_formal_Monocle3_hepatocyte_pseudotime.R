suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(readr)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(tibble)
  library(ggplot2)
  library(scales)
})

if (!requireNamespace("monocle3", quietly = TRUE)) {
  stop(
    "monocle3 is not installed. This Step18D is formal Monocle3 pseudotime, so it will not fall back to bridge/audit analysis.\n",
    "Install monocle3 first, then rerun:\n",
    "if (!requireNamespace('remotes', quietly = TRUE)) install.packages('remotes')\n",
    "remotes::install_github('cole-trapnell-lab/monocle3')\n"
  )
}

suppressPackageStartupMessages({
  library(monocle3)
})

cat("\n========== Step18D formal Monocle3 hepatocyte pseudotime started ==========\n")

project_dir <- Sys.getenv("BIBA_PROJECT_ROOT", unset=".")

scRNA_rds <- file.path(
  project_dir,
  "results/scRNA/result10A_clean_state_annotation/GSE202379_AllCells_with_clean_state.rds"
)

out_dir <- file.path(
  project_dir,
  "results/scRNA/result18D_formal_Monocle3_hepatocyte_pseudotime"
)

dir.create(file.path(out_dir, "tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "rds"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "text"), recursive = TRUE, showWarnings = FALSE)

set.seed(1234)

# ============================================================
# Settings
# ============================================================

state_col <- "clean_state"

root_state_pattern <- "Core hepatocytes"

max_cells_per_state <- 5000
max_variable_genes <- 3000
monocle_num_dim <- 50

core_targets <- c(
  "ERBB3", "FABP1", "EGFR", "ERN1",
  "APP", "PDGFRA", "ICAM1", "SELE", "CXCL8", "HMOX1",
  "FOS", "JUN", "BAX", "MMP9"
)

trajectory_marker_genes <- c(
  "ALB", "APOA1", "APOB", "TTR",
  "FABP1", "FABP4", "PPARA", "CYP2E1", "CYP3A4",
  "FOS", "JUN", "ATF3", "ATF4", "DDIT3", "ERN1", "HSPA5",
  "CXCL8", "ICAM1", "HMOX1", "BAX", "MMP9",
  "KRT19", "SOX9", "EPCAM"
)

# ============================================================
# Helper functions
# ============================================================

clean_gene <- function(x) {
  toupper(str_trim(as.character(x)))
}
as_clean_character_vector <- function(x, expected_len = NULL) {
  if (inherits(x, "DataFrame") || is.data.frame(x)) {
    x <- x[[1]]
  }
  
  if (is.factor(x)) {
    x <- as.character(x)
  } else if (is.list(x)) {
    x <- vapply(
      seq_along(x),
      function(i) {
        z <- x[[i]]
        if (length(z) == 0) return(NA_character_)
        z <- z[!is.na(z)]
        if (length(z) == 0) return(NA_character_)
        as.character(z[[1]])
      },
      character(1)
    )
  } else {
    x <- as.character(x)
  }
  
  x[x %in% c("", "NA", "NaN", "NULL", "null")] <- NA_character_
  
  if (!is.null(expected_len) && length(x) != expected_len) {
    stop(
      "Converted metadata vector length mismatch. Expected ",
      expected_len,
      ", got ",
      length(x)
    )
  }
  
  x
}

make_state_table <- function(x) {
  x2 <- ifelse(is.na(x), "<NA>", as.character(x))
  tb <- sort(table(x2), decreasing = TRUE)
  tibble(
    clean_state = names(tb),
    n = as.integer(tb)
  )
}
get_assay_names_safe <- function(seu) {
  aa <- tryCatch(
    names(seu@assays),
    error = function(e) character()
  )
  
  aa <- as.character(aa)
  aa <- aa[!is.na(aa) & aa != ""]
  
  if (length(aa) == 0) {
    aa <- tryCatch(
      as.character(SeuratObject::Assays(seu)),
      error = function(e) character()
    )
  }
  
  aa <- aa[!is.na(aa) & aa != ""]
  unique(aa)
}
get_counts_safe <- function(seu, assay_use) {
  x <- tryCatch(
    GetAssayData(seu, assay = assay_use, layer = "counts"),
    error = function(e) {
      tryCatch(
        GetAssayData(seu, assay = assay_use, slot = "counts"),
        error = function(e2) NULL
      )
    }
  )
  
  if (is.null(x) || nrow(x) == 0 || ncol(x) == 0) {
    stop("Cannot extract counts from assay: ", assay_use)
  }
  
  x
}

safe_module_score <- function(counts_mat, genes) {
  row_map <- tibble(
    raw = rownames(counts_mat),
    upper = clean_gene(rownames(counts_mat))
  )
  
  use_raw <- row_map %>%
    filter(upper %in% clean_gene(genes)) %>%
    pull(raw) %>%
    unique()
  
  if (length(use_raw) < 3) {
    return(rep(NA_real_, ncol(counts_mat)))
  }
  
  as.numeric(Matrix::colMeans(log1p(counts_mat[use_raw, , drop = FALSE])))
}

extract_gene_expr <- function(counts_mat, gene) {
  row_map <- tibble(
    raw = rownames(counts_mat),
    upper = clean_gene(rownames(counts_mat))
  )
  
  rr <- row_map %>%
    filter(upper == clean_gene(gene)) %>%
    pull(raw) %>%
    unique()
  
  if (length(rr) == 0) {
    return(rep(NA_real_, ncol(counts_mat)))
  }
  
  as.numeric(log1p(counts_mat[rr[1], ]))
}

theme_paper <- function(base_size = 13) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 4),
      plot.subtitle = element_text(size = base_size, color = "#333333"),
      axis.title = element_text(face = "bold"),
      legend.title = element_text(face = "bold"),
      strip.background = element_rect(fill = "#F0F0F0", color = "#333333"),
      strip.text = element_text(face = "bold")
    )
}

# ============================================================
# 1. Load Seurat object
# ============================================================

if (!file.exists(scRNA_rds)) {
  stop("Cannot find scRNA clean-state Seurat object: ", scRNA_rds)
}

cat("Loading scRNA object:\n", scRNA_rds, "\n")
seu <- readRDS(scRNA_rds)

if (!inherits(seu, "Seurat")) {
  stop("Loaded object is not a Seurat object.")
}

cat("Loaded Seurat object:", nrow(seu), "genes x", ncol(seu), "cells\n")
cat("Default assay:", DefaultAssay(seu), "\n")

if (!state_col %in% colnames(seu@meta.data)) {
  stop("Cannot find clean_state column: ", state_col)
}

meta_raw <- seu@meta.data

state_vec <- as_clean_character_vector(
  meta_raw[[state_col]],
  expected_len = nrow(meta_raw)
)

# Important:
# Only keep simple columns needed for Monocle3 trajectory.
# Do not carry the full Seurat metadata because it may contain list-like columns.
meta_all <- tibble(
  cell = as.character(rownames(meta_raw)),
  clean_state = as.character(state_vec)
)

state_tab_before <- make_state_table(meta_all$clean_state)

cat("\nClean-state distribution before filtering:\n")
print(
  as.data.frame(state_tab_before),
  row.names = FALSE
)

write_csv(
  state_tab_before,
  file.path(out_dir, "tables/Step18D_clean_state_distribution_before_filtering.csv")
)


# ============================================================
# 2. Select hepatocyte-like cells only
# ============================================================

hep_meta <- meta_all %>%
  filter(
    !is.na(clean_state),
    clean_state != "",
    clean_state != "NA",
    str_detect(clean_state, regex("hepatocyte|hep|lipid|xenobiotic|acute|stress|hypoxia|core|cycling", ignore_case = TRUE)),
    !str_detect(clean_state, regex("cholangiocyte|chol", ignore_case = TRUE))
  )

if (nrow(hep_meta) < 1000) {
  stop("Too few hepatocyte-like cells selected: ", nrow(hep_meta))
}

cat("\nHepatocyte-like cells selected:", nrow(hep_meta), "\n")
cat("State distribution after hepatocyte-like filtering:\n")
hep_state_tab <- make_state_table(hep_meta$clean_state)

print(
  as.data.frame(hep_state_tab),
  row.names = FALSE
)

# Stratified downsampling
selected_meta <- bind_rows(
  lapply(
    split(hep_meta, hep_meta$clean_state),
    function(df) {
      n_use <- min(nrow(df), max_cells_per_state)
      df[sample(seq_len(nrow(df)), n_use), , drop = FALSE]
    }
  )
) %>%
  as_tibble()

selected_cells <- unique(selected_meta$cell)

cat("\nCells retained for formal Monocle3 trajectory:", length(selected_cells), "\n")
cat("State distribution used for Monocle3:\n")
selected_state_tab <- make_state_table(selected_meta$clean_state)

print(
  as.data.frame(selected_state_tab),
  row.names = FALSE
)

write_csv(
  selected_state_tab,
  file.path(out_dir, "tables/Step18D_selected_hepatocyte_clean_state_distribution.csv")
)

# ============================================================
# 3. Extract counts and select trajectory genes
# ============================================================

assay_names <- get_assay_names_safe(seu)

cat("\nDetected assays:\n")
print(assay_names)

if ("RNA" %in% assay_names) {
  assay_use <- "RNA"
} else if (DefaultAssay(seu) %in% assay_names) {
  assay_use <- DefaultAssay(seu)
} else if (length(assay_names) > 0) {
  assay_use <- assay_names[1]
} else {
  stop("No assay detected in Seurat object.")
}

cat("\nAssay used for Monocle3 counts:", assay_use, "\n")
counts_all <- get_counts_safe(seu, assay_use)

# Read Step8 Biba prioritized genes
step8_file <- file.path(
  project_dir,
  "results/scRNA/result8_step8_Biba_leading_edge_mechanism/tables/Step8_prioritized_Biba_targets_clean.csv"
)

biba_genes <- character()

if (file.exists(step8_file)) {
  step8_tbl <- read_csv(step8_file, show_col_types = FALSE)
  
  gene_col <- colnames(step8_tbl)[
    str_detect(colnames(step8_tbl), regex("^gene$|symbol|target", ignore_case = TRUE))
  ][1]
  
  if (!is.na(gene_col)) {
    biba_genes <- step8_tbl[[gene_col]] %>%
      clean_gene() %>%
      unique()
  }
}

if (length(biba_genes) < 10) {
  warning("Step8 Biba genes not detected properly. Using core targets as fallback Biba set.")
  biba_genes <- core_targets
}

cat("Biba prioritized genes loaded:", length(biba_genes), "\n")

# Variable genes from Seurat
vf <- character()

for (aa in unique(c(DefaultAssay(seu), assay_use, "SCT", "RNA"))) {
  if (aa %in% assay_names) {
    vf_try <- tryCatch(
      VariableFeatures(seu, assay = aa),
      error = function(e) character()
    )
    vf <- unique(c(vf, vf_try))
  }
}

vf <- vf[!is.na(vf) & vf != ""]
vf <- head(vf, max_variable_genes)

row_map_all <- tibble(
  raw = rownames(counts_all),
  upper = clean_gene(rownames(counts_all))
)

genes_needed_upper <- unique(clean_gene(c(
  vf,
  biba_genes,
  core_targets,
  trajectory_marker_genes
)))

genes_use_raw <- row_map_all %>%
  filter(upper %in% genes_needed_upper) %>%
  pull(raw) %>%
  unique()

if (length(genes_use_raw) < 1000) {
  cat("\nFewer than 1000 selected trajectory genes. Adding top expressed genes.\n")
  
  rs <- Matrix::rowSums(counts_all[, selected_cells, drop = FALSE] > 0)
  top_raw <- names(sort(rs, decreasing = TRUE))[seq_len(min(3000, length(rs)))]
  
  genes_use_raw <- unique(c(genes_use_raw, top_raw))
}

cat("Trajectory genes used in Monocle3:", length(genes_use_raw), "\n")

counts_use <- counts_all[genes_use_raw, selected_cells, drop = FALSE]

rm(counts_all)
gc()

# Remove genes with zero expression in selected cells
keep_gene <- Matrix::rowSums(counts_use) > 0
counts_use <- counts_use[keep_gene, , drop = FALSE]

cat("Counts matrix for Monocle3:", nrow(counts_use), "genes x", ncol(counts_use), "cells\n")

# ============================================================
# 4. Prepare metadata and scores
# ============================================================

# Build strictly aligned cell metadata for Monocle3.
# Monocle3 requires rownames(cell_metadata) == colnames(expression_data).

cell_meta <- selected_meta %>%
  filter(cell %in% colnames(counts_use)) %>%
  distinct(cell, .keep_all = TRUE) %>%
  select(cell, clean_state)

cell_meta <- as.data.frame(cell_meta)

rownames(cell_meta) <- cell_meta$cell

# Reorder metadata to exactly match expression matrix columns
cell_meta <- cell_meta[colnames(counts_use), , drop = FALSE]

if (!identical(rownames(cell_meta), colnames(counts_use))) {
  stop(
    "Cell metadata rownames and counts matrix colnames are not identical.\n",
    "Example metadata rownames: ",
    paste(head(rownames(cell_meta)), collapse = ", "),
    "\nExample counts colnames: ",
    paste(head(colnames(counts_use)), collapse = ", ")
  )
}

# Gene metadata must also have rownames equal to rownames(expression_data)
gene_meta <- data.frame(
  gene_short_name = rownames(counts_use),
  row.names = rownames(counts_use),
  stringsAsFactors = FALSE
)

# Biba score and core gene expression
biba_score <- safe_module_score(counts_use, biba_genes)
biba_score_z <- as.numeric(scale(biba_score))

cell_meta$Biba_score <- biba_score
cell_meta$Biba_score_z <- biba_score_z
cell_meta$Biba_high <- biba_score_z >= quantile(biba_score_z, 0.75, na.rm = TRUE)

for (gg in core_targets) {
  cell_meta[[paste0("expr_", gg)]] <- extract_gene_expr(counts_use, gg)
}

# ============================================================
# 5. Build formal Monocle3 cell_data_set
# ============================================================

cat("\nBuilding Monocle3 cell_data_set...\n")

cds <- monocle3::new_cell_data_set(
  expression_data = counts_use,
  cell_metadata = cell_meta,
  gene_metadata = gene_meta
)

rm(counts_use)
gc()

cat("Running Monocle3 preprocess_cds...\n")
cds <- monocle3::preprocess_cds(
  cds,
  num_dim = monocle_num_dim,
  norm_method = "log"
)

cat("Running Monocle3 UMAP reduction...\n")
cds <- monocle3::reduce_dimension(
  cds,
  reduction_method = "UMAP",
  preprocess_method = "PCA"
)

cat("Running Monocle3 clustering...\n")
cds <- monocle3::cluster_cells(
  cds,
  reduction_method = "UMAP"
)

cat("Running Monocle3 graph learning...\n")
cds <- monocle3::learn_graph(
  cds,
  use_partition = FALSE
)

# ============================================================
# 6. Order cells by pseudotime using Core hepatocytes as root
# ============================================================

root_cells <- colnames(cds)[
  str_detect(colData(cds)$clean_state, regex(root_state_pattern, ignore_case = TRUE))
]

if (length(root_cells) < 10) {
  stop("Too few root cells found for root state pattern: ", root_state_pattern)
}

cat("Root cells used for Monocle3 ordering:", length(root_cells), "\n")

cds <- monocle3::order_cells(
  cds,
  root_cells = root_cells
)

pt <- monocle3::pseudotime(cds)

# colData(cds) already contains a column named "cell" in this object.
# Therefore, do not use rownames_to_column("cell"), otherwise duplicated
# column names will break the script.
cell_result <- as.data.frame(colData(cds), stringsAsFactors = FALSE)

cell_result$cell <- rownames(cell_result)

cell_result <- cell_result %>%
  mutate(
    pseudotime = as.numeric(pt[cell]),
    finite_pseudotime = is.finite(pseudotime)
  )

finite_rate <- mean(cell_result$finite_pseudotime, na.rm = TRUE)
cat("Finite pseudotime rate:", round(finite_rate * 100, 2), "%\n")

write_csv(
  cell_result,
  file.path(out_dir, "tables/Step18D_Monocle3_cell_level_pseudotime_scores.csv")
)

# ============================================================
# 7. State-level summary
# ============================================================

state_summary <- cell_result %>%
  filter(finite_pseudotime) %>%
  group_by(clean_state) %>%
  summarise(
    n_cells = n(),
    mean_pseudotime = mean(pseudotime, na.rm = TRUE),
    median_pseudotime = median(pseudotime, na.rm = TRUE),
    mean_Biba_score_z = mean(Biba_score_z, na.rm = TRUE),
    Biba_high_fraction = mean(Biba_high, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(mean_pseudotime)

write_csv(
  state_summary,
  file.path(out_dir, "tables/Step18D_Monocle3_clean_state_pseudotime_summary.csv")
)

cat("\nMonocle3 clean-state pseudotime summary:\n")
print(state_summary, n = Inf, width = Inf)

# ============================================================
# 8. Pseudotime bins and gene trend summaries
# ============================================================

finite_df <- cell_result %>%
  filter(finite_pseudotime) %>%
  mutate(
    pseudotime_scaled = rescale(pseudotime, to = c(0, 1)),
    pseudotime_decile = ntile(pseudotime_scaled, 10),
    pseudotime_decile = paste0("D", pseudotime_decile)
  )

decile_summary <- finite_df %>%
  group_by(pseudotime_decile) %>%
  summarise(
    n_cells = n(),
    mean_pseudotime_scaled = mean(pseudotime_scaled, na.rm = TRUE),
    mean_Biba_score_z = mean(Biba_score_z, na.rm = TRUE),
    Biba_high_fraction = mean(Biba_high, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(mean_pseudotime_scaled)

write_csv(
  decile_summary,
  file.path(out_dir, "tables/Step18D_Monocle3_pseudotime_decile_Biba_summary.csv")
)

target_cols <- paste0("expr_", core_targets)
target_cols <- intersect(target_cols, colnames(finite_df))

target_trend <- finite_df %>%
  select(cell, clean_state, pseudotime_scaled, pseudotime_decile, all_of(target_cols)) %>%
  pivot_longer(
    cols = all_of(target_cols),
    names_to = "gene",
    values_to = "expression"
  ) %>%
  mutate(
    gene = str_remove(gene, "^expr_")
  ) %>%
  group_by(gene) %>%
  mutate(
    expression_z = {
      s <- sd(expression, na.rm = TRUE)
      m <- mean(expression, na.rm = TRUE)
      ifelse(is.finite(s) & s > 0, (expression - m) / s, 0)
    }
  ) %>%
  ungroup()

target_decile <- target_trend %>%
  group_by(gene, pseudotime_decile) %>%
  summarise(
    mean_pseudotime_scaled = mean(pseudotime_scaled, na.rm = TRUE),
    mean_expression = mean(expression, na.rm = TRUE),
    mean_expression_z = mean(expression_z, na.rm = TRUE),
    pct_expressed = mean(expression > 0, na.rm = TRUE),
    .groups = "drop"
  )

target_cor <- target_trend %>%
  group_by(gene) %>%
  summarise(
    n_cells = n(),
    pct_expressed = mean(expression > 0, na.rm = TRUE),
    mean_expression = mean(expression, na.rm = TRUE),
    spearman_rho = suppressWarnings(cor(pseudotime_scaled, expression, method = "spearman", use = "complete.obs")),
    .groups = "drop"
  ) %>%
  mutate(
    trend_class = case_when(
      spearman_rho >= 0.25 ~ "Late-increasing",
      spearman_rho <= -0.25 ~ "Early-enriched",
      TRUE ~ "Weak/non-monotonic"
    )
  ) %>%
  arrange(desc(abs(spearman_rho)))

write_csv(
  target_decile,
  file.path(out_dir, "tables/Step18D_Monocle3_core_target_decile_trends.csv")
)

write_csv(
  target_cor,
  file.path(out_dir, "tables/Step18D_Monocle3_core_target_pseudotime_correlation.csv")
)

# ============================================================
# 9. Formal Monocle3 trajectory figures
# ============================================================

cat("\nSaving formal Monocle3 trajectory figures...\n")

p_state <- monocle3::plot_cells(
  cds,
  color_cells_by = "clean_state",
  show_trajectory_graph = TRUE,
  label_groups_by_cluster = FALSE,
  label_leaves = FALSE,
  label_branch_points = FALSE,
  cell_size = 0.45
) +
  labs(
    title = "Formal Monocle3 trajectory of hepatocyte-like clean states",
    subtitle = "Cells are colored by clean-state annotation"
  ) +
  theme_paper(12)

ggsave(
  file.path(out_dir, "figures/Fig18D_A_Monocle3_trajectory_by_clean_state.png"),
  p_state,
  width = 9.2,
  height = 6.8,
  dpi = 300,
  bg = "white"
)

ggsave(
  file.path(out_dir, "figures/Fig18D_A_Monocle3_trajectory_by_clean_state.pdf"),
  p_state,
  width = 9.2,
  height = 6.8,
  bg = "white"
)

p_pt <- monocle3::plot_cells(
  cds,
  color_cells_by = "pseudotime",
  show_trajectory_graph = TRUE,
  label_groups_by_cluster = FALSE,
  label_leaves = FALSE,
  label_branch_points = FALSE,
  cell_size = 0.45
) +
  labs(
    title = "Formal Monocle3 pseudotime ordering",
    subtitle = "Root cells were set as Core hepatocytes"
  ) +
  theme_paper(12)

ggsave(
  file.path(out_dir, "figures/Fig18D_B_Monocle3_trajectory_by_pseudotime.png"),
  p_pt,
  width = 8.2,
  height = 6.8,
  dpi = 300,
  bg = "white"
)

ggsave(
  file.path(out_dir, "figures/Fig18D_B_Monocle3_trajectory_by_pseudotime.pdf"),
  p_pt,
  width = 8.2,
  height = 6.8,
  bg = "white"
)

p_biba_umap <- monocle3::plot_cells(
  cds,
  color_cells_by = "Biba_score_z",
  show_trajectory_graph = TRUE,
  label_groups_by_cluster = FALSE,
  label_leaves = FALSE,
  label_branch_points = FALSE,
  cell_size = 0.45
) +
  scale_color_gradient2(
    low = "#4B78B8",
    mid = "white",
    high = "#B33A3A",
    midpoint = 0,
    name = "Biba\nscore z"
  ) +
  labs(
    title = "Biba target activity on formal Monocle3 trajectory",
    subtitle = "Biba score was calculated from Step8-prioritized Biba targets"
  ) +
  theme_paper(12)

ggsave(
  file.path(out_dir, "figures/Fig18D_C_Monocle3_trajectory_by_Biba_score.png"),
  p_biba_umap,
  width = 8.2,
  height = 6.8,
  dpi = 300,
  bg = "white"
)

ggsave(
  file.path(out_dir, "figures/Fig18D_C_Monocle3_trajectory_by_Biba_score.pdf"),
  p_biba_umap,
  width = 8.2,
  height = 6.8,
  bg = "white"
)

plot_genes <- intersect(core_targets, rowData(cds)$gene_short_name)

plot_genes <- intersect(
  c("ERBB3", "FABP1", "EGFR", "ERN1", "APP", "PDGFRA", "ICAM1", "CXCL8", "HMOX1", "MMP9"),
  plot_genes
)

if (length(plot_genes) > 0) {
  p_gene_umap <- monocle3::plot_cells(
    cds,
    genes = plot_genes,
    show_trajectory_graph = FALSE,
    label_cell_groups = FALSE,
    cell_size = 0.35
  ) +
    labs(
      title = "Core candidate target expression on Monocle3 trajectory"
    ) +
    theme_paper(11)
  
  ggsave(
    file.path(out_dir, "figures/Fig18D_D_core_target_expression_on_trajectory.png"),
    p_gene_umap,
    width = 10.5,
    height = 8.5,
    dpi = 300,
    bg = "white"
  )
  
  ggsave(
    file.path(out_dir, "figures/Fig18D_D_core_target_expression_on_trajectory.pdf"),
    p_gene_umap,
    width = 10.5,
    height = 8.5,
    bg = "white"
  )
}

# ============================================================
# 10. Trend figures
# ============================================================

p_biba_trend <- ggplot(decile_summary, aes(x = mean_pseudotime_scaled, y = mean_Biba_score_z)) +
  geom_hline(yintercept = 0, color = "#D9D9D9", linewidth = 0.5) +
  geom_line(color = "#B33A3A", linewidth = 1.0) +
  geom_point(aes(size = n_cells), color = "#B33A3A", alpha = 0.95) +
  labs(
    title = "Biba target activity along formal Monocle3 pseudotime",
    x = "Scaled Monocle3 pseudotime",
    y = "Mean Biba score z",
    size = "Cells"
  ) +
  theme_paper(13)

ggsave(
  file.path(out_dir, "figures/Fig18D_E_Biba_score_along_Monocle3_pseudotime.png"),
  p_biba_trend,
  width = 7.2,
  height = 5.2,
  dpi = 300,
  bg = "white"
)

ggsave(
  file.path(out_dir, "figures/Fig18D_E_Biba_score_along_Monocle3_pseudotime.pdf"),
  p_biba_trend,
  width = 7.2,
  height = 5.2,
  bg = "white"
)

target_plot_genes <- intersect(c("ERBB3", "FABP1", "EGFR", "ERN1"), unique(target_decile$gene))

if (length(target_plot_genes) > 0) {
  p_target_trend <- target_decile %>%
    filter(gene %in% target_plot_genes) %>%
    ggplot(aes(x = mean_pseudotime_scaled, y = mean_expression_z)) +
    geom_hline(yintercept = 0, color = "#D9D9D9", linewidth = 0.5) +
    geom_line(color = "#333333", linewidth = 0.85) +
    geom_point(
      aes(size = pct_expressed, fill = mean_expression_z),
      shape = 21,
      color = "white",
      stroke = 0.5
    ) +
    facet_wrap(~ gene, ncol = 2, scales = "free_y") +
    scale_fill_gradient2(
      low = "#4B78B8",
      mid = "white",
      high = "#B33A3A",
      midpoint = 0,
      name = "Expression z"
    ) +
    scale_size_continuous(
      labels = percent_format(accuracy = 1),
      range = c(2.5, 6),
      name = "Expressed\ncells"
    ) +
    labs(
      title = "Core candidate targets along formal Monocle3 pseudotime",
      x = "Scaled Monocle3 pseudotime",
      y = "Mean expression z"
    ) +
    theme_paper(12.5)
  
  ggsave(
    file.path(out_dir, "figures/Fig18D_F_core_target_trends_along_Monocle3_pseudotime.png"),
    p_target_trend,
    width = 8.5,
    height = 6.2,
    dpi = 300,
    bg = "white"
  )
  
  ggsave(
    file.path(out_dir, "figures/Fig18D_F_core_target_trends_along_Monocle3_pseudotime.pdf"),
    p_target_trend,
    width = 8.5,
    height = 6.2,
    bg = "white"
  )
}

# ============================================================
# 11. Formal trajectory usability checklist
# ============================================================

root_mean_pt <- state_summary %>%
  filter(str_detect(clean_state, regex(root_state_pattern, ignore_case = TRUE))) %>%
  summarise(x = mean(mean_pseudotime, na.rm = TRUE)) %>%
  pull(x)

state_spread <- n_distinct(state_summary$clean_state)

biba_cor <- suppressWarnings(
  cor.test(finite_df$pseudotime_scaled, finite_df$Biba_score_z, method = "spearman")
)

trajectory_status <- case_when(
  finite_rate >= 0.80 & state_spread >= 5 ~ "Formal trajectory generated; inspect figures for main/supplement suitability",
  finite_rate >= 0.50 ~ "Formal trajectory partially usable; likely supplementary only",
  TRUE ~ "Formal trajectory weak; do not use as manuscript evidence unless manually rescued"
)

usability <- tibble(
  item = c(
    "Analysis type",
    "Cells used",
    "Clean states represented",
    "Root state",
    "Finite pseudotime rate",
    "Root mean pseudotime",
    "Biba-pseudotime Spearman rho",
    "Trajectory status"
  ),
  value = c(
    "Formal Monocle3 trajectory",
    as.character(ncol(cds)),
    as.character(state_spread),
    root_state_pattern,
    paste0(round(finite_rate * 100, 2), "%"),
    as.character(round(root_mean_pt, 3)),
    as.character(round(unname(biba_cor$estimate), 3)),
    trajectory_status
  )
)

write_csv(
  usability,
  file.path(out_dir, "tables/Step18D_formal_trajectory_usability_checklist.csv")
)

writeLines(
  c(
    "Step18D formal Monocle3 pseudotime report",
    "",
    "This is the formal Monocle3 hepatocyte-like trajectory analysis.",
    "It is not the previous pseudotime-like bridge/audit analysis.",
    "",
    paste0("Cells used: ", ncol(cds)),
    paste0("Clean states represented: ", state_spread),
    paste0("Root state: ", root_state_pattern),
    paste0("Finite pseudotime rate: ", round(finite_rate * 100, 2), "%"),
    paste0("Biba-pseudotime Spearman rho: ", round(unname(biba_cor$estimate), 3)),
    "",
    "Trajectory status:",
    trajectory_status,
    "",
    "How to judge the result:",
    "1. If Fig18D_A shows clean hepatocyte-state organization and Fig18D_B has a smooth pseudotime gradient, continue to Step18E.",
    "2. If Fig18D_A/B are fragmented or biologically incoherent, do not force the figure into the manuscript.",
    "3. If Biba score is localized to metabolic hepatocyte branches/states, it can support the metabolic Biba mechanism story.",
    "4. Do not claim causal lineage progression unless the trajectory is visually and biologically coherent."
  ),
  file.path(out_dir, "text/Step18D_formal_Monocle3_pseudotime_report.txt")
)

saveRDS(
  cds,
  file.path(out_dir, "rds/Step18D_Monocle3_hepatocyte_cds.rds")
)

cat("\nSaved Step18D outputs to:\n", out_dir, "\n")
cat("\nKey outputs:\n")
cat("1. figures/Fig18D_A_Monocle3_trajectory_by_clean_state.png/pdf\n")
cat("2. figures/Fig18D_B_Monocle3_trajectory_by_pseudotime.png/pdf\n")
cat("3. figures/Fig18D_C_Monocle3_trajectory_by_Biba_score.png/pdf\n")
cat("4. figures/Fig18D_D_core_target_expression_on_trajectory.png/pdf\n")
cat("5. figures/Fig18D_E_Biba_score_along_Monocle3_pseudotime.png/pdf\n")
cat("6. figures/Fig18D_F_core_target_trends_along_Monocle3_pseudotime.png/pdf\n")
cat("7. tables/Step18D_formal_trajectory_usability_checklist.csv\n")
cat("8. text/Step18D_formal_Monocle3_pseudotime_report.txt\n")
cat("9. rds/Step18D_Monocle3_hepatocyte_cds.rds\n")

cat("\n========== Step18D finished ==========\n")
cat("Finished time:", as.character(Sys.time()), "\n")