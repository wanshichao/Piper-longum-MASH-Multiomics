# ============================================================
# Step12G_spatial_cell_type_domain_annotation.R
# Spatial cell-type composition / domain annotation
# Project: Biba_MASH_Project
# ============================================================

options(stringsAsFactors = FALSE)
set.seed(1234)

cat("\n========== Step12G spatial cell-type domain annotation started ==========\n")

# -----------------------------
# 0. Packages
# -----------------------------
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
  library(ggplot2)
  library(patchwork)
})

# -----------------------------
# 1. Paths
# -----------------------------
proj_dir <- Sys.getenv("BIBA_PROJECT_ROOT", unset=".")
spatial_dir <- file.path(proj_dir, "data/spatial_GSE292268/GSE292268_RAW")

step12c_dir <- file.path(
  proj_dir,
  "results/spatial/result12C_Biba_hotspot_colocalization/tables"
)

step12f_dir <- file.path(
  proj_dir,
  "results/spatial/result12F_spatial_niche_biological_annotation/tables"
)

out_dir <- file.path(
  proj_dir,
  "results/spatial/result12G_spatial_cell_type_domain_annotation"
)

tab_dir <- file.path(out_dir, "tables")
fig_dir <- file.path(out_dir, "figures")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

cat("Project dir:", proj_dir, "\n")
cat("Spatial dir:", spatial_dir, "\n")
cat("Step12C table dir:", step12c_dir, "\n")
cat("Step12F table dir:", step12f_dir, "\n")
cat("Output dir:", out_dir, "\n\n")

# -----------------------------
# 2. Input files
# -----------------------------
cell_score_file <- file.path(
  step12c_dir,
  "Step12C_cell_level_Biba_and_mechanism_scores_GLOBAL_coordinates.csv"
)

grid_niche_file <- file.path(
  step12f_dir,
  "Step12F_grid_level_spatial_niche_assignment.csv"
)

niche_annotation_file <- file.path(
  step12f_dir,
  "Step12F_spatial_niche_biological_annotation_summary.csv"
)

if (!file.exists(cell_score_file)) {
  stop("Cannot find Step12C cell-level score table: ", cell_score_file)
}

if (!file.exists(grid_niche_file)) {
  stop("Cannot find Step12F grid niche assignment table: ", grid_niche_file)
}

if (!file.exists(niche_annotation_file)) {
  stop("Cannot find Step12F niche annotation table: ", niche_annotation_file)
}

cell_df <- readr::read_csv(cell_score_file, show_col_types = FALSE)
grid_niche <- readr::read_csv(grid_niche_file, show_col_types = FALSE)
niche_anno <- readr::read_csv(niche_annotation_file, show_col_types = FALSE)

cat("Loaded cell-level spatial table:", nrow(cell_df), "cells\n")
cat("Loaded Step12F grid niche table:", nrow(grid_niche), "grids\n")
cat("Loaded Step12F niche annotation table:", nrow(niche_anno), "niches\n\n")

required_cell_cols <- c(
  "cell_barcode", "slide", "spatial_x", "spatial_y",
  "primary_Biba_score", "Biba_hotspot_group"
)

missing_cols <- setdiff(required_cell_cols, colnames(cell_df))
if (length(missing_cols) > 0) {
  stop("Cell table missing required columns: ", paste(missing_cols, collapse = ", "))
}

# -----------------------------
# 3. Slide label
# -----------------------------
cell_df <- cell_df %>%
  mutate(
    slide_label = case_when(
      str_detect(slide, "Slide1") ~ "Slide1",
      str_detect(slide, "Slide2") ~ "Slide2",
      TRUE ~ slide
    )
  )

grid_niche <- grid_niche %>%
  mutate(
    slide_label = case_when(
      str_detect(slide_label, "Slide1") ~ "Slide1",
      str_detect(slide_label, "Slide2") ~ "Slide2",
      str_detect(slide, "Slide1") ~ "Slide1",
      str_detect(slide, "Slide2") ~ "Slide2",
      TRUE ~ slide_label
    )
  )

# -----------------------------
# 4. Assign each cell to Step12F grid
# -----------------------------
assign_grid_index <- function(x, n_bins) {
  x_min <- min(x, na.rm = TRUE)
  x_max <- max(x, na.rm = TRUE)
  idx <- floor((x - x_min) / (x_max - x_min + 1e-9) * n_bins)
  idx[idx < 0] <- 0
  idx[idx >= n_bins] <- n_bins - 1
  as.integer(idx)
}

cell_df_grid_list <- list()

for (sl in unique(cell_df$slide_label)) {
  df_one <- cell_df %>% filter(slide_label == sl)
  g_one <- grid_niche %>% filter(slide_label == sl)
  
  if (nrow(g_one) == 0) {
    warning("No grid niche information for slide: ", sl)
    next
  }
  
  n_bins_x <- max(g_one$grid_x, na.rm = TRUE) + 1
  n_bins_y <- max(g_one$grid_y, na.rm = TRUE) + 1
  
  df_one <- df_one %>%
    mutate(
      grid_x = assign_grid_index(spatial_x, n_bins_x),
      grid_y = assign_grid_index(spatial_y, n_bins_y),
      grid_id_join = paste(slide_label, grid_x, grid_y, sep = "_")
    )
  
  cell_df_grid_list[[sl]] <- df_one
}

cell_df <- bind_rows(cell_df_grid_list)

grid_key <- grid_niche %>%
  mutate(grid_id_join = paste(slide_label, grid_x, grid_y, sep = "_")) %>%
  select(
    slide,
    slide_label,
    grid_x,
    grid_y,
    grid_id_join,
    grid_id,
    spatial_niche,
    spatial_x_center,
    spatial_y_center,
    Biba_high_fraction,
    primary_Biba_score_median
  ) %>%
  distinct()

cell_df <- cell_df %>%
  left_join(
    grid_key %>%
      select(
        slide_label,
        grid_x,
        grid_y,
        grid_id,
        spatial_niche,
        spatial_x_center,
        spatial_y_center,
        Biba_high_fraction,
        primary_Biba_score_median
      ),
    by = c("slide_label", "grid_x", "grid_y")
  )

match_rate <- mean(!is.na(cell_df$spatial_niche))
cat("Cell-to-Step12F-grid match rate:", round(match_rate * 100, 2), "%\n\n")

if (match_rate < 0.70) {
  warning(
    "Cell-to-grid match rate is low. The analysis will continue, ",
    "but please check whether Step12F grid size or coordinate columns changed."
  )
}

# -----------------------------
# 5. Cell type marker sets
# -----------------------------
marker_sets <- list(
  Hepatocyte = c(
    "ALB", "APOA1", "APOA2", "APOB", "APOC1", "APOC2", "APOC3",
    "TTR", "HP", "FGA", "FGB", "FGG", "SERPINA1", "FABP1",
    "CYP2E1", "CYP3A4", "CYP2C9", "PCK1", "SLC10A1", "ASGR1", "HNF4A"
  ),
  Cholangiocyte = c(
    "KRT7", "KRT19", "EPCAM", "SOX9", "CFTR", "MUC1",
    "TACSTD2", "KRT8", "KRT18", "PROM1", "ANXA4"
  ),
  Macrophage_Kupffer = c(
    "CD68", "CD163", "MARCO", "LYZ", "C1QA", "C1QB", "C1QC",
    "AIF1", "FCGR3A", "MSR1", "CSF1R", "ITGAM", "TYROBP"
  ),
  Neutrophil = c(
    "S100A8", "S100A9", "FCGR3B", "CSF3R", "CXCR2",
    "MMP8", "MPO", "ELANE", "CEACAM8", "OLFM4"
  ),
  T_NK = c(
    "CD3D", "CD3E", "TRAC", "CD4", "CD8A", "NKG7",
    "GNLY", "GZMB", "PRF1", "IL7R", "KLRD1"
  ),
  Endothelial = c(
    "PECAM1", "VWF", "KDR", "CDH5", "EMCN", "ENG",
    "RAMP2", "CLEC14A", "PLVAP", "ESAM"
  ),
  Fibroblast_HSC = c(
    "COL1A1", "COL1A2", "COL3A1", "COL6A1", "COL6A2",
    "DCN", "LUM", "ACTA2", "TAGLN", "PDGFRB", "RGS5", "DES", "THY1"
  ),
  Proliferating = c(
    "MKI67", "TOP2A", "PCNA", "MCM2", "MCM5", "STMN1", "TUBA1B"
  ),
  Inflammatory_epithelial = c(
    "SPP1", "SERPINE1", "CXCL8", "CXCL2", "ICAM1",
    "NFKBIA", "TNFAIP3", "STAT3", "JUN", "FOS"
  ),
  Stress_hypoxia = c(
    "HIF1A", "VEGFA", "DDIT3", "ATF3", "HSPA1A",
    "HSPA1B", "HSP90AA1", "DNAJB1"
  )
)

# -----------------------------
# 6. Helper functions
# -----------------------------
get_assay_matrix_safe <- function(obj) {
  assays_available <- Assays(obj)
  
  assay_use <- if ("RNA" %in% assays_available) {
    "RNA"
  } else {
    assays_available[1]
  }
  
  DefaultAssay(obj) <- assay_use
  
  mat <- tryCatch(
    GetAssayData(obj, assay = assay_use, layer = "data"),
    error = function(e) NULL
  )
  
  if (is.null(mat) || nrow(mat) == 0) {
    mat <- tryCatch(
      GetAssayData(obj, assay = assay_use, slot = "data"),
      error = function(e) NULL
    )
  }
  
  if (is.null(mat) || nrow(mat) == 0) {
    mat <- tryCatch(
      GetAssayData(obj, assay = assay_use, layer = "counts"),
      error = function(e) NULL
    )
  }
  
  if (is.null(mat) || nrow(mat) == 0) {
    mat <- tryCatch(
      GetAssayData(obj, assay = assay_use, slot = "counts"),
      error = function(e) NULL
    )
  }
  
  if (is.null(mat) || nrow(mat) == 0) {
    stop("Cannot extract expression matrix from assay: ", assay_use)
  }
  
  list(mat = mat, assay_use = assay_use)
}

score_marker_set <- function(mat, cell_names, marker_vec) {
  gene_upper <- toupper(rownames(mat))
  marker_upper <- unique(toupper(marker_vec))
  
  matched_idx <- which(gene_upper %in% marker_upper)
  matched_genes <- rownames(mat)[matched_idx]
  
  if (length(matched_genes) == 0) {
    return(list(
      score = rep(NA_real_, length(cell_names)),
      matched_genes = character(0)
    ))
  }
  
  x <- mat[matched_genes, cell_names, drop = FALSE]
  x <- as.matrix(x)
  
  if (suppressWarnings(max(x, na.rm = TRUE)) > 50) {
    x <- log1p(x)
  }
  
  if (nrow(x) == 1) {
    v <- as.numeric(x[1, ])
    s <- sd(v, na.rm = TRUE)
    if (is.na(s) || s == 0) {
      score <- rep(0, length(v))
    } else {
      score <- as.numeric(scale(v))
    }
  } else {
    row_mean <- rowMeans(x, na.rm = TRUE)
    row_sd <- apply(x, 1, sd, na.rm = TRUE)
    row_sd[is.na(row_sd) | row_sd == 0] <- NA_real_
    
    z <- sweep(x, 1, row_mean, "-")
    z <- sweep(z, 1, row_sd, "/")
    score <- colMeans(z, na.rm = TRUE)
    score[is.nan(score)] <- NA_real_
  }
  
  list(
    score = score,
    matched_genes = matched_genes
  )
}

# -----------------------------
# 7. Load spatial RDS and calculate marker scores
# -----------------------------
spatial_rds_files <- list.files(
  spatial_dir,
  pattern = "SeuratObject.*\\.RDS$|SeuratObject.*\\.rds$",
  full.names = TRUE,
  ignore.case = TRUE
)

if (length(spatial_rds_files) == 0) {
  stop("No spatial Seurat RDS files found in: ", spatial_dir)
}

cat("Detected spatial RDS files:\n")
print(spatial_rds_files)
cat("\n")

score_all_list <- list()
marker_diag_list <- list()

for (rds_file in spatial_rds_files) {
  slide_name <- tools::file_path_sans_ext(basename(rds_file))
  slide_label <- case_when(
    str_detect(slide_name, "Slide1") ~ "Slide1",
    str_detect(slide_name, "Slide2") ~ "Slide2",
    TRUE ~ slide_name
  )
  
  cat("--- Processing slide:", slide_name, "(", slide_label, ") ---\n")
  
  obj <- readRDS(rds_file)
  mat_info <- get_assay_matrix_safe(obj)
  mat <- mat_info$mat
  assay_use <- mat_info$assay_use
  
  cat("Using assay:", assay_use, "\n")
  cat("Expression matrix:", nrow(mat), "genes x", ncol(mat), "cells\n")
  
  cells_in_table <- cell_df %>%
    filter(slide_label == !!slide_label) %>%
    pull(cell_barcode) %>%
    unique()
  
  common_cells <- intersect(colnames(mat), cells_in_table)
  
  cat("Matched cells:", length(common_cells), "\n")
  
  if (length(common_cells) < 100) {
    warning("Very few matched cells for slide: ", slide_label)
    next
  }
  
  slide_score_df <- data.frame(
    cell_barcode = common_cells,
    slide_label = slide_label,
    stringsAsFactors = FALSE
  )
  
  for (ct in names(marker_sets)) {
    res <- score_marker_set(mat, common_cells, marker_sets[[ct]])
    score_col <- paste0("CellTypeScore_", ct)
    slide_score_df[[score_col]] <- res$score
    
    marker_diag_list[[paste(slide_label, ct, sep = "_")]] <- data.frame(
      slide_label = slide_label,
      cell_type = ct,
      n_markers_defined = length(unique(marker_sets[[ct]])),
      n_markers_matched = length(res$matched_genes),
      matched_genes = paste(res$matched_genes, collapse = ";"),
      stringsAsFactors = FALSE
    )
    
    cat(ct, ":", length(res$matched_genes), "matched markers\n")
  }
  
  score_all_list[[slide_label]] <- slide_score_df
  cat("\n")
}

celltype_score_df <- bind_rows(score_all_list)
marker_diag <- bind_rows(marker_diag_list)

write_csv(
  marker_diag,
  file.path(tab_dir, "Step12G_celltype_marker_match_diagnostic.csv")
)

cat("Cell-type marker match diagnostic saved.\n\n")

# -----------------------------
# 8. Dominant cell-type proxy
# -----------------------------
score_cols <- grep("^CellTypeScore_", colnames(celltype_score_df), value = TRUE)

score_mat <- as.matrix(celltype_score_df[, score_cols, drop = FALSE])
colnames(score_mat) <- str_replace(colnames(score_mat), "^CellTypeScore_", "")

max_idx <- max.col(score_mat, ties.method = "first")
max_score <- score_mat[cbind(seq_len(nrow(score_mat)), max_idx)]

second_score <- apply(score_mat, 1, function(x) {
  x <- sort(x, decreasing = TRUE, na.last = NA)
  if (length(x) >= 2) x[2] else NA_real_
})

dominant_celltype <- colnames(score_mat)[max_idx]

dominant_celltype[
  is.na(max_score) |
    max_score <= 0 |
    (max_score - second_score) < 0.05
] <- "Mixed_or_low_confidence"

celltype_score_df$dominant_celltype_proxy <- dominant_celltype
celltype_score_df$dominant_celltype_score <- max_score
celltype_score_df$dominant_minus_second_score <- max_score - second_score

# -----------------------------
# 9. Merge cell type scores back to cell table
# -----------------------------
cell_annotated <- cell_df %>%
  left_join(
    celltype_score_df,
    by = c("cell_barcode", "slide_label")
  )

write_csv(
  cell_annotated,
  file.path(tab_dir, "Step12G_cell_level_celltype_scores_and_spatial_niche.csv")
)

cat("Saved cell-level cell-type score table:", nrow(cell_annotated), "cells\n\n")

# -----------------------------
# 10. Grid-level cell-type composition
# -----------------------------
celltype_levels <- c(
  "Hepatocyte",
  "Cholangiocyte",
  "Macrophage_Kupffer",
  "Neutrophil",
  "T_NK",
  "Endothelial",
  "Fibroblast_HSC",
  "Proliferating",
  "Inflammatory_epithelial",
  "Stress_hypoxia",
  "Mixed_or_low_confidence"
)

cell_annotated <- cell_annotated %>%
  mutate(
    dominant_celltype_proxy = factor(
      dominant_celltype_proxy,
      levels = celltype_levels
    )
  )

grid_celltype_counts <- cell_annotated %>%
  filter(!is.na(spatial_niche)) %>%
  count(
    slide,
    slide_label,
    grid_x,
    grid_y,
    grid_id,
    spatial_niche,
    spatial_x_center,
    spatial_y_center,
    dominant_celltype_proxy,
    name = "n"
  ) %>%
  group_by(
    slide,
    slide_label,
    grid_x,
    grid_y,
    grid_id,
    spatial_niche,
    spatial_x_center,
    spatial_y_center
  ) %>%
  mutate(
    total_cells_grid = sum(n),
    fraction = n / total_cells_grid
  ) %>%
  ungroup()

grid_celltype_wide <- grid_celltype_counts %>%
  select(
    slide,
    slide_label,
    grid_x,
    grid_y,
    grid_id,
    spatial_niche,
    spatial_x_center,
    spatial_y_center,
    dominant_celltype_proxy,
    fraction
  ) %>%
  mutate(
    dominant_celltype_proxy = paste0("Frac_", dominant_celltype_proxy)
  ) %>%
  tidyr::pivot_wider(
    names_from = dominant_celltype_proxy,
    values_from = fraction,
    values_fill = 0
  )

grid_top_type <- grid_celltype_counts %>%
  group_by(
    slide,
    slide_label,
    grid_x,
    grid_y,
    grid_id,
    spatial_niche,
    spatial_x_center,
    spatial_y_center
  ) %>%
  arrange(desc(fraction), .by_group = TRUE) %>%
  slice(1) %>%
  ungroup() %>%
  mutate(
    dominant_grid_celltype = as.character(dominant_celltype_proxy),
    dominant_grid_celltype = ifelse(
      fraction < 0.35,
      "Mixed_or_low_confidence",
      dominant_grid_celltype
    ),
    dominant_grid_celltype_fraction = fraction
  ) %>%
  select(
    slide,
    slide_label,
    grid_x,
    grid_y,
    grid_id,
    spatial_niche,
    spatial_x_center,
    spatial_y_center,
    total_cells_grid,
    dominant_grid_celltype,
    dominant_grid_celltype_fraction
  )

grid_marker_summary <- cell_annotated %>%
  filter(!is.na(spatial_niche)) %>%
  group_by(
    slide,
    slide_label,
    grid_x,
    grid_y,
    grid_id,
    spatial_niche,
    spatial_x_center,
    spatial_y_center
  ) %>%
  summarise(
    across(
      all_of(score_cols),
      ~ median(.x, na.rm = TRUE),
      .names = "{.col}_median"
    ),
    Biba_high_fraction = mean(Biba_hotspot_group == "Biba-high", na.rm = TRUE),
    primary_Biba_score_median = median(primary_Biba_score, na.rm = TRUE),
    .groups = "drop"
  )

grid_celltype_comp <- grid_top_type %>%
  left_join(
    grid_celltype_wide,
    by = c(
      "slide", "slide_label", "grid_x", "grid_y", "grid_id",
      "spatial_niche", "spatial_x_center", "spatial_y_center"
    )
  ) %>%
  left_join(
    grid_marker_summary,
    by = c(
      "slide", "slide_label", "grid_x", "grid_y", "grid_id",
      "spatial_niche", "spatial_x_center", "spatial_y_center"
    )
  )

write_csv(
  grid_celltype_comp,
  file.path(tab_dir, "Step12G_grid_level_celltype_composition.csv")
)

cat("Saved grid-level cell-type composition table:", nrow(grid_celltype_comp), "grids\n\n")

# -----------------------------
# 11. Spatial niche cell-type annotation summary
# -----------------------------
frac_cols <- grep("^Frac_", colnames(grid_celltype_comp), value = TRUE)

niche_celltype_summary <- grid_celltype_comp %>%
  group_by(spatial_niche) %>%
  summarise(
    n_grids = n(),
    total_cells = sum(total_cells_grid, na.rm = TRUE),
    mean_Biba_high_fraction = mean(Biba_high_fraction, na.rm = TRUE),
    median_Biba_score = median(primary_Biba_score_median, na.rm = TRUE),
    across(
      all_of(frac_cols),
      ~ weighted.mean(.x, w = total_cells_grid, na.rm = TRUE),
      .names = "{.col}"
    ),
    .groups = "drop"
  )

niche_celltype_long <- niche_celltype_summary %>%
  select(spatial_niche, all_of(frac_cols)) %>%
  pivot_longer(
    cols = all_of(frac_cols),
    names_to = "cell_type",
    values_to = "cell_fraction"
  ) %>%
  mutate(
    cell_type = str_replace(cell_type, "^Frac_", "")
  )

top_celltypes <- niche_celltype_long %>%
  filter(cell_type != "Mixed_or_low_confidence") %>%
  group_by(spatial_niche) %>%
  arrange(desc(cell_fraction), .by_group = TRUE) %>%
  summarise(
    top_celltypes = paste(head(cell_type, 3), collapse = "; "),
    top_celltype_fractions = paste(round(head(cell_fraction, 3), 3), collapse = "; "),
    .groups = "drop"
  )

niche_celltype_summary <- niche_celltype_summary %>%
  left_join(top_celltypes, by = "spatial_niche") %>%
  left_join(
    niche_anno %>%
      select(
        spatial_niche,
        top_mechanisms,
        suggested_annotation
      ),
    by = "spatial_niche"
  ) %>%
  mutate(
    top_celltypes = ifelse(is.na(top_celltypes), "", top_celltypes),
    top_celltype_fractions = ifelse(is.na(top_celltype_fractions), "", top_celltype_fractions),
    top_mechanisms = ifelse(is.na(top_mechanisms), "", top_mechanisms),
    suggested_annotation = ifelse(
      is.na(suggested_annotation) | suggested_annotation == "",
      "Unannotated spatial niche",
      suggested_annotation
    ),
    integrated_annotation = case_when(
      grepl("Hepatocyte", top_celltypes, ignore.case = TRUE) &
        grepl("lipid|stress|Biba|epithelial", suggested_annotation, ignore.case = TRUE) ~
        "Biba-high metabolic/stress hepatocyte-like niche",
      
      grepl("Macrophage|Fibroblast|HSC", top_celltypes, ignore.case = TRUE) &
        grepl("fibrotic|remodeling|Macrophage|inflammatory", suggested_annotation, ignore.case = TRUE) ~
        "Inflammatory-fibrotic stromal/immune-associated niche",
      
      grepl("Cholangiocyte", top_celltypes, ignore.case = TRUE) ~
        "Cholangiocyte-associated spatial niche",
      
      grepl("Neutrophil|T_NK|T cell|NK", top_celltypes, ignore.case = TRUE) ~
        "Immune-recruitment spatial niche",
      
      grepl("Inflammatory_epithelial|Stress_hypoxia", top_celltypes, ignore.case = TRUE) ~
        "Inflammatory/stress epithelial spatial niche",
      
      TRUE ~ suggested_annotation
    )
  )

write_csv(
  niche_celltype_summary,
  file.path(tab_dir, "Step12G_spatial_niche_celltype_annotation_summary.csv")
)

cat("Saved spatial niche cell-type annotation summary.\n\n")

cat("Spatial niche cell-type annotation preview:\n")
print(
  niche_celltype_summary %>%
    select(
      spatial_niche,
      n_grids,
      total_cells,
      mean_Biba_high_fraction,
      top_celltypes,
      top_celltype_fractions,
      top_mechanisms,
      integrated_annotation
    ),
  n = Inf
)
cat("\n")

# -----------------------------
# 12. Biba-high enrichment by cell type
# -----------------------------
fisher_one <- function(a, b, c, d) {
  mat <- matrix(c(a, b, c, d), nrow = 2)
  ft <- fisher.test(mat)
  data.frame(
    odds_ratio = unname(ft$estimate),
    p_value = ft$p.value,
    stringsAsFactors = FALSE
  )
}

enrich_list <- list()

for (sl in c("All", unique(cell_annotated$slide_label))) {
  if (sl == "All") {
    df_use <- cell_annotated
  } else {
    df_use <- cell_annotated %>% filter(slide_label == sl)
  }
  
  df_use <- df_use %>%
    filter(!is.na(dominant_celltype_proxy))
  
  total_high <- sum(df_use$Biba_hotspot_group == "Biba-high", na.rm = TRUE)
  total_nonhigh <- sum(df_use$Biba_hotspot_group != "Biba-high", na.rm = TRUE)
  
  for (ct in unique(as.character(df_use$dominant_celltype_proxy))) {
    a <- sum(df_use$dominant_celltype_proxy == ct & df_use$Biba_hotspot_group == "Biba-high", na.rm = TRUE)
    b <- sum(df_use$dominant_celltype_proxy == ct & df_use$Biba_hotspot_group != "Biba-high", na.rm = TRUE)
    c <- total_high - a
    d <- total_nonhigh - b
    
    if (all(c(a, b, c, d) >= 0) && (a + b) > 0) {
      ft <- fisher_one(a, b, c, d)
      enrich_list[[paste(sl, ct, sep = "_")]] <- data.frame(
        slide_label = sl,
        cell_type = ct,
        Biba_high_cells = a,
        non_Biba_high_cells = b,
        odds_ratio = ft$odds_ratio,
        p_value = ft$p_value,
        stringsAsFactors = FALSE
      )
    }
  }
}

celltype_enrich <- bind_rows(enrich_list) %>%
  group_by(slide_label) %>%
  mutate(
    FDR = p.adjust(p_value, method = "BH"),
    neglog10FDR = -log10(pmax(FDR, 1e-300))
  ) %>%
  ungroup() %>%
  arrange(slide_label, desc(odds_ratio))

write_csv(
  celltype_enrich,
  file.path(tab_dir, "Step12G_Biba_high_celltype_enrichment.csv")
)

cat("Saved Biba-high cell-type enrichment table.\n\n")

# -----------------------------
# 13. Figure A: cell-type domain map
# -----------------------------
celltype_colors <- c(
  Hepatocyte = "#1f78b4",
  Cholangiocyte = "#33a02c",
  Macrophage_Kupffer = "#e31a1c",
  Neutrophil = "#ff7f00",
  T_NK = "#6a3d9a",
  Endothelial = "#a6cee3",
  Fibroblast_HSC = "#b15928",
  Proliferating = "#fb9a99",
  Inflammatory_epithelial = "#fdbf6f",
  Stress_hypoxia = "#cab2d6",
  Mixed_or_low_confidence = "#d9d9d9"
)

make_celltype_domain_plot <- function(df_one, title_text) {
  ggplot(df_one, aes(x = spatial_x_center, y = spatial_y_center)) +
    geom_point(
      aes(color = dominant_grid_celltype),
      shape = 15,
      size = 1.15,
      alpha = 0.95
    ) +
    scale_color_manual(values = celltype_colors, drop = FALSE) +
    scale_y_reverse() +
    coord_fixed(expand = FALSE) +
    labs(
      title = title_text,
      x = NULL,
      y = NULL,
      color = "Dominant\ncell-type score"
    ) +
    theme_void(base_size = 13) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 16),
      legend.title = element_text(face = "bold"),
      legend.text = element_text(size = 9)
    )
}

figA_list <- lapply(unique(grid_celltype_comp$slide_label), function(sl) {
  make_celltype_domain_plot(
    grid_celltype_comp %>% filter(slide_label == sl),
    sl
  )
})

figA <- wrap_plots(figA_list, nrow = 1, guides = "collect") &
  theme(legend.position = "right")

figA <- figA +
  plot_annotation(
    title = "Cell-type composition-based spatial domains",
    subtitle = "Each grid is colored by the dominant marker-score-based cell-type signature",
    theme = theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 20),
      plot.subtitle = element_text(hjust = 0.5, size = 13)
    )
  )

ggsave(
  file.path(fig_dir, "Fig12G_A_celltype_domain_map.png"),
  figA,
  width = 15,
  height = 7,
  dpi = 600,
  bg = "white"
)

# -----------------------------
# 14. Figure B: cell-type composition across spatial niches
# -----------------------------
plot_celltype_long <- niche_celltype_long %>%
  filter(cell_type != "Mixed_or_low_confidence") %>%
  mutate(
    spatial_niche = factor(
      spatial_niche,
      levels = paste0("Spatial niche ", 1:20)
    ),
    cell_type = factor(
      cell_type,
      levels = rev(c(
        "Hepatocyte",
        "Cholangiocyte",
        "Inflammatory_epithelial",
        "Stress_hypoxia",
        "Macrophage_Kupffer",
        "Neutrophil",
        "T_NK",
        "Fibroblast_HSC",
        "Endothelial",
        "Proliferating"
      ))
    )
  )

figB <- ggplot(
  plot_celltype_long,
  aes(x = spatial_niche, y = cell_type, fill = cell_fraction)
) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(
    aes(label = ifelse(cell_fraction >= 0.05, sprintf("%.0f%%", cell_fraction * 100), "")),
    size = 3.5,
    fontface = "bold"
  ) +
  scale_fill_gradient(
    low = "#f7fbff",
    high = "#cb181d",
    name = "Cell fraction"
  ) +
  labs(
    title = "Cell-type composition across Biba-mechanism spatial niches",
    x = NULL,
    y = NULL
  ) +
  theme_bw(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 19),
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.text.y = element_text(size = 12),
    panel.grid = element_blank(),
    legend.title = element_text(face = "bold")
  )

ggsave(
  file.path(fig_dir, "Fig12G_B_celltype_composition_across_spatial_niches.png"),
  figB,
  width = 12,
  height = 8,
  dpi = 600,
  bg = "white"
)

# -----------------------------
# 15. Figure C: Biba-high enrichment by cell type
# -----------------------------
figC_dat <- celltype_enrich %>%
  filter(
    slide_label %in% c("All", "Slide1", "Slide2"),
    cell_type != "Mixed_or_low_confidence"
  ) %>%
  mutate(
    odds_ratio_plot = pmin(odds_ratio, 8),
    cell_type = factor(
      cell_type,
      levels = rev(c(
        "Hepatocyte",
        "Cholangiocyte",
        "Inflammatory_epithelial",
        "Stress_hypoxia",
        "Macrophage_Kupffer",
        "Neutrophil",
        "T_NK",
        "Fibroblast_HSC",
        "Endothelial",
        "Proliferating"
      ))
    ),
    slide_label = factor(slide_label, levels = c("All", "Slide1", "Slide2"))
  )

figC <- ggplot(
  figC_dat,
  aes(x = odds_ratio_plot, y = cell_type)
) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50") +
  geom_point(
    aes(size = Biba_high_cells, color = neglog10FDR),
    alpha = 0.9
  ) +
  facet_wrap(~ slide_label, nrow = 1) +
  scale_color_gradient(
    low = "#f7fbff",
    high = "#cb181d",
    name = "-log10(FDR)"
  ) +
  scale_size_continuous(name = "Biba-high\ncells") +
  labs(
    title = "Cell-type enrichment in Biba-high spatial hotspots",
    x = "Odds ratio",
    y = NULL
  ) +
  theme_bw(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 19),
    strip.text = element_text(face = "bold", size = 13),
    axis.text.y = element_text(size = 12),
    panel.grid.minor = element_blank(),
    legend.title = element_text(face = "bold")
  )

ggsave(
  file.path(fig_dir, "Fig12G_C_Biba_high_celltype_enrichment.png"),
  figC,
  width = 14,
  height = 7,
  dpi = 600,
  bg = "white"
)

# -----------------------------
# 16. Figure D: integrated niche annotation
# -----------------------------
figD_dat <- niche_celltype_summary %>%
  select(
    spatial_niche,
    mean_Biba_high_fraction,
    median_Biba_score,
    top_celltypes,
    top_mechanisms,
    integrated_annotation
  ) %>%
  mutate(
    spatial_niche = factor(spatial_niche, levels = paste0("Spatial niche ", 1:20)),
    label = paste0(
      spatial_niche,
      "\n",
      integrated_annotation,
      "\nCell types: ", top_celltypes,
      "\nMechanisms: ", top_mechanisms
    )
  )

figD <- ggplot(
  figD_dat,
  aes(
    x = mean_Biba_high_fraction,
    y = spatial_niche
  )
) +
  geom_point(
    aes(size = abs(median_Biba_score), color = median_Biba_score),
    alpha = 0.9
  ) +
  geom_text(
    aes(label = integrated_annotation),
    hjust = -0.05,
    size = 3.7
  ) +
  scale_x_continuous(
    labels = scales::percent_format(accuracy = 1),
    limits = c(0, max(figD_dat$mean_Biba_high_fraction, na.rm = TRUE) * 1.55)
  ) +
  scale_color_gradient2(
    low = "#4575b4",
    mid = "white",
    high = "#d73027",
    midpoint = 0,
    name = "Median\nBiba score"
  ) +
  scale_size_continuous(name = "|Median\nBiba score|") +
  labs(
    title = "Integrated cell-type and mechanism annotation of spatial niches",
    x = "Mean fraction of Biba-high cells/grids",
    y = NULL
  ) +
  theme_bw(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 18),
    axis.text.y = element_text(size = 12),
    panel.grid.minor = element_blank(),
    legend.title = element_text(face = "bold")
  )

ggsave(
  file.path(fig_dir, "Fig12G_D_integrated_spatial_niche_annotation.png"),
  figD,
  width = 14,
  height = 7,
  dpi = 600,
  bg = "white"
)

# -----------------------------
# 17. Combined figure
# -----------------------------
fig_main <- wrap_plots(
  figA,
  figB,
  figC,
  figD,
  ncol = 1,
  heights = c(1.0, 1.1, 1.0, 0.9)
) +
  plot_annotation(
    title = "Cell-type composition validates Biba-related spatial niches",
    theme = theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 22)
    )
  )

ggsave(
  file.path(fig_dir, "Figure12G_spatial_celltype_domain_annotation.png"),
  fig_main,
  width = 16,
  height = 26,
  dpi = 600,
  bg = "white"
)

cat("\nSaved figures:\n")
cat("1.", file.path(fig_dir, "Fig12G_A_celltype_domain_map.png"), "\n")
cat("2.", file.path(fig_dir, "Fig12G_B_celltype_composition_across_spatial_niches.png"), "\n")
cat("3.", file.path(fig_dir, "Fig12G_C_Biba_high_celltype_enrichment.png"), "\n")
cat("4.", file.path(fig_dir, "Fig12G_D_integrated_spatial_niche_annotation.png"), "\n")
cat("5.", file.path(fig_dir, "Figure12G_spatial_celltype_domain_annotation.png"), "\n\n")

cat("Saved tables:\n")
cat("1.", file.path(tab_dir, "Step12G_celltype_marker_match_diagnostic.csv"), "\n")
cat("2.", file.path(tab_dir, "Step12G_cell_level_celltype_scores_and_spatial_niche.csv"), "\n")
cat("3.", file.path(tab_dir, "Step12G_grid_level_celltype_composition.csv"), "\n")
cat("4.", file.path(tab_dir, "Step12G_spatial_niche_celltype_annotation_summary.csv"), "\n")
cat("5.", file.path(tab_dir, "Step12G_Biba_high_celltype_enrichment.csv"), "\n\n")

cat("========== Step12G finished ==========\n")
cat("Finished time:", as.character(Sys.time()), "\n")