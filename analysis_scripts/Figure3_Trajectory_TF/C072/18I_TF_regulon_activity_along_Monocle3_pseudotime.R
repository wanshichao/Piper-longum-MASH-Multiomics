suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(readr)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(tibble)
  library(ggplot2)
  library(scales)
  library(Matrix)
})

# Avoid function masking
filter <- dplyr::filter
select <- dplyr::select
mutate <- dplyr::mutate
summarise <- dplyr::summarise
arrange <- dplyr::arrange
distinct <- dplyr::distinct
left_join <- dplyr::left_join
bind_rows <- dplyr::bind_rows
rename <- dplyr::rename
transmute <- dplyr::transmute
semi_join <- dplyr::semi_join
count <- dplyr::count
cat("\n========== Step18I TF/regulon activity along Monocle3 pseudotime started ==========\n")

project_dir <- Sys.getenv("BIBA_PROJECT_ROOT", unset=".")

seurat_file <- file.path(
  project_dir,
  "results/scRNA/result10A_clean_state_annotation/GSE202379_AllCells_with_clean_state.rds"
)

cell_file <- file.path(
  project_dir,
  "results/scRNA/result18D_formal_Monocle3_hepatocyte_pseudotime/tables/Step18D_Monocle3_cell_level_pseudotime_scores.csv"
)

tf_plan_file <- file.path(
  project_dir,
  "results/scRNA/result18H_formal_pseudotime_result_lock/tables/Step18H_TF_regulon_input_plan.csv"
)

out_dir <- file.path(
  project_dir,
  "results/scRNA/result18I_TF_regulon_activity_along_Monocle3_pseudotime"
)

dir.create(file.path(out_dir, "tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "text"), recursive = TRUE, showWarnings = FALSE)

if (!requireNamespace("decoupleR", quietly = TRUE)) {
  stop("Package decoupleR is required. Install with: BiocManager::install('decoupleR')")
}

if (!requireNamespace("dorothea", quietly = TRUE)) {
  stop("Package dorothea is required. Install with: BiocManager::install('dorothea')")
}

if (!file.exists(seurat_file)) stop("Missing Seurat file: ", seurat_file)
if (!file.exists(cell_file)) stop("Missing Step18D cell file: ", cell_file)
if (!file.exists(tf_plan_file)) stop("Missing Step18H TF/regulon input plan: ", tf_plan_file)

# ============================================================
# Helper functions
# ============================================================

theme_paper <- function(base_size = 12) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 4),
      plot.subtitle = element_text(size = base_size, color = "#333333"),
      axis.title = element_text(face = "bold"),
      legend.title = element_text(face = "bold"),
      axis.line = element_line(linewidth = 0.55),
      axis.ticks = element_line(linewidth = 0.45),
      strip.background = element_rect(fill = "#F0F0F0", color = "#333333"),
      strip.text = element_text(face = "bold"),
      panel.grid = element_blank()
    )
}

safe_cor <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3) return(NA_real_)
  if (length(unique(x[ok])) < 2 || length(unique(y[ok])) < 2) return(NA_real_)
  suppressWarnings(cor(x[ok], y[ok], method = "spearman"))
}

zscore_vec <- function(x) {
  if (all(is.na(x))) return(rep(NA_real_, length(x)))
  if (sd(x, na.rm = TRUE) == 0 || is.na(sd(x, na.rm = TRUE))) return(rep(0, length(x)))
  as.numeric(scale(x))
}

get_best_expression_matrix <- function(
    obj,
    assay_priority = c("SCT", "RNA"),
    layer_priority = c("data", "counts")
) {
  if (!inherits(obj, "Seurat")) {
    stop("This Step18I script currently expects a Seurat object.")
  }
  
  assays_available <- names(obj@assays)
  
  cat("\nSeurat assays available:\n")
  print(assays_available)
  
  assay_use <- assay_priority[assay_priority %in% assays_available]
  
  if (length(assay_use) == 0) {
    assay_use <- assays_available[1]
    warning("Preferred assays not found. Using first available assay: ", assay_use)
  }
  
  for (assay in assay_use) {
    layers_available <- tryCatch(
      SeuratObject::Layers(obj[[assay]]),
      error = function(e) character(0)
    )
    
    cat("\nChecking assay:", assay, "\n")
    cat("Layers detected:\n")
    print(layers_available)
    
    if (length(layers_available) > 0) {
      for (layer in layer_priority) {
        if (!(layer %in% layers_available)) next
        
        mat <- tryCatch(
          SeuratObject::LayerData(obj, assay = assay, layer = layer),
          error = function(e) NULL
        )
        
        if (!is.null(mat) && nrow(mat) > 0 && ncol(mat) > 0) {
          cat("Selected expression source:", assay, "/", layer, "\n")
          return(list(mat = mat, assay = assay, layer = layer))
        }
      }
    }
    
    for (slot_use in c("data", "counts")) {
      mat <- tryCatch(
        SeuratObject::GetAssayData(obj, assay = assay, slot = slot_use),
        error = function(e) NULL
      )
      
      if (!is.null(mat) && nrow(mat) > 0 && ncol(mat) > 0) {
        cat("Selected expression source:", assay, "/", slot_use, "\n")
        return(list(mat = mat, assay = assay, layer = slot_use))
      }
    }
  }
  
  stop("No usable Seurat expression matrix found.")
}

classify_tf <- function(tf) {
  case_when(
    tf %in% c("JUN", "JUNB", "JUND", "FOS", "FOSB", "FOSL1", "FOSL2", "ATF3", "ATF4", "DDIT3", "XBP1") ~ "Stress/AP-1/ER-stress TF",
    tf %in% c("STAT3", "RELA", "NFKB1", "NFKB2", "IRF1", "IRF7", "CEBPB", "CEBPD") ~ "Inflammatory TF",
    tf %in% c("PPARA", "PPARG", "RXRA", "HNF4A", "HNF4G", "FOXA1", "FOXA2", "FOXA3", "CEBPA", "SREBF1", "SREBF2", "NR1H4", "NR1I2", "NR1I3") ~ "Metabolic/hepatocyte TF",
    tf %in% c("SMAD2", "SMAD3", "SMAD4", "TEAD1", "TEAD2", "TEAD4", "YAP1", "KLF6") ~ "Fibrosis/remodeling TF",
    TRUE ~ "Other TF"
  )
}

# ============================================================
# Load inputs
# ============================================================

cell_tbl <- read_csv(cell_file, show_col_types = FALSE)
tf_plan <- read_csv(tf_plan_file, show_col_types = FALSE)

cat("\nLoaded Step18D cell table:", nrow(cell_tbl), "cells\n")
cat("Loaded Step18H TF/regulon input plan:", nrow(tf_plan), "rows\n")

cell_col <- intersect(c("cell", "Cell", "barcode", "cell_id"), colnames(cell_tbl))[1]
pt_col <- intersect(c("pseudotime", "monocle3_pseudotime", "Monocle3_pseudotime"), colnames(cell_tbl))[1]

if (is.na(cell_col)) stop("No cell column detected in Step18D cell table.")
if (is.na(pt_col)) stop("No pseudotime column detected in Step18D cell table.")

cell_tbl <- cell_tbl %>%
  rename(cell = all_of(cell_col), pseudotime = all_of(pt_col)) %>%
  filter(is.finite(pseudotime)) %>%
  distinct(cell, .keep_all = TRUE) %>%
  mutate(
    pseudotime_scaled = scales::rescale(pseudotime, to = c(0, 1)),
    pseudotime_decile = cut(
      pseudotime_scaled,
      breaks = seq(0, 1, length.out = 11),
      include.lowest = TRUE,
      labels = paste0("D", 1:10)
    ),
    decile_index = as.integer(str_remove(as.character(pseudotime_decile), "D"))
  )

write_csv(
  cell_tbl,
  file.path(out_dir, "tables/Step18I_cell_table_used_for_TF_activity.csv")
)

cat("\nLoading Seurat object:\n", seurat_file, "\n")
obj <- readRDS(seurat_file)
cat("Loaded Seurat object:", nrow(obj), "genes x", ncol(obj), "cells\n")

expr_source <- get_best_expression_matrix(obj)
expr_mat <- expr_source$mat
assay_used <- expr_source$assay
layer_used <- expr_source$layer

common_cells <- intersect(colnames(expr_mat), cell_tbl$cell)

cat("\nCells matched between expression matrix and Monocle3 pseudotime:", length(common_cells), "\n")

if (length(common_cells) < 1000) {
  stop("Too few cells matched between expression matrix and pseudotime table.")
}

cell_tbl <- cell_tbl %>%
  filter(cell %in% common_cells)

# ============================================================
# Load DoRothEA regulon
# ============================================================

data("dorothea_hs", package = "dorothea")
regulon <- as_tibble(dorothea_hs)

cat("\nLoaded DoRothEA human regulon rows:", nrow(regulon), "\n")
cat("DoRothEA columns:\n")
print(colnames(regulon))

if (!"confidence" %in% colnames(regulon)) {
  stop("DoRothEA regulon does not contain confidence column.")
}

regulon <- regulon %>%
  filter(confidence %in% c("A", "B", "C"))

# Robust DoRothEA column standardization.
# Avoid rename(source = tf), because some environments treat tf as an object.

regulon <- as.data.frame(regulon, stringsAsFactors = FALSE)

if ("tf" %in% colnames(regulon) && !"source" %in% colnames(regulon)) {
  colnames(regulon)[colnames(regulon) == "tf"] <- "source"
}

if (!"source" %in% colnames(regulon)) {
  stop("No TF/source column found in DoRothEA regulon. Columns are: ",
       paste(colnames(regulon), collapse = ", "))
}

if (!"target" %in% colnames(regulon)) {
  stop("No target column found in DoRothEA regulon. Columns are: ",
       paste(colnames(regulon), collapse = ", "))
}

if (!"mor" %in% colnames(regulon)) {
  regulon$mor <- 1
}

if (!"confidence" %in% colnames(regulon)) {
  regulon$confidence <- NA_character_
}

regulon <- regulon %>%
  as_tibble() %>%
  dplyr::transmute(
    source = toupper(as.character(.data$source)),
    target = toupper(as.character(.data$target)),
    mor = as.numeric(.data$mor),
    confidence = as.character(.data$confidence)
  ) %>%
  dplyr::filter(
    !is.na(source),
    !is.na(target),
    source != "",
    target != ""
  ) %>%
  dplyr::distinct(source, target, .keep_all = TRUE)

cat("DoRothEA A-C regulon rows after cleaning:", nrow(regulon), "\n")
cat("TFs in regulon:", n_distinct(regulon$source), "\n")

# ============================================================
# Prepare expression matrix for regulon scoring
# ============================================================

gene_map <- tibble(
  gene_original = rownames(expr_mat),
  gene_upper = toupper(rownames(expr_mat))
) %>%
  distinct(gene_upper, .keep_all = TRUE)

regulon <- regulon %>%
  semi_join(gene_map, by = c("target" = "gene_upper"))

tf_coverage <- regulon %>%
  dplyr::group_by(source) %>%
  dplyr::summarise(
    n_targets_available = dplyr::n(),
    .groups = "drop"
  ) %>%
  dplyr::arrange(dplyr::desc(n_targets_available))

write_csv(
  tf_coverage,
  file.path(out_dir, "tables/Step18I_dorothea_TF_target_coverage.csv")
)

cat("\nTop TF coverage after expression matching:\n")
print(head(tf_coverage, 20))

regulon_targets_original <- gene_map %>%
  filter(gene_upper %in% regulon$target) %>%
  pull(gene_original)

expr_use <- expr_mat[regulon_targets_original, common_cells, drop = FALSE]
rownames(expr_use) <- gene_map$gene_upper[match(rownames(expr_use), gene_map$gene_original)]

# If using counts, log-normalize for activity scoring
if (layer_used == "counts") {
  lib_size <- Matrix::colSums(expr_mat[, common_cells, drop = FALSE])
  lib_size[lib_size == 0] <- 1
  expr_use <- t(t(expr_use) / lib_size * 10000)
  expr_use <- log1p(expr_use)
}

# Average expression by Monocle3 pseudotime decile
cell_by_decile <- split(cell_tbl$cell, cell_tbl$pseudotime_decile)
cell_by_decile <- cell_by_decile[paste0("D", 1:10)]
cell_by_decile <- cell_by_decile[lengths(cell_by_decile) > 0]

avg_list <- lapply(names(cell_by_decile), function(dec) {
  cells_dec <- intersect(cell_by_decile[[dec]], colnames(expr_use))
  Matrix::rowMeans(expr_use[, cells_dec, drop = FALSE])
})

avg_mat <- do.call(cbind, avg_list)
colnames(avg_mat) <- names(cell_by_decile)

cat("\nPseudobulk expression matrix for decoupleR:", nrow(avg_mat), "genes x", ncol(avg_mat), "pseudotime deciles\n")

write_csv(
  as_tibble(avg_mat, rownames = "gene"),
  file.path(out_dir, "tables/Step18I_pseudotime_decile_average_expression_for_regulon.csv")
)

# ============================================================
# Run decoupleR ULM
# ============================================================

cat("\nRunning decoupleR::run_ulm using DoRothEA A-C regulons...\n")

ulm_res <- decoupleR::run_ulm(
  mat = avg_mat,
  network = regulon,
  .source = "source",
  .target = "target",
  .mor = "mor",
  minsize = 5
)

ulm_res <- as_tibble(ulm_res)

cat("decoupleR result columns:\n")
print(colnames(ulm_res))

source_col <- intersect(c("source", "tf", "regulator"), colnames(ulm_res))[1]
condition_col <- intersect(c("condition", "sample", "contrast"), colnames(ulm_res))[1]
score_col <- intersect(c("score", "statistic", "ulm"), colnames(ulm_res))[1]
pval_col <- intersect(c("p_value", "pvalue", "pval"), colnames(ulm_res))[1]

if (is.na(source_col)) stop("Cannot detect TF/source column in decoupleR output.")
if (is.na(condition_col)) stop("Cannot detect condition/sample column in decoupleR output.")
if (is.na(score_col)) stop("Cannot detect score column in decoupleR output.")

tf_activity <- ulm_res %>%
  dplyr::transmute(
    TF = toupper(as.character(.data[[source_col]])),
    pseudotime_decile = as.character(.data[[condition_col]]),
    activity_score = as.numeric(.data[[score_col]]),
    p_value = if (!is.na(pval_col)) as.numeric(.data[[pval_col]]) else NA_real_
  ) %>%
  dplyr::mutate(
    decile_index = as.integer(stringr::str_remove(pseudotime_decile, "D")),
    pseudotime_decile = factor(
      pseudotime_decile,
      levels = paste0("D", 1:10)
    ),
    TF_class = classify_tf(TF)
  ) %>%
  dplyr::arrange(TF, decile_index) %>%
  dplyr::group_by(TF) %>%
  dplyr::mutate(activity_z = zscore_vec(activity_score)) %>%
  dplyr::ungroup()

write_csv(
  tf_activity,
  file.path(out_dir, "tables/Step18I_TF_regulon_activity_by_pseudotime_decile.csv")
)

# ============================================================
# TF trend audit
# ============================================================

tf_trend <- tf_activity %>%
  group_by(TF, TF_class) %>%
  summarise(
    n_deciles = sum(is.finite(activity_score)),
    mean_activity = mean(activity_score, na.rm = TRUE),
    dynamic_range = max(activity_score, na.rm = TRUE) - min(activity_score, na.rm = TRUE),
    dynamic_range_z = max(activity_z, na.rm = TRUE) - min(activity_z, na.rm = TRUE),
    spearman_rho = safe_cor(decile_index, activity_score),
    min_p_value = suppressWarnings(min(p_value, na.rm = TRUE)),
    peak_decile = pseudotime_decile[which.max(activity_score)][1],
    trough_decile = pseudotime_decile[which.min(activity_score)][1],
    .groups = "drop"
  ) %>%
  mutate(
    min_p_value = ifelse(is.infinite(min_p_value), NA_real_, min_p_value),
    peak_phase = case_when(
      peak_decile %in% c("D1", "D2", "D3") ~ "Early",
      peak_decile %in% c("D4", "D5", "D6", "D7") ~ "Middle",
      peak_decile %in% c("D8", "D9", "D10") ~ "Late",
      TRUE ~ "Unclear"
    ),
    trend_class = case_when(
      abs(spearman_rho) >= 0.5 & spearman_rho > 0 ~ "Strongly increasing",
      abs(spearman_rho) >= 0.5 & spearman_rho < 0 ~ "Strongly decreasing",
      abs(spearman_rho) >= 0.3 & spearman_rho > 0 ~ "Moderately increasing",
      abs(spearman_rho) >= 0.3 & spearman_rho < 0 ~ "Moderately decreasing",
      peak_phase == "Early" ~ "Early-enriched / non-monotonic",
      peak_phase == "Middle" ~ "Middle-enriched / non-monotonic",
      peak_phase == "Late" ~ "Late-enriched / non-monotonic",
      TRUE ~ "Weak or non-monotonic"
    )
  ) %>%
  left_join(tf_coverage, by = c("TF" = "source")) %>%
  arrange(TF_class, desc(dynamic_range_z))

write_csv(
  tf_trend,
  file.path(out_dir, "tables/Step18I_TF_regulon_pseudotime_trend_audit.csv")
)

cat("\nTF regulon pseudotime trend audit, selected classes:\n")
print(
  tf_trend %>%
    filter(TF_class != "Other TF") %>%
    arrange(TF_class, desc(dynamic_range_z)) %>%
    select(TF, TF_class, n_targets_available, spearman_rho, peak_decile, trend_class) %>%
    head(50),
  n = 50
)

# ============================================================
# Select manuscript-relevant TFs
# ============================================================

tf_plan_genes <- tf_plan %>%
  filter(input_type == "Candidate target gene") %>%
  pull(input_name) %>%
  toupper() %>%
  unique()

priority_tfs <- unique(c(
  tf_plan_genes,
  "JUN", "FOS", "JUNB", "FOSL1", "FOSL2",
  "ATF3", "ATF4", "XBP1", "DDIT3",
  "STAT3", "RELA", "NFKB1", "CEBPB", "CEBPD",
  "PPARA", "RXRA", "HNF4A", "FOXA1", "FOXA2", "CEBPA",
  "SMAD3", "SMAD4", "TEAD1", "KLF6"
))

available_priority_tfs <- intersect(priority_tfs, unique(tf_activity$TF))

manuscript_core_tfs <- c(
  "HNF4A", "FOXA2", "CEBPA", "PPARA", "RXRA",
  "JUN", "FOS", "JUNB", "ATF3", "ATF4", "XBP1",
  "STAT3", "RELA", "NFKB1", "CEBPB",
  "SMAD3"
)

top_dynamic_tfs <- tf_trend %>%
  dplyr::filter(n_targets_available >= 5) %>%
  dplyr::arrange(dplyr::desc(dynamic_range_z)) %>%
  dplyr::slice_head(n = 12) %>%
  dplyr::pull(TF)

selected_tfs <- unique(c(
  manuscript_core_tfs,
  intersect(available_priority_tfs, manuscript_core_tfs),
  top_dynamic_tfs
))

selected_tfs <- intersect(selected_tfs, unique(tf_activity$TF))

selected_tf_tbl <- tf_trend %>%
  filter(TF %in% selected_tfs) %>%
  mutate(
    selection_reason = case_when(
      TF %in% available_priority_tfs & TF %in% top_dynamic_tfs ~ "Priority TF and top dynamic TF",
      TF %in% available_priority_tfs ~ "Priority TF from Step18H mechanism/target plan",
      TF %in% top_dynamic_tfs ~ "Top dynamic TF along pseudotime",
      TRUE ~ "Selected"
    )
  ) %>%
  arrange(TF_class, desc(dynamic_range_z))

write_csv(
  selected_tf_tbl,
  file.path(out_dir, "tables/Step18I_selected_TFs_for_manuscript_interpretation.csv")
)

cat("\nSelected TFs for manuscript/regulon interpretation:\n")
print(selected_tf_tbl %>% select(TF, TF_class, selection_reason, spearman_rho, peak_decile, trend_class), n = 80)

# ============================================================
# Figures
# ============================================================

class_cols <- c(
  "Stress/AP-1/ER-stress TF" = "#B33A3A",
  "Inflammatory TF" = "#D77A61",
  "Metabolic/hepatocyte TF" = "#C77C35",
  "Fibrosis/remodeling TF" = "#7E63B6",
  "Other TF" = "#A9B7C8"
)

selected_order <- selected_tf_tbl %>%
  mutate(class_order = case_when(
    TF_class == "Metabolic/hepatocyte TF" ~ 1,
    TF_class == "Stress/AP-1/ER-stress TF" ~ 2,
    TF_class == "Inflammatory TF" ~ 3,
    TF_class == "Fibrosis/remodeling TF" ~ 4,
    TRUE ~ 5
  )) %>%
  arrange(class_order, desc(dynamic_range_z)) %>%
  pull(TF)

plot_activity <- tf_activity %>%
  filter(TF %in% selected_order) %>%
  mutate(
    TF = factor(TF, levels = rev(selected_order)),
    TF_class = factor(TF_class, levels = names(class_cols))
  )

p_heat <- ggplot(
  plot_activity,
  aes(x = pseudotime_decile, y = TF)
) +
  geom_point(
    aes(size = abs(activity_z), fill = activity_z),
    shape = 21,
    color = "white",
    stroke = 0.35
  ) +
  scale_x_discrete(limits = paste0("D", 1:10), drop = FALSE) +
  scale_fill_gradient2(
    low = "#3B6FB6",
    mid = "#F7F7F7",
    high = "#C33A32",
    midpoint = 0,
    limits = c(-2.2, 2.2),
    oob = scales::squish,
    name = "TF activity\nz"
  ) +
  scale_size_continuous(
    range = c(1.1, 5.8),
    name = "|z|"
  ) +
  labs(
    title = "TF regulon activity along Monocle3 pseudotime",
    subtitle = "DoRothEA A-C regulons scored by decoupleR ULM on pseudotime-decile pseudobulk profiles",
    x = "Monocle3 pseudotime decile",
    y = "Transcription factor"
  ) +
  theme_paper(12) +
  theme(
    legend.position = "right",
    axis.text.x = element_text(angle = 0)
  )

ggsave(
  file.path(out_dir, "figures/Fig18I_A_TF_regulon_activity_dot_heatmap.png"),
  p_heat,
  width = 9.2,
  height = 7.2,
  dpi = 300,
  bg = "white"
)

ggsave(
  file.path(out_dir, "figures/Fig18I_A_TF_regulon_activity_dot_heatmap.pdf"),
  p_heat,
  width = 9.2,
  height = 7.2,
  bg = "white"
)

main_tfs <- intersect(
  c("JUN", "FOS", "ATF3", "ATF4", "XBP1", "STAT3", "RELA", "NFKB1", "CEBPB", "PPARA", "HNF4A", "RXRA", "SMAD3"),
  unique(tf_activity$TF)
)

if (length(main_tfs) >= 4) {
  p_line_data <- tf_activity %>%
    filter(TF %in% main_tfs) %>%
    mutate(
      TF = factor(TF, levels = main_tfs),
      TF_class = factor(TF_class, levels = names(class_cols))
    )
  
  p_line <- ggplot(
    p_line_data,
    aes(x = decile_index, y = activity_z, color = TF_class)
  ) +
    geom_hline(yintercept = 0, color = "#D9D9D9", linewidth = 0.45) +
    geom_line(linewidth = 0.75, alpha = 0.88) +
    geom_point(size = 2.0, alpha = 0.95) +
    facet_wrap(~ TF, ncol = 4) +
    scale_color_manual(values = class_cols, name = "TF class") +
    scale_x_continuous(
      breaks = 1:10,
      labels = paste0("D", 1:10)
    ) +
    labs(
      title = "Priority TF regulon trajectories across Monocle3 pseudotime",
      subtitle = "Activity values are z-scored within each TF across pseudotime deciles",
      x = "Monocle3 pseudotime decile",
      y = "TF activity z"
    ) +
    theme_paper(12) +
    theme(
      legend.position = "right",
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
  
  ggsave(
    file.path(out_dir, "figures/Fig18I_B_priority_TF_regulon_trajectories.png"),
    p_line,
    width = 10.0,
    height = 6.5,
    dpi = 300,
    bg = "white"
  )
  
  ggsave(
    file.path(out_dir, "figures/Fig18I_B_priority_TF_regulon_trajectories.pdf"),
    p_line,
    width = 10.0,
    height = 6.5,
    bg = "white"
  )
}

trend_plot <- tf_trend %>%
  filter(TF %in% selected_order) %>%
  mutate(
    TF = factor(TF, levels = rev(selected_order)),
    TF_class = factor(TF_class, levels = names(class_cols))
  )

p_trend <- ggplot(
  trend_plot,
  aes(x = spearman_rho, y = TF)
) +
  geom_vline(xintercept = 0, color = "#D9D9D9", linewidth = 0.55) +
  geom_point(
    aes(size = dynamic_range_z, fill = TF_class),
    shape = 21,
    color = "white",
    stroke = 0.55,
    alpha = 0.96
  ) +
  scale_fill_manual(values = class_cols, name = "TF class") +
  scale_size_continuous(range = c(1.5, 7.5), name = "Dynamic\nrange z") +
  labs(
    title = "Pseudotime association of TF regulon activity",
    subtitle = "Point position shows Spearman correlation between TF activity and Monocle3 pseudotime",
    x = "Spearman rho with pseudotime",
    y = "Transcription factor"
  ) +
  theme_paper(12) +
  theme(
    legend.position = "right"
  )

ggsave(
  file.path(out_dir, "figures/Fig18I_C_TF_regulon_pseudotime_association_audit.png"),
  p_trend,
  width = 8.8,
  height = 7.0,
  dpi = 300,
  bg = "white"
)

ggsave(
  file.path(out_dir, "figures/Fig18I_C_TF_regulon_pseudotime_association_audit.pdf"),
  p_trend,
  width = 8.8,
  height = 7.0,
  bg = "white"
)

# ============================================================
# Interpretation text
# ============================================================

top_lines <- selected_tf_tbl %>%
  arrange(TF_class, desc(dynamic_range_z)) %>%
  mutate(
    line = paste0(
      TF,
      " [",
      TF_class,
      "]: ",
      trend_class,
      ", peak=",
      peak_decile,
      ", rho=",
      round(spearman_rho, 3),
      ", available regulon targets=",
      n_targets_available
    )
  ) %>%
  pull(line)

writeLines(
  c(
    "Step18I TF/regulon activity along Monocle3 pseudotime",
    "",
    paste0("Expression source: ", assay_used, " / ", layer_used),
    "Regulon source: DoRothEA human regulons, confidence A-C",
    "Activity method: decoupleR ULM on pseudotime-decile pseudobulk expression profiles",
    "",
    "Interpretation rule:",
    "These results estimate TF regulon activity along formal Monocle3 pseudotime. They should be interpreted as regulatory-state evidence, not as experimental TF perturbation.",
    "",
    "Selected TF/regulon trends:",
    top_lines,
    "",
    "Recommended manuscript use:",
    "Use Fig18I_A as the compact TF/regulon activity map.",
    "Use Fig18I_B only if priority TF trajectories are smooth and biologically interpretable.",
    "Use Fig18I_C as an audit panel for monotonic/non-monotonic TF activity association.",
    "",
    "Connection to locked pseudotime interpretation:",
    "Step18H locked the pseudotime interpretation as early-to-intermediate Biba activity enrichment with phase-associated mechanism dynamics. Step18I should therefore be used to identify regulators consistent with metabolic, stress/AP-1, inflammatory, or remodeling phases rather than to claim a single linear TF program."
  ),
  file.path(out_dir, "text/Step18I_TF_regulon_pseudotime_interpretation.txt")
)

cat("\nSaved Step18I outputs to:\n", out_dir, "\n")
cat("\nKey outputs:\n")
cat("1. tables/Step18I_TF_regulon_activity_by_pseudotime_decile.csv\n")
cat("2. tables/Step18I_TF_regulon_pseudotime_trend_audit.csv\n")
cat("3. tables/Step18I_selected_TFs_for_manuscript_interpretation.csv\n")
cat("4. figures/Fig18I_A_TF_regulon_activity_dot_heatmap.png/pdf\n")
cat("5. figures/Fig18I_B_priority_TF_regulon_trajectories.png/pdf\n")
cat("6. figures/Fig18I_C_TF_regulon_pseudotime_association_audit.png/pdf\n")
cat("7. text/Step18I_TF_regulon_pseudotime_interpretation.txt\n")

cat("\n========== Step18I finished ==========\n")
cat("Finished time:", as.character(Sys.time()), "\n")