# ============================================================
# Step12C: Spatial Biba hotspot colocalization
# Fixed version: force GLOBAL spatial coordinates
# Project: Biba MASH Project
# ============================================================

rm(list = ls())
options(stringsAsFactors = FALSE)
set.seed(123)

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
  library(ggplot2)
  library(data.table)
})

has_patchwork <- requireNamespace("patchwork", quietly = TRUE)

cat("\n========== Step12C spatial Biba hotspot colocalization started ==========\n")

# -----------------------------
# 0. Paths
# -----------------------------

project_dir <- Sys.getenv("BIBA_PROJECT_ROOT", unset=".")
spatial_dir <- file.path(project_dir, "data/spatial_GSE292268/GSE292268_RAW")
target_dir  <- file.path(project_dir, "data/bulk_signatures")

outdir <- file.path(project_dir, "results/spatial/result12C_Biba_hotspot_colocalization")
figdir <- file.path(outdir, "figures")
tabdir <- file.path(outdir, "tables")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)
dir.create(tabdir, recursive = TRUE, showWarnings = FALSE)

cat("Project dir:", project_dir, "\n")
cat("Spatial dir:", spatial_dir, "\n")
cat("Target dir:", target_dir, "\n")
cat("Output dir:", outdir, "\n\n")

# -----------------------------
# 1. Utility functions
# -----------------------------

clean_symbols <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x <- gsub("^['\"]|['\"]$", "", x)
  x <- toupper(x)
  x <- x[!is.na(x) & x != "" & x != "NA"]
  unique(x)
}

read_gene_table <- function(file) {
  if (!file.exists(file)) {
    warning("File not found: ", file)
    return(character(0))
  }
  
  ext <- tolower(tools::file_ext(file))
  
  if (ext %in% c("txt", "tsv")) {
    x <- readLines(file, warn = FALSE)
    x <- unlist(strsplit(x, "[,;\\s]+"))
    return(clean_symbols(x))
  }
  
  df <- tryCatch(
    readr::read_csv(file, show_col_types = FALSE),
    error = function(e) {
      tryCatch(
        read.csv(file, check.names = FALSE),
        error = function(e2) NULL
      )
    }
  )
  
  if (is.null(df) || nrow(df) == 0) return(character(0))
  
  candidate_cols <- c(
    "Gene", "gene", "GENE",
    "Symbol", "symbol", "SYMBOL",
    "gene_symbol", "GeneSymbol", "target", "Target",
    "TargetGene", "target_gene", "Biba_target"
  )
  
  hit <- intersect(candidate_cols, colnames(df))
  
  if (length(hit) > 0) {
    return(clean_symbols(df[[hit[1]]]))
  }
  
  char_cols <- colnames(df)[sapply(df, function(x) is.character(x) || is.factor(x))]
  
  if (length(char_cols) == 0) {
    return(character(0))
  }
  
  clean_symbols(df[[char_cols[1]]])
}

save_plot <- function(p, name, width, height, dpi = 300) {
  png_file <- file.path(figdir, paste0(name, ".png"))
  pdf_file <- file.path(figdir, paste0(name, ".pdf"))
  
  ggsave(
    filename = png_file,
    plot = p,
    width = width,
    height = height,
    dpi = dpi,
    bg = "white",
    limitsize = FALSE
  )
  
  ggsave(
    filename = pdf_file,
    plot = p,
    width = width,
    height = height,
    bg = "white",
    limitsize = FALSE
  )
  
  cat("Saved:", png_file, "\n")
}

theme_spatial <- function(base_size = 12) {
  theme_void(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = base_size + 6),
      strip.text = element_text(face = "bold", size = base_size + 2),
      legend.title = element_text(face = "bold"),
      legend.text = element_text(size = base_size),
      legend.position = "right",
      aspect.ratio = 1
    )
}

theme_clean <- function(base_size = 12) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0, size = base_size + 6),
      axis.title = element_text(face = "bold", size = base_size + 2),
      axis.text = element_text(color = "black", size = base_size),
      strip.background = element_rect(fill = "grey92", color = "grey55"),
      strip.text = element_text(face = "bold", color = "black"),
      legend.title = element_text(face = "bold"),
      panel.grid.major = element_line(color = "grey90", linewidth = 0.3),
      panel.grid.minor = element_blank()
    )
}

sample_by_group <- function(df, group_col, max_per_group = 30000) {
  sp <- split(df, df[[group_col]])
  out <- lapply(sp, function(x) {
    if (nrow(x) > max_per_group) {
      x[sample(seq_len(nrow(x)), max_per_group), , drop = FALSE]
    } else {
      x
    }
  })
  bind_rows(out)
}

sample_by_two_groups <- function(df, group_cols, max_per_group = 3000) {
  key <- interaction(df[, group_cols, drop = FALSE], drop = TRUE)
  sp <- split(df, key)
  out <- lapply(sp, function(x) {
    if (nrow(x) > max_per_group) {
      x[sample(seq_len(nrow(x)), max_per_group), , drop = FALSE]
    } else {
      x
    }
  })
  bind_rows(out)
}

p_to_star <- function(p) {
  ifelse(
    is.na(p), "",
    ifelse(p < 0.001, "***",
           ifelse(p < 0.01, "**",
                  ifelse(p < 0.05, "*", "")))
  )
}

# -----------------------------
# 2. Load Biba target sets
# -----------------------------

target_sets <- list()

target_sets$Biba_total <- read_gene_table(
  file.path(target_dir, "biba_core_targets2.txt")
)

target_sets$Biba_NASH <- read_gene_table(
  file.path(target_dir, "Result2_Biba_NASH_disease_state_signature.csv")
)

target_sets$Biba_fibrosis <- read_gene_table(
  file.path(target_dir, "Result2_Biba_fibrosis_progression_signature.csv")
)

target_sets$Biba_liver_candidate <- read_gene_table(
  file.path(target_dir, "Result2_Biba_liver_bulk_candidate_targets_summary.csv")
)

step8_priority_file <- file.path(
  project_dir,
  "results/scRNA/result8_step8_Biba_leading_edge_mechanism/tables/Step8_prioritized_Biba_targets_clean.csv"
)

if (file.exists(step8_priority_file)) {
  target_sets$Biba_prioritized_Step8 <- read_gene_table(step8_priority_file)
} else {
  warning("Step8 prioritized target table not found. Using Biba_total as fallback.")
  target_sets$Biba_prioritized_Step8 <- target_sets$Biba_total
}

# Reorder
target_sets <- target_sets[c(
  "Biba_total",
  "Biba_prioritized_Step8",
  "Biba_NASH",
  "Biba_fibrosis",
  "Biba_liver_candidate"
)]

cat("Loaded Biba target sets:\n")
print(sapply(target_sets, length))
cat("\n")

# -----------------------------
# 3. Define mechanism modules
# -----------------------------

mechanism_modules <- list(
  TGFB_fibrosis_remodeling = clean_symbols(c(
    "TGFB1", "TGFB2", "TGFB3", "TGFBR1", "TGFBR2",
    "SMAD2", "SMAD3", "SMAD4", "SMAD7",
    "COL1A1", "COL1A2", "COL3A1", "COL4A1",
    "FN1", "ACTA2", "VIM", "MMP2", "MMP9",
    "TIMP1", "TIMP2", "CTGF", "SERPINE1", "LOXL2"
  )),
  
  Stress_apoptosis = clean_symbols(c(
    "BCL2", "BAX", "CASP3", "CASP8", "CASP9",
    "TP53", "MDM2", "JUN", "FOS", "HIF1A",
    "NFKB1", "NFKBIA", "DDIT3", "ATF3", "ERN1",
    "XBP1", "HSPA5"
  )),
  
  Lipid_bile_metabolism = clean_symbols(c(
    "PPARG", "PPARA", "SREBF1", "SREBF2",
    "CYP7A1", "CYP27A1", "CYP2C19", "CYP3A4",
    "ABCB11", "ABCC2", "SLC10A1", "SLCO1B1",
    "FABP1", "APOA1", "APOB", "LDLR",
    "INSIG1", "HMGCR", "HMGCS1", "CYP1A2", "CYP2E1"
  )),
  
  Inflammation_STAT3_NFKB = clean_symbols(c(
    "STAT3", "IL6", "IL6R", "IL1B", "TNF",
    "NFKB1", "RELA", "NFKBIA", "CXCL8", "CCL2",
    "JUN", "FOS", "PTGS2", "SOCS3", "ICAM1"
  )),
  
  APP_CD74_axis = clean_symbols(c(
    "APP", "CD74", "HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1"
  )),
  
  EGFR_AREG_axis = clean_symbols(c(
    "EGFR", "TGFA", "AREG", "ERBB2", "ERBB3", "MAPK1", "MAPK3", "JUN"
  )),
  
  ICAM_axis = clean_symbols(c(
    "ICAM1", "ITGAL", "ITGAM", "ITGAX", "ITGB2", "ITGB1"
  )),
  
  CXCL12_ACKR3_axis = clean_symbols(c(
    "CXCL12", "CXCR4", "ACKR3", "CXCR7"
  )),
  
  Macrophage_module = clean_symbols(c(
    "CD68", "CD14", "LST1", "C1QA", "C1QB", "C1QC",
    "MARCO", "MSR1", "CD163", "FCGR3A", "TYROBP"
  )),
  
  Neutrophil_module = clean_symbols(c(
    "S100A8", "S100A9", "FCGR3B", "CSF3R", "CXCR2",
    "ITGAM", "ITGB2", "MPO", "ELANE", "LCN2"
  ))
)

cat("Defined mechanism modules:\n")
print(sapply(mechanism_modules, length))
cat("\n")

# -----------------------------
# 4. Assay and score functions
# -----------------------------

get_assay_matrix <- function(obj) {
  assays <- Seurat::Assays(obj)
  assay_use <- if ("RNA" %in% assays) "RNA" else assays[1]
  
  cat("Using assay:", assay_use, "\n")
  
  mat <- tryCatch(
    Seurat::GetAssayData(obj, assay = assay_use, layer = "data"),
    error = function(e) NULL
  )
  
  if (is.null(mat) || nrow(mat) == 0) {
    mat <- tryCatch(
      Seurat::GetAssayData(obj, assay = assay_use, slot = "data"),
      error = function(e) NULL
    )
  }
  
  if (is.null(mat) || nrow(mat) == 0 || Matrix::nnzero(mat) == 0) {
    mat <- tryCatch(
      Seurat::GetAssayData(obj, assay = assay_use, layer = "counts"),
      error = function(e) NULL
    )
    
    if (is.null(mat) || nrow(mat) == 0) {
      mat <- Seurat::GetAssayData(obj, assay = assay_use, slot = "counts")
    }
    
    if (inherits(mat, "sparseMatrix")) {
      mat@x <- log1p(mat@x)
    } else {
      mat <- log1p(mat)
    }
  }
  
  list(mat = mat, assay = assay_use)
}

module_score_from_matrix <- function(expr_mat, genes_upper) {
  genes_upper <- clean_symbols(genes_upper)
  rn_upper <- clean_symbols(rownames(expr_mat))
  
  # clean_symbols() removes duplicates and can change length, so keep direct uppercase vector
  rn_upper_full <- toupper(trimws(rownames(expr_mat)))
  
  idx <- which(rn_upper_full %in% genes_upper)
  matched <- unique(rn_upper_full[idx])
  
  if (length(idx) == 0) {
    return(list(
      score = rep(NA_real_, ncol(expr_mat)),
      matched_genes = character(0)
    ))
  }
  
  sub <- expr_mat[idx, , drop = FALSE]
  
  if (inherits(sub, "sparseMatrix")) {
    sub <- as.matrix(sub)
  }
  
  sub <- matrix(as.numeric(sub), nrow = nrow(sub), ncol = ncol(sub),
                dimnames = dimnames(sub))
  
  row_mean <- rowMeans(sub, na.rm = TRUE)
  row_sd <- apply(sub, 1, sd, na.rm = TRUE)
  
  keep <- is.finite(row_sd) & row_sd > 0
  
  if (sum(keep) == 0) {
    return(list(
      score = rep(0, ncol(expr_mat)),
      matched_genes = matched
    ))
  }
  
  sub <- sub[keep, , drop = FALSE]
  row_mean <- row_mean[keep]
  row_sd <- row_sd[keep]
  
  z <- sweep(sub, 1, row_mean, "-")
  z <- sweep(z, 1, row_sd, "/")
  z[!is.finite(z)] <- 0
  
  score <- colMeans(z, na.rm = TRUE)
  
  list(
    score = as.numeric(score),
    matched_genes = matched
  )
}

# -----------------------------
# 5. Fixed GLOBAL coordinate extraction
# -----------------------------

extract_slide_tag <- function(slide_id) {
  if (grepl("Slide1", slide_id, ignore.case = TRUE)) return("Slide1")
  if (grepl("Slide2", slide_id, ignore.case = TRUE)) return("Slide2")
  stop("Cannot detect Slide1/Slide2 from slide id: ", slide_id)
}

best_match_external_coord <- function(obj, coord_df, x_col, y_col, coord_key_candidates) {
  
  meta <- obj@meta.data
  meta$cell_barcode <- rownames(meta)
  
  seurat_keys <- list(
    rowname = meta$cell_barcode
  )
  
  possible_meta_keys <- c("cell", "cell_id", "cell_ID", "CellID", "cellID")
  possible_meta_keys <- intersect(possible_meta_keys, colnames(meta))
  
  for (k in possible_meta_keys) {
    seurat_keys[[k]] <- as.character(meta[[k]])
  }
  
  coord_key_candidates <- intersect(coord_key_candidates, colnames(coord_df))
  
  best <- NULL
  best_n <- -1
  best_info <- NULL
  
  for (skey in names(seurat_keys)) {
    map_df <- data.frame(
      cell_barcode = meta$cell_barcode,
      match_key = as.character(seurat_keys[[skey]]),
      stringsAsFactors = FALSE
    )
    
    map_df <- map_df[!is.na(map_df$match_key) & map_df$match_key != "", , drop = FALSE]
    map_df <- map_df[!duplicated(map_df$match_key), , drop = FALSE]
    
    for (ckey in coord_key_candidates) {
      tmp <- coord_df[, c(ckey, x_col, y_col), drop = FALSE]
      colnames(tmp) <- c("match_key", "spatial_x", "spatial_y")
      
      tmp$match_key <- as.character(tmp$match_key)
      tmp$spatial_x <- as.numeric(tmp$spatial_x)
      tmp$spatial_y <- as.numeric(tmp$spatial_y)
      
      tmp <- tmp[!is.na(tmp$match_key) & tmp$match_key != "" &
                   !is.na(tmp$spatial_x) & !is.na(tmp$spatial_y), , drop = FALSE]
      
      tmp <- tmp %>%
        dplyr::group_by(match_key) %>%
        dplyr::summarise(
          spatial_x = mean(spatial_x, na.rm = TRUE),
          spatial_y = mean(spatial_y, na.rm = TRUE),
          .groups = "drop"
        )
      
      merged <- suppressWarnings(
        merge(map_df, tmp, by = "match_key", all = FALSE)
      )
      
      n_match <- length(unique(merged$cell_barcode))
      
      if (n_match > best_n) {
        best_n <- n_match
        best <- merged %>%
          dplyr::select(cell_barcode, spatial_x, spatial_y) %>%
          dplyr::distinct(cell_barcode, .keep_all = TRUE)
        best_info <- paste0("Seurat key=", skey, "; coordinate key=", ckey)
      }
    }
  }
  
  list(
    coord = best,
    n_match = best_n,
    match_info = best_info
  )
}

get_global_coordinates <- function(obj, slide_id, spatial_dir) {
  
  cat("Extracting GLOBAL coordinates for:", slide_id, "\n")
  
  meta <- obj@meta.data
  n_cell <- ncol(obj)
  slide_tag <- extract_slide_tag(slide_id)
  
  # ------------------------------------------------------------
  # 1. Best: external metadata CenterX_global_px / CenterY_global_px
  # ------------------------------------------------------------
  metadata_file <- list.files(
    spatial_dir,
    pattern = paste0(slide_tag, "_metadata_file\\.csv\\.gz$"),
    full.names = TRUE
  )
  
  if (length(metadata_file) == 1) {
    cat("Trying metadata global px coordinates:\n", metadata_file, "\n")
    
    md_raw <- tryCatch(
      readr::read_csv(metadata_file, show_col_types = FALSE),
      error = function(e) NULL
    )
    
    if (!is.null(md_raw) &&
        all(c("CenterX_global_px", "CenterY_global_px") %in% colnames(md_raw))) {
      
      m <- best_match_external_coord(
        obj = obj,
        coord_df = md_raw,
        x_col = "CenterX_global_px",
        y_col = "CenterY_global_px",
        coord_key_candidates = c("cell", "cell_id", "cell_ID", "CellID", "cellID")
      )
      
      cat("Matched metadata global coordinates:", m$n_match, "/", n_cell, "\n")
      cat("Match mode:", m$match_info, "\n")
      
      if (!is.null(m$coord) && m$n_match > 0.8 * n_cell) {
        return(list(
          coord = m$coord,
          source = paste0("metadata_global_px:", basename(metadata_file)),
          match_info = m$match_info,
          matched_cells = m$n_match
        ))
      }
    }
  }
  
  # ------------------------------------------------------------
  # 2. Second: polygons x_global_px / y_global_px
  # ------------------------------------------------------------
  polygon_file <- list.files(
    spatial_dir,
    pattern = paste0(slide_tag, "_polygons\\.csv\\.gz$"),
    full.names = TRUE
  )
  
  if (length(polygon_file) == 1) {
    cat("Trying polygon global px coordinates:\n", polygon_file, "\n")
    
    poly_raw <- tryCatch(
      readr::read_csv(polygon_file, show_col_types = FALSE),
      error = function(e) NULL
    )
    
    if (!is.null(poly_raw) &&
        all(c("x_global_px", "y_global_px") %in% colnames(poly_raw))) {
      
      m <- best_match_external_coord(
        obj = obj,
        coord_df = poly_raw,
        x_col = "x_global_px",
        y_col = "y_global_px",
        coord_key_candidates = c("cell", "cellID", "cell_id", "cell_ID", "CellID")
      )
      
      cat("Matched polygon global coordinates:", m$n_match, "/", n_cell, "\n")
      cat("Match mode:", m$match_info, "\n")
      
      if (!is.null(m$coord) && m$n_match > 0.8 * n_cell) {
        return(list(
          coord = m$coord,
          source = paste0("polygon_global_px:", basename(polygon_file)),
          match_info = m$match_info,
          matched_cells = m$n_match
        ))
      }
    }
  }
  
  # ------------------------------------------------------------
  # 3. Third: Seurat metadata x_slide_mm / y_slide_mm
  # ------------------------------------------------------------
  if (all(c("x_slide_mm", "y_slide_mm") %in% colnames(meta))) {
    cat("Trying Seurat x_slide_mm / y_slide_mm coordinates.\n")
    
    coord <- data.frame(
      cell_barcode = rownames(meta),
      spatial_x = as.numeric(meta$x_slide_mm),
      spatial_y = as.numeric(meta$y_slide_mm),
      stringsAsFactors = FALSE
    )
    
    coord <- coord[!is.na(coord$spatial_x) & !is.na(coord$spatial_y), , drop = FALSE]
    
    cat("Matched Seurat slide-mm coordinates:", nrow(coord), "/", n_cell, "\n")
    
    if (nrow(coord) > 0.8 * n_cell) {
      return(list(
        coord = coord,
        source = "Seurat_meta_x_slide_mm_y_slide_mm",
        match_info = "direct Seurat metadata",
        matched_cells = nrow(coord)
      ))
    }
  }
  
  stop(
    "No reliable GLOBAL coordinates found. ",
    "Do not use x_FOV_px / y_FOV_px or local coordinates for global spatial maps."
  )
}

# -----------------------------
# 6. Detect annotation column
# -----------------------------

detect_annotation_col <- function(meta) {
  cn <- colnames(meta)
  
  candidates <- cn[
    grepl("spatialclust.*assignments", cn, ignore.case = TRUE) |
      grepl("cell.*type|cell.*annotation|annotation|cluster", cn, ignore.case = TRUE)
  ]
  
  candidates <- candidates[
    !grepl("neighbours|posterior|probability", candidates, ignore.case = TRUE)
  ]
  
  if (length(candidates) == 0) return(NA_character_)
  
  prefer <- candidates[grepl("spatialclust.*assignments", candidates, ignore.case = TRUE)]
  if (length(prefer) > 0) return(prefer[1])
  
  candidates[1]
}

# -----------------------------
# 7. Process each slide
# -----------------------------

rds_files <- list.files(
  spatial_dir,
  pattern = "SeuratObject\\.RDS$",
  full.names = TRUE
)

if (length(rds_files) == 0) {
  stop("No spatial SeuratObject.RDS files found in: ", spatial_dir)
}

cat("Detected spatial RDS files:\n")
print(rds_files)
cat("\n")

all_score_tables <- list()
all_matched_gene_tables <- list()
coord_source_tables <- list()

all_gene_sets <- c(target_sets, mechanism_modules)

for (rds_file in rds_files) {
  
  slide_id <- tools::file_path_sans_ext(basename(rds_file))
  
  cat("\n--- Processing slide:", slide_id, "---\n")
  
  obj <- readRDS(rds_file)
  cat("Cells:", ncol(obj), "\n")
  
  assay_res <- get_assay_matrix(obj)
  expr_mat <- assay_res$mat
  
  cat("Expression matrix:", nrow(expr_mat), "genes x", ncol(expr_mat), "cells\n")
  
  coord_res <- get_global_coordinates(obj, slide_id, spatial_dir)
  coord <- coord_res$coord
  
  cat("Coordinate source:", coord_res$source, "\n")
  cat("Coordinate matched cells:", coord_res$matched_cells, "\n")
  
  coord_source_tables[[slide_id]] <- data.frame(
    slide = slide_id,
    coordinate_source = coord_res$source,
    match_info = coord_res$match_info,
    matched_cells = coord_res$matched_cells,
    total_cells = ncol(obj),
    stringsAsFactors = FALSE
  )
  
  score_df <- data.frame(
    cell_barcode = colnames(expr_mat),
    slide = slide_id,
    stringsAsFactors = FALSE
  )
  
  matched_gene_df <- list()
  
  for (set_name in names(all_gene_sets)) {
    score_res <- module_score_from_matrix(expr_mat, all_gene_sets[[set_name]])
    
    score_col <- paste0("Score_", set_name)
    score_df[[score_col]] <- score_res$score
    
    cat(set_name, ":", length(score_res$matched_genes), "matched genes\n")
    
    matched_gene_df[[set_name]] <- data.frame(
      slide = slide_id,
      set_name = set_name,
      matched_gene = score_res$matched_genes,
      n_matched = length(score_res$matched_genes),
      stringsAsFactors = FALSE
    )
  }
  
  matched_gene_df <- bind_rows(matched_gene_df)
  all_matched_gene_tables[[slide_id]] <- matched_gene_df
  
  meta <- obj@meta.data
  meta$cell_barcode <- rownames(meta)
  
  ann_col <- detect_annotation_col(meta)
  
  if (!is.na(ann_col)) {
    cat("Detected annotation column:", ann_col, "\n")
    ann_df <- meta[, c("cell_barcode", ann_col), drop = FALSE]
    colnames(ann_df) <- c("cell_barcode", "spatial_annotation")
  } else {
    cat("No annotation column detected.\n")
    ann_df <- data.frame(
      cell_barcode = rownames(meta),
      spatial_annotation = NA_character_,
      stringsAsFactors = FALSE
    )
  }
  
  score_df <- score_df %>%
    dplyr::left_join(coord, by = "cell_barcode") %>%
    dplyr::left_join(ann_df, by = "cell_barcode") %>%
    dplyr::filter(!is.na(spatial_x), !is.na(spatial_y))
  
  primary_col <- "Score_Biba_prioritized_Step8"
  
  if (!primary_col %in% colnames(score_df) ||
      all(is.na(score_df[[primary_col]]))) {
    primary_col <- "Score_Biba_total"
  }
  
  score_df$primary_Biba_score <- score_df[[primary_col]]
  
  high_cut <- as.numeric(quantile(score_df$primary_Biba_score, 0.90, na.rm = TRUE))
  low_cut  <- as.numeric(quantile(score_df$primary_Biba_score, 0.50, na.rm = TRUE))
  
  score_df$Biba_hotspot_group <- ifelse(
    score_df$primary_Biba_score >= high_cut,
    "Biba-high",
    ifelse(score_df$primary_Biba_score <= low_cut, "Biba-low", "Intermediate")
  )
  
  score_df$Biba_hotspot_group <- factor(
    score_df$Biba_hotspot_group,
    levels = c("Biba-low", "Intermediate", "Biba-high")
  )
  
  cat("Primary Biba score:", primary_col, "\n")
  cat("Biba-high threshold q90:", high_cut, "\n")
  print(table(score_df$Biba_hotspot_group))
  
  all_score_tables[[slide_id]] <- score_df
}

cell_scores <- bind_rows(all_score_tables)
matched_genes <- bind_rows(all_matched_gene_tables)
coord_sources <- bind_rows(coord_source_tables)

fwrite(
  cell_scores,
  file.path(tabdir, "Step12C_cell_level_Biba_and_mechanism_scores_GLOBAL_coordinates.csv")
)

fwrite(
  matched_genes,
  file.path(tabdir, "Step12C_matched_genes_for_Biba_and_mechanism_modules.csv")
)

write.csv(
  coord_sources,
  file.path(tabdir, "Step12C_coordinate_source_diagnostic.csv"),
  row.names = FALSE
)

cat("\nSaved cell-level score table and coordinate diagnostic.\n")
cat("\nCoordinate sources used:\n")
print(coord_sources)

# -----------------------------
# 8. Biba-high vs Biba-low mechanism effect
# -----------------------------

mechanism_score_cols <- paste0("Score_", names(mechanism_modules))

effect_list <- list()

for (sl in unique(cell_scores$slide)) {
  df_sl <- cell_scores[cell_scores$slide == sl, , drop = FALSE]
  
  for (mcol in mechanism_score_cols) {
    if (!mcol %in% colnames(df_sl)) next
    
    high <- df_sl[df_sl$Biba_hotspot_group == "Biba-high", mcol, drop = TRUE]
    low  <- df_sl[df_sl$Biba_hotspot_group == "Biba-low", mcol, drop = TRUE]
    
    high <- high[is.finite(high)]
    low  <- low[is.finite(low)]
    
    if (length(high) < 10 || length(low) < 10) next
    
    pval <- tryCatch(
      wilcox.test(high, low)$p.value,
      error = function(e) NA_real_
    )
    
    effect_list[[paste(sl, mcol, sep = "__")]] <- data.frame(
      slide = sl,
      mechanism = gsub("^Score_", "", mcol),
      median_high = median(high, na.rm = TRUE),
      median_low = median(low, na.rm = TRUE),
      delta_median_high_minus_low = median(high, na.rm = TRUE) - median(low, na.rm = TRUE),
      mean_high = mean(high, na.rm = TRUE),
      mean_low = mean(low, na.rm = TRUE),
      p_value = pval,
      n_high = length(high),
      n_low = length(low),
      stringsAsFactors = FALSE
    )
  }
}

effect_df <- bind_rows(effect_list)
effect_df$FDR <- p.adjust(effect_df$p_value, method = "BH")
effect_df$neglog10_FDR <- -log10(pmax(effect_df$FDR, 1e-300))
effect_df$significance <- p_to_star(effect_df$FDR)

effect_df$mechanism_label <- effect_df$mechanism %>%
  gsub("_", " ", .) %>%
  gsub("TGFB", "TGFB", .) %>%
  gsub("STAT3 NFKB", "STAT3/NFKB", .) %>%
  gsub("APP CD74", "APP-CD74", .) %>%
  gsub("EGFR AREG", "EGFR/AREG", .) %>%
  gsub("CXCL12 ACKR3", "CXCL12-ACKR3", .)

fwrite(
  effect_df,
  file.path(tabdir, "Step12C_Biba_high_vs_low_mechanism_effect_GLOBAL_coordinates.csv")
)

cat("\nTop Biba-high enriched mechanisms:\n")
print(
  effect_df %>%
    dplyr::arrange(desc(delta_median_high_minus_low)) %>%
    dplyr::select(slide, mechanism, delta_median_high_minus_low, FDR) %>%
    head(12)
)

# -----------------------------
# 9. Grid summary for pixel-like map
# -----------------------------

make_grid_summary <- function(df, n_bins = 160) {
  out <- list()
  
  for (sl in unique(df$slide)) {
    x <- df[df$slide == sl, , drop = FALSE]
    
    xr <- range(x$spatial_x, na.rm = TRUE)
    yr <- range(x$spatial_y, na.rm = TRUE)
    
    bin_size <- max(diff(xr), diff(yr), na.rm = TRUE) / n_bins
    
    if (!is.finite(bin_size) || bin_size <= 0) next
    
    x$x_bin <- floor((x$spatial_x - xr[1]) / bin_size)
    x$y_bin <- floor((x$spatial_y - yr[1]) / bin_size)
    
    g <- x %>%
      dplyr::group_by(slide, x_bin, y_bin) %>%
      dplyr::summarise(
        spatial_x = mean(spatial_x, na.rm = TRUE),
        spatial_y = mean(spatial_y, na.rm = TRUE),
        bin_size = unique(bin_size)[1],
        n_cells = dplyr::n(),
        fraction_Biba_high = mean(Biba_hotspot_group == "Biba-high", na.rm = TRUE),
        mean_Biba_score = mean(primary_Biba_score, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      dplyr::filter(n_cells >= 3)
    
    out[[sl]] <- g
  }
  
  bind_rows(out)
}

grid_df <- make_grid_summary(cell_scores, n_bins = 160)

fwrite(
  grid_df,
  file.path(tabdir, "Step12C_pixel_like_grid_Biba_hotspot_summary_GLOBAL_coordinates.csv")
)

cat("\nGrid summary saved. Grid rows:", nrow(grid_df), "\n")

# -----------------------------
# 10. Optional annotation enrichment
# -----------------------------

annotation_effect_list <- list()

if ("spatial_annotation" %in% colnames(cell_scores) &&
    any(!is.na(cell_scores$spatial_annotation))) {
  
  for (sl in unique(cell_scores$slide)) {
    df_sl <- cell_scores[cell_scores$slide == sl, , drop = FALSE]
    anns <- unique(df_sl$spatial_annotation)
    anns <- anns[!is.na(anns)]
    
    for (ann in anns) {
      a <- sum(df_sl$spatial_annotation == ann & df_sl$Biba_hotspot_group == "Biba-high", na.rm = TRUE)
      b <- sum(df_sl$spatial_annotation != ann & df_sl$Biba_hotspot_group == "Biba-high", na.rm = TRUE)
      c <- sum(df_sl$spatial_annotation == ann & df_sl$Biba_hotspot_group != "Biba-high", na.rm = TRUE)
      d <- sum(df_sl$spatial_annotation != ann & df_sl$Biba_hotspot_group != "Biba-high", na.rm = TRUE)
      
      mat <- matrix(c(a, b, c, d), nrow = 2)
      
      ft <- tryCatch(
        fisher.test(mat),
        error = function(e) NULL
      )
      
      if (!is.null(ft)) {
        annotation_effect_list[[paste(sl, ann, sep = "__")]] <- data.frame(
          slide = sl,
          annotation = as.character(ann),
          Biba_high_cells = a,
          total_annotation_cells = a + c,
          odds_ratio = as.numeric(ft$estimate),
          p_value = ft$p.value,
          stringsAsFactors = FALSE
        )
      }
    }
  }
}

annotation_effect <- bind_rows(annotation_effect_list)

if (nrow(annotation_effect) > 0) {
  annotation_effect$FDR <- p.adjust(annotation_effect$p_value, method = "BH")
  annotation_effect$neglog10_FDR <- -log10(pmax(annotation_effect$FDR, 1e-300))
  
  fwrite(
    annotation_effect,
    file.path(tabdir, "Step12C_Biba_high_annotation_enrichment_GLOBAL_coordinates.csv")
  )
}

# -----------------------------
# 11. Figures
# -----------------------------

# A. Cell-level Biba-high spatial hotspots using GLOBAL coordinates
bg_df <- sample_by_group(cell_scores, "slide", max_per_group = 35000)
high_df <- cell_scores %>%
  dplyr::filter(Biba_hotspot_group == "Biba-high")

p_hotspot <- ggplot() +
  geom_point(
    data = bg_df,
    aes(x = spatial_x, y = spatial_y),
    color = "grey82",
    size = 0.08,
    alpha = 0.35
  ) +
  geom_point(
    data = high_df,
    aes(x = spatial_x, y = spatial_y, color = primary_Biba_score),
    size = 0.12,
    alpha = 0.90
  ) +
  facet_wrap(~ slide, scales = "free") +
  scale_y_reverse() +
  scale_color_gradient(
    low = "#fee5d9",
    high = "#cb181d",
    name = "Biba score"
  ) +
  labs(
    title = "Biba-high spatial hotspots",
    x = NULL,
    y = NULL
  ) +
  theme_spatial(base_size = 12)

save_plot(
  p_hotspot,
  "Fig12C_A_Biba_high_spatial_hotspots_GLOBAL_coordinates",
  width = 15,
  height = 7
)

# B. Pixel-like aggregation map
p_grid <- ggplot(
  grid_df,
  aes(
    x = spatial_x,
    y = spatial_y,
    fill = fraction_Biba_high,
    width = bin_size,
    height = bin_size
  )
) +
  geom_tile(color = NA) +
  facet_wrap(~ slide, scales = "free") +
  scale_y_reverse() +
  scale_fill_gradient(
    low = "#f7fbff",
    high = "#cb181d",
    limits = c(0, max(0.8, quantile(grid_df$fraction_Biba_high, 0.99, na.rm = TRUE))),
    oob = scales::squish,
    name = "Fraction of\nBiba-high cells"
  ) +
  labs(
    title = "Pixel-like spatial aggregation of Biba-high hotspots",
    x = NULL,
    y = NULL
  ) +
  theme_spatial(base_size = 12)

save_plot(
  p_grid,
  "Fig12C_B_pixel_like_Biba_high_hotspot_map_GLOBAL_coordinates",
  width = 15,
  height = 7
)

# C. Mechanism activity boxplot in Biba-high vs low
top_mechanisms <- effect_df %>%
  dplyr::group_by(mechanism, mechanism_label) %>%
  dplyr::summarise(
    mean_delta = mean(delta_median_high_minus_low, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::arrange(desc(mean_delta)) %>%
  dplyr::slice_head(n = 8) %>%
  dplyr::pull(mechanism)

box_cols <- paste0("Score_", top_mechanisms)

box_df <- cell_scores %>%
  dplyr::filter(Biba_hotspot_group %in% c("Biba-low", "Biba-high")) %>%
  dplyr::select(
    slide,
    cell_barcode,
    Biba_hotspot_group,
    dplyr::all_of(box_cols)
  )

box_df <- sample_by_two_groups(
  box_df,
  group_cols = c("slide", "Biba_hotspot_group"),
  max_per_group = 4000
)

box_long <- box_df %>%
  tidyr::pivot_longer(
    cols = dplyr::all_of(box_cols),
    names_to = "mechanism",
    values_to = "score"
  ) %>%
  dplyr::mutate(
    mechanism = gsub("^Score_", "", mechanism),
    mechanism_label = mechanism %>%
      gsub("_", " ", .) %>%
      gsub("STAT3 NFKB", "STAT3/NFKB", .) %>%
      gsub("APP CD74", "APP-CD74", .) %>%
      gsub("EGFR AREG", "EGFR/AREG", .) %>%
      gsub("CXCL12 ACKR3", "CXCL12-ACKR3", .)
  )

p_box <- ggplot(
  box_long,
  aes(x = Biba_hotspot_group, y = score, fill = Biba_hotspot_group)
) +
  geom_boxplot(
    outlier.size = 0.15,
    linewidth = 0.25,
    width = 0.65
  ) +
  facet_grid(mechanism_label ~ slide, scales = "free_y") +
  scale_fill_manual(
    values = c("Biba-low" = "grey80", "Biba-high" = "#d7301f"),
    name = NULL
  ) +
  labs(
    title = "Mechanism module activity in Biba-high spatial hotspots",
    x = NULL,
    y = "Module score"
  ) +
  theme_clean(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1),
    legend.position = "top"
  )

save_plot(
  p_box,
  "Fig12C_C_Biba_high_vs_low_mechanism_boxplot_GLOBAL_coordinates",
  width = 13,
  height = 10
)

# D. Heatmap of Biba-high enriched mechanisms
effect_plot_df <- effect_df %>%
  dplyr::mutate(
    mechanism_label = factor(
      mechanism_label,
      levels = effect_df %>%
        dplyr::group_by(mechanism_label) %>%
        dplyr::summarise(
          mean_delta = mean(delta_median_high_minus_low, na.rm = TRUE),
          .groups = "drop"
        ) %>%
        dplyr::arrange(mean_delta) %>%
        dplyr::pull(mechanism_label)
    )
  )

p_effect <- ggplot(
  effect_plot_df,
  aes(
    x = slide,
    y = mechanism_label,
    fill = delta_median_high_minus_low
  )
) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(
    aes(label = significance),
    color = "black",
    fontface = "bold",
    size = 5
  ) +
  scale_fill_gradient(
    low = "#fff5f0",
    high = "#cb181d",
    name = "Median difference\nBiba-high - Biba-low"
  ) +
  labs(
    title = "Spatial co-localization between Biba-high hotspots and mechanism modules",
    x = NULL,
    y = NULL
  ) +
  theme_clean(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1),
    panel.grid = element_blank()
  )

save_plot(
  p_effect,
  "Fig12C_D_Biba_high_mechanism_effect_heatmap_GLOBAL_coordinates",
  width = 11,
  height = 7
)

# E. Annotation enrichment if available
if (nrow(annotation_effect) > 0) {
  
  ann_plot_df <- annotation_effect %>%
    dplyr::filter(is.finite(odds_ratio), odds_ratio > 0) %>%
    dplyr::group_by(slide) %>%
    dplyr::arrange(desc(odds_ratio), .by_group = TRUE) %>%
    dplyr::slice_head(n = 12) %>%
    dplyr::ungroup()
  
  if (nrow(ann_plot_df) > 0) {
    p_ann <- ggplot(
      ann_plot_df,
      aes(
        x = odds_ratio,
        y = reorder(annotation, odds_ratio),
        size = Biba_high_cells,
        color = neglog10_FDR
      )
    ) +
      geom_point(alpha = 0.85) +
      facet_wrap(~ slide, scales = "free_y") +
      scale_color_gradient(
        low = "grey80",
        high = "#cb181d",
        name = "-log10(FDR)"
      ) +
      scale_size_continuous(name = "Biba-high\ncells") +
      labs(
        title = "Cell annotation enrichment in Biba-high hotspots",
        x = "Odds ratio",
        y = NULL
      ) +
      theme_clean(base_size = 12)
    
    save_plot(
      p_ann,
      "Fig12C_E_Biba_high_annotation_enrichment_GLOBAL_coordinates",
      width = 12,
      height = 7
    )
  }
}

# F. Main combined figure
if (has_patchwork) {
  p_main <- (p_hotspot / p_grid / p_effect) +
    patchwork::plot_layout(heights = c(1.2, 1.2, 1.0)) +
    patchwork::plot_annotation(
      title = "Spatial validation of Biba-related hotspots and disease mechanisms",
      theme = theme(
        plot.title = element_text(face = "bold", size = 20, hjust = 0.5)
      )
    )
  
  save_plot(
    p_main,
    "Figure12C_spatial_Biba_hotspot_validation_GLOBAL_coordinates",
    width = 16,
    height = 18
  )
}

cat("\n========== Step12C finished ==========\n")
cat("Global coordinate source diagnostic:\n")
print(coord_sources)
cat("\nCore outputs saved under:\n", outdir, "\n")