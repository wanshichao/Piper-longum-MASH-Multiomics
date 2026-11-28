############################################################
## Step12B_spatial_Biba_score_mapping.R
## Purpose:
##   Spatial validation of Biba-related targets and mechanisms
##   using GSE292268 spatial Seurat RDS + raw metadata/polygon files.
############################################################

cat("\n========== Step12B spatial Biba score mapping started ==========\n")

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(ggplot2)
  library(data.table)
})

## -------------------------------
## 0. Path settings
## -------------------------------
project_dir <- normalizePath(Sys.getenv("BIBA_PROJECT_ROOT", unset="."), winslash = "/", mustWork = TRUE)

spatial_dir <- file.path(
  project_dir,
  "data/spatial_GSE292268/GSE292268_RAW"
)

outdir <- file.path(
  project_dir,
  "results/spatial/result12B_spatial_Biba_score_mapping"
)

table_dir <- file.path(outdir, "tables")
fig_dir   <- file.path(outdir, "figures")
rds_dir   <- file.path(outdir, "rds")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(rds_dir, recursive = TRUE, showWarnings = FALSE)

cat("Project dir:", project_dir, "\n")
cat("Spatial dir:", spatial_dir, "\n")
cat("Output dir:", outdir, "\n\n")

if (!dir.exists(spatial_dir)) {
  stop("Spatial data directory not found: ", spatial_dir)
}

## 是否保存加入 score 后的空间 Seurat RDS
## 如果磁盘空间紧张，可以改成 FALSE
SAVE_SCORED_RDS <- FALSE

## -------------------------------
## 1. Utility functions
## -------------------------------

clean_gene <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x <- x[!is.na(x) & x != ""]
  unique(x)
}

read_gene_set_file <- function(file) {
  if (!file.exists(file)) return(character(0))
  
  base <- basename(file)
  
  if (grepl("\\.txt$", base, ignore.case = TRUE)) {
    x <- readLines(file, warn = FALSE)
    x <- unlist(strsplit(x, "[,;\\t ]+"))
    return(clean_gene(x))
  }
  
  if (grepl("\\.csv$", base, ignore.case = TRUE)) {
    df <- tryCatch(
      fread(file, data.table = FALSE),
      error = function(e) NULL
    )
    
    if (is.null(df) || nrow(df) == 0) return(character(0))
    
    cn <- colnames(df)
    
    candidate_cols <- c(
      "Gene", "gene", "SYMBOL", "symbol", "gene_symbol",
      "Target", "target", "TargetGene", "target_gene",
      "Biba_target", "biba_target"
    )
    
    hit <- candidate_cols[candidate_cols %in% cn]
    
    if (length(hit) > 0) {
      x <- df[[hit[1]]]
    } else {
      char_cols <- cn[sapply(df, function(z) is.character(z) || is.factor(z))]
      if (length(char_cols) == 0) return(character(0))
      x <- df[[char_cols[1]]]
    }
    
    x <- unlist(strsplit(as.character(x), "[,;\\t ]+"))
    return(clean_gene(x))
  }
  
  character(0)
}

norm_id <- function(x) {
  x <- as.character(x)
  x <- toupper(x)
  x <- gsub("[^A-Z0-9]", "", x)
  x
}

find_best_id_col <- function(df, obj_cells) {
  cn <- colnames(df)
  obj_cells <- as.character(obj_cells)
  obj_norm <- unique(norm_id(obj_cells))
  
  preferred <- c(
    "cell", "cell_id", "CellID", "cell_ID", "cellid",
    "barcode", "Barcode", "cell_barcode",
    "segmentation_cell_id", "fov_cell_id"
  )
  
  score_list <- lapply(cn, function(cl) {
    x <- df[[cl]]
    
    if (is.list(x)) return(NULL)
    
    x_chr <- as.character(x)
    x_chr <- x_chr[!is.na(x_chr) & x_chr != ""]
    
    if (length(x_chr) == 0) return(NULL)
    
    u <- unique(x_chr)
    
    if (length(u) < 10) return(NULL)
    
    exact_overlap <- length(intersect(u, obj_cells))
    norm_overlap <- length(intersect(norm_id(u), obj_norm))
    
    name_bonus <- ifelse(cl %in% preferred, 1000, 0)
    
    data.frame(
      col = cl,
      exact_overlap = exact_overlap,
      norm_overlap = norm_overlap,
      score = max(exact_overlap, norm_overlap) + name_bonus,
      stringsAsFactors = FALSE
    )
  })
  
  score_df <- do.call(rbind, score_list)
  
  if (is.null(score_df) || nrow(score_df) == 0) {
    return(NA_character_)
  }
  
  score_df <- score_df[order(score_df$score, decreasing = TRUE), ]
  
  score_df$col[1]
}

find_xy_cols <- function(df) {
  cn <- colnames(df)
  
  xy_pairs <- list(
    c("x", "y"),
    c("X", "Y"),
    c("global_x", "global_y"),
    c("GlobalX", "GlobalY"),
    c("center_x", "center_y"),
    c("CenterX", "CenterY"),
    c("centroid_x", "centroid_y"),
    c("CentroidX", "CentroidY"),
    c("x_centroid", "y_centroid"),
    c("X_centroid", "Y_centroid"),
    c("cell_x", "cell_y"),
    c("CellX", "CellY"),
    c("vertex_x", "vertex_y"),
    c("VertexX", "VertexY"),
    c("x_location", "y_location"),
    c("spatial_x", "spatial_y")
  )
  
  for (pair in xy_pairs) {
    if (all(pair %in% cn)) {
      return(pair)
    }
  }
  
  x_candidates <- cn[grepl("(^x$|_x$|x_|centroid.*x|center.*x|vertex.*x|global.*x)", cn, ignore.case = TRUE)]
  y_candidates <- cn[grepl("(^y$|_y$|y_|centroid.*y|center.*y|vertex.*y|global.*y)", cn, ignore.case = TRUE)]
  
  if (length(x_candidates) > 0 && length(y_candidates) > 0) {
    return(c(x_candidates[1], y_candidates[1]))
  }
  
  numeric_cols <- cn[sapply(df, function(z) is.numeric(z) || suppressWarnings(!all(is.na(as.numeric(z)))))]
  
  if (length(numeric_cols) >= 2) {
    return(numeric_cols[1:2])
  }
  
  NULL
}

extract_slide_number <- function(x) {
  hit <- regmatches(x, regexpr("Slide[0-9]+", x, ignore.case = TRUE))
  if (length(hit) == 0 || hit == "") return(NA_character_)
  hit
}

match_coordinates_to_cells <- function(coord_df, obj_cells, id_col, x_col, y_col) {
  obj_cells <- as.character(obj_cells)
  
  coord_df[[id_col]] <- as.character(coord_df[[id_col]])
  coord_df[[x_col]] <- suppressWarnings(as.numeric(coord_df[[x_col]]))
  coord_df[[y_col]] <- suppressWarnings(as.numeric(coord_df[[y_col]]))
  
  coord_df <- coord_df[
    !is.na(coord_df[[id_col]]) &
      coord_df[[id_col]] != "" &
      !is.na(coord_df[[x_col]]) &
      !is.na(coord_df[[y_col]]),
    ,
    drop = FALSE
  ]
  
  coord_df <- coord_df[!duplicated(coord_df[[id_col]]), , drop = FALSE]
  
  exact_match <- match(obj_cells, coord_df[[id_col]])
  exact_n <- sum(!is.na(exact_match))
  
  if (exact_n >= length(obj_cells) * 0.5) {
    idx <- exact_match
    mode <- "exact"
  } else {
    obj_norm <- norm_id(obj_cells)
    coord_norm <- norm_id(coord_df[[id_col]])
    idx <- match(obj_norm, coord_norm)
    mode <- "normalized"
  }
  
  out <- data.frame(
    cell_barcode = obj_cells,
    coord_id = coord_df[[id_col]][idx],
    spatial_x = coord_df[[x_col]][idx],
    spatial_y = coord_df[[y_col]][idx],
    coord_match_mode = mode,
    stringsAsFactors = FALSE
  )
  
  out
}

extract_coordinates_for_slide <- function(obj, rds_file, spatial_dir) {
  obj_cells <- colnames(obj)
  slide_id <- tools::file_path_sans_ext(basename(rds_file))
  slide_tag <- extract_slide_number(basename(rds_file))
  
  cat("\nExtracting coordinates for:", slide_id, "\n")
  cat("Slide tag:", slide_tag, "\n")
  
  ## 1. Try meta.data first
  meta <- obj@meta.data
  xy_meta <- find_xy_cols(meta)
  
  if (!is.null(xy_meta)) {
    id_col <- "cell_barcode_tmp"
    meta[[id_col]] <- rownames(meta)
    
    coord <- match_coordinates_to_cells(
      coord_df = meta,
      obj_cells = obj_cells,
      id_col = id_col,
      x_col = xy_meta[1],
      y_col = xy_meta[2]
    )
    
    coord$coord_source <- "Seurat_meta.data"
    coord$slide_id <- slide_id
    
    if (sum(!is.na(coord$spatial_x)) > length(obj_cells) * 0.5) {
      cat("Coordinates found in Seurat meta.data.\n")
      return(coord)
    }
  }
  
  ## 2. Try raw metadata_file.csv.gz
  raw_files <- list.files(spatial_dir, full.names = TRUE)
  
  if (!is.na(slide_tag)) {
    meta_files <- raw_files[
      grepl(slide_tag, basename(raw_files), ignore.case = TRUE) &
        grepl("metadata.*\\.csv\\.gz$", basename(raw_files), ignore.case = TRUE)
    ]
  } else {
    meta_files <- raw_files[
      grepl("metadata.*\\.csv\\.gz$", basename(raw_files), ignore.case = TRUE)
    ]
  }
  
  if (length(meta_files) > 0) {
    meta_file <- meta_files[1]
    cat("Trying raw metadata file:\n ", meta_file, "\n")
    
    raw_meta <- fread(meta_file, data.table = FALSE)
    
    id_col <- find_best_id_col(raw_meta, obj_cells)
    xy <- find_xy_cols(raw_meta)
    
    cat("metadata id_col:", id_col, "\n")
    cat("metadata xy:", paste(xy, collapse = ", "), "\n")
    
    if (!is.na(id_col) && !is.null(xy)) {
      coord <- match_coordinates_to_cells(
        coord_df = raw_meta,
        obj_cells = obj_cells,
        id_col = id_col,
        x_col = xy[1],
        y_col = xy[2]
      )
      
      coord$coord_source <- paste0("raw_metadata:", basename(meta_file))
      coord$slide_id <- slide_id
      
      matched_n <- sum(!is.na(coord$spatial_x))
      cat("Matched coordinates from raw metadata:", matched_n, "/", length(obj_cells), "\n")
      
      if (matched_n >= length(obj_cells) * 0.5) {
        return(coord)
      }
    }
  }
  
  ## 3. Try polygon file and compute centroid
  if (!is.na(slide_tag)) {
    polygon_files <- raw_files[
      grepl(slide_tag, basename(raw_files), ignore.case = TRUE) &
        grepl("polygons.*\\.csv\\.gz$", basename(raw_files), ignore.case = TRUE)
    ]
  } else {
    polygon_files <- raw_files[
      grepl("polygons.*\\.csv\\.gz$", basename(raw_files), ignore.case = TRUE)
    ]
  }
  
  if (length(polygon_files) > 0) {
    polygon_file <- polygon_files[1]
    cat("Trying polygon file:\n ", polygon_file, "\n")
    
    poly <- fread(polygon_file, data.table = FALSE)
    
    id_col <- find_best_id_col(poly, obj_cells)
    xy <- find_xy_cols(poly)
    
    cat("polygon id_col:", id_col, "\n")
    cat("polygon xy:", paste(xy, collapse = ", "), "\n")
    
    if (!is.na(id_col) && !is.null(xy)) {
      poly[[id_col]] <- as.character(poly[[id_col]])
      poly[[xy[1]]] <- suppressWarnings(as.numeric(poly[[xy[1]]]))
      poly[[xy[2]]] <- suppressWarnings(as.numeric(poly[[xy[2]]]))
      
      poly <- poly[
        !is.na(poly[[id_col]]) &
          poly[[id_col]] != "" &
          !is.na(poly[[xy[1]]]) &
          !is.na(poly[[xy[2]]]),
        ,
        drop = FALSE
      ]
      
      poly_dt <- as.data.table(poly)
      
      centroid <- poly_dt[
        ,
        .(
          spatial_x_raw = mean(get(xy[1]), na.rm = TRUE),
          spatial_y_raw = mean(get(xy[2]), na.rm = TRUE)
        ),
        by = id_col
      ]
      
      centroid <- as.data.frame(centroid)
      colnames(centroid)[1] <- "cell_id_for_match"
      
      coord <- match_coordinates_to_cells(
        coord_df = centroid,
        obj_cells = obj_cells,
        id_col = "cell_id_for_match",
        x_col = "spatial_x_raw",
        y_col = "spatial_y_raw"
      )
      
      coord$coord_source <- paste0("raw_polygon_centroid:", basename(polygon_file))
      coord$slide_id <- slide_id
      
      matched_n <- sum(!is.na(coord$spatial_x))
      cat("Matched coordinates from polygon centroid:", matched_n, "/", length(obj_cells), "\n")
      
      if (matched_n >= length(obj_cells) * 0.5) {
        return(coord)
      }
    }
  }
  
  stop("没有成功提取空间坐标：", slide_id)
}

get_expr_matrix <- function(obj) {
  assays <- names(obj@assays)
  
  assay_use <- if ("RNA" %in% assays) {
    "RNA"
  } else {
    DefaultAssay(obj)
  }
  
  DefaultAssay(obj) <- assay_use
  
  mat <- NULL
  layer_used <- NA_character_
  
  layers <- tryCatch(
    Layers(obj[[assay_use]]),
    error = function(e) character(0)
  )
  
  if ("data" %in% layers) {
    mat <- tryCatch(
      GetAssayData(obj, assay = assay_use, layer = "data"),
      error = function(e) NULL
    )
    layer_used <- "data"
  }
  
  if (is.null(mat) && "counts" %in% layers) {
    mat <- tryCatch(
      GetAssayData(obj, assay = assay_use, layer = "counts"),
      error = function(e) NULL
    )
    layer_used <- "counts"
  }
  
  if (is.null(mat)) {
    mat <- tryCatch(
      GetAssayData(obj, assay = assay_use, slot = "data"),
      error = function(e) NULL
    )
    layer_used <- "data_slot"
  }
  
  if (is.null(mat)) {
    mat <- tryCatch(
      GetAssayData(obj, assay = assay_use, slot = "counts"),
      error = function(e) NULL
    )
    layer_used <- "counts_slot"
  }
  
  if (is.null(mat)) {
    stop("Cannot extract expression matrix from assay: ", assay_use)
  }
  
  ## 如果是原始 count，做 log1p
  max_val <- suppressWarnings(max(mat))
  if (!is.na(max_val) && max_val > 30 && grepl("count", layer_used, ignore.case = TRUE)) {
    mat <- log1p(mat)
    layer_used <- paste0(layer_used, "_log1p")
  }
  
  list(
    mat = mat,
    assay = assay_use,
    layer = layer_used
  )
}

compute_gene_set_score <- function(mat, genes) {
  genes <- clean_gene(genes)
  
  gene_upper <- toupper(rownames(mat))
  genes_upper <- toupper(genes)
  
  hit_upper <- intersect(genes_upper, gene_upper)
  hit_genes <- rownames(mat)[match(hit_upper, gene_upper)]
  hit_genes <- unique(hit_genes[!is.na(hit_genes)])
  
  if (length(hit_genes) == 0) {
    raw <- rep(NA_real_, ncol(mat))
  } else if (length(hit_genes) == 1) {
    raw <- as.numeric(mat[hit_genes, ])
  } else {
    raw <- as.numeric(Matrix::colMeans(mat[hit_genes, , drop = FALSE]))
  }
  
  z <- raw
  if (sum(!is.na(raw)) > 3 && sd(raw, na.rm = TRUE) > 0) {
    z <- as.numeric(scale(raw))
  }
  
  list(
    raw = raw,
    z = z,
    matched_genes = hit_genes
  )
}

safe_name <- function(x) {
  x <- gsub("[^A-Za-z0-9]+", "_", x)
  x <- gsub("_+$", "", x)
  x
}

plot_spatial_score <- function(df, score_col, title, out_file) {
  plot_df <- df[
    !is.na(df$spatial_x) &
      !is.na(df$spatial_y) &
      !is.na(df[[score_col]]),
    ,
    drop = FALSE
  ]
  
  if (nrow(plot_df) == 0) {
    warning("No valid rows for plot: ", score_col)
    return(NULL)
  }
  
  p <- ggplot(
    plot_df,
    aes(x = spatial_x, y = spatial_y, color = .data[[score_col]])
  ) +
    geom_point(size = 0.08, alpha = 0.85) +
    facet_wrap(~ slide_id, nrow = 1) +
    coord_fixed() +
    scale_color_gradient2(
      low = "#2166AC",
      mid = "grey92",
      high = "#B2182B",
      midpoint = 0,
      name = "Z-score"
    ) +
    theme_void(base_size = 12) +
    ggtitle(title) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 18),
      strip.text = element_text(face = "bold", size = 12),
      legend.title = element_text(face = "bold"),
      legend.text = element_text(size = 10),
      plot.margin = margin(8, 8, 8, 8)
    )
  
  ggsave(out_file, p, width = 10, height = 5.2, dpi = 300)
  
  p
}

## -------------------------------
## 2. Load Biba target sets
## -------------------------------
target_dir <- file.path(project_dir, "data/bulk_signatures")

target_sets <- list(
  Biba_total = read_gene_set_file(file.path(target_dir, "biba_core_targets2.txt")),
  Biba_NASH = read_gene_set_file(file.path(target_dir, "Result2_Biba_NASH_disease_state_signature.csv")),
  Biba_fibrosis = read_gene_set_file(file.path(target_dir, "Result2_Biba_fibrosis_progression_signature.csv")),
  Liver_bulk_candidate = read_gene_set_file(file.path(target_dir, "Result2_Biba_liver_bulk_candidate_targets_summary.csv"))
)

step8_file <- file.path(
  project_dir,
  "results/scRNA/result8_step8_Biba_leading_edge_mechanism/tables/Step8_prioritized_Biba_targets_clean.csv"
)

if (file.exists(step8_file)) {
  target_sets$Biba_prioritized_Step8 <- read_gene_set_file(step8_file)
}

cat("Loaded target sets:\n")
print(sapply(target_sets, length))

## -------------------------------
## 3. Define mechanism and LR-axis gene sets
## -------------------------------
mechanism_sets <- list(
  Mechanism_inflammation_STAT3_NFKB = c(
    "STAT3", "NFKB1", "NFKBIA", "RELA", "JUN", "FOS", "IL6", "TNF", "CXCL8"
  ),
  Mechanism_TGFB_fibrosis_remodeling = c(
    "TGFB1", "TGFB2", "TGFB3", "TGFBR1", "TGFBR2", "SMAD3",
    "MMP2", "MMP9", "TIMP1", "PDGFRA"
  ),
  Mechanism_APP_CD74 = c(
    "APP", "CD74"
  ),
  Mechanism_EGFR_AREG = c(
    "EGFR", "AREG", "EGF", "TGFA", "ERBB2"
  ),
  Mechanism_ICAM = c(
    "ICAM1", "ITGAL", "ITGAX", "ITGB2"
  ),
  Mechanism_lipid_bile_metabolism = c(
    "LDLR", "HMGCS1", "SQLE", "INSIG1", "APOA1", "PPARG", "PPARD"
  ),
  Mechanism_stress_apoptosis = c(
    "BCL2", "BAX", "CASP3", "CASP8", "HSP90AA1", "ERN1", "JUN", "FOS"
  ),
  Mechanism_CXCL12_ACKR3 = c(
    "CXCL12", "ACKR3"
  )
)

all_score_sets <- c(target_sets, mechanism_sets)

## -------------------------------
## 4. Load spatial RDS files
## -------------------------------
rds_files <- list.files(
  spatial_dir,
  pattern = "\\.RDS$|\\.rds$",
  full.names = TRUE
)

if (length(rds_files) == 0) {
  stop("No spatial RDS files found in: ", spatial_dir)
}

cat("\nSpatial RDS files:\n")
print(basename(rds_files))

## -------------------------------
## 5. Process each slide
## -------------------------------
score_table_list <- list()
score_diag_list <- list()
coord_diag_list <- list()

for (rds_file in rds_files) {
  slide_id <- tools::file_path_sans_ext(basename(rds_file))
  
  cat("\n----------------------------------------\n")
  cat("Processing slide:", slide_id, "\n")
  cat("RDS:", rds_file, "\n")
  
  obj <- readRDS(rds_file)
  
  ## coordinates
  coord_df <- extract_coordinates_for_slide(
    obj = obj,
    rds_file = rds_file,
    spatial_dir = spatial_dir
  )
  
  matched_n <- sum(!is.na(coord_df$spatial_x) & !is.na(coord_df$spatial_y))
  
  coord_diag_list[[slide_id]] <- data.frame(
    slide_id = slide_id,
    n_cells = ncol(obj),
    matched_coordinate_cells = matched_n,
    matched_pct = round(matched_n / ncol(obj) * 100, 2),
    coord_source = unique(coord_df$coord_source)[1],
    coord_match_mode = unique(coord_df$coord_match_mode)[1],
    stringsAsFactors = FALSE
  )
  
  cat("Coordinate matched cells:", matched_n, "/", ncol(obj), "\n")
  
  ## expression
  expr_info <- get_expr_matrix(obj)
  mat <- expr_info$mat
  
  cat("Using assay:", expr_info$assay, "\n")
  cat("Using layer:", expr_info$layer, "\n")
  cat("Expression matrix:", nrow(mat), "genes x", ncol(mat), "cells\n")
  
  slide_score_df <- data.frame(
    slide_id = slide_id,
    cell_barcode = colnames(mat),
    stringsAsFactors = FALSE
  )
  
  diag_this <- list()
  
  for (set_name in names(all_score_sets)) {
    genes <- all_score_sets[[set_name]]
    score <- compute_gene_set_score(mat, genes)
    
    raw_col <- paste0("Score_", safe_name(set_name), "_raw")
    z_col   <- paste0("Score_", safe_name(set_name), "_z")
    
    slide_score_df[[raw_col]] <- score$raw
    slide_score_df[[z_col]] <- score$z
    
    diag_this[[set_name]] <- data.frame(
      slide_id = slide_id,
      score_set = set_name,
      n_input_genes = length(unique(toupper(genes))),
      n_matched_genes = length(score$matched_genes),
      matched_genes = paste(score$matched_genes, collapse = "|"),
      assay = expr_info$assay,
      layer = expr_info$layer,
      stringsAsFactors = FALSE
    )
  }
  
  score_diag <- do.call(rbind, diag_this)
  rownames(score_diag) <- NULL
  
  score_diag_list[[slide_id]] <- score_diag
  
  ## merge coordinates
  slide_score_df <- merge(
    coord_df,
    slide_score_df,
    by = c("slide_id", "cell_barcode"),
    all.x = TRUE,
    all.y = FALSE
  )
  
  ## save per-slide score table
  out_score_file <- file.path(
    table_dir,
    paste0("Step12B_", slide_id, "_spatial_scores.csv")
  )
  
  fwrite(slide_score_df, out_score_file)
  cat("Saved score table:", out_score_file, "\n")
  
  score_table_list[[slide_id]] <- slide_score_df
  
  ## add scores to Seurat metadata if requested
  if (SAVE_SCORED_RDS) {
    md <- slide_score_df
    rownames(md) <- md$cell_barcode
    md <- md[colnames(obj), , drop = FALSE]
    
    score_cols <- grep("^Score_", colnames(md), value = TRUE)
    coord_cols <- c("spatial_x", "spatial_y")
    
    obj <- AddMetaData(obj, metadata = md[, c(coord_cols, score_cols), drop = FALSE])
    
    saveRDS(
      obj,
      file.path(rds_dir, paste0(slide_id, "_with_spatial_Biba_scores.rds"))
    )
  }
  
  rm(obj, mat)
  gc()
}

combined_scores <- do.call(rbind, score_table_list)
rownames(combined_scores) <- NULL

score_diag_all <- do.call(rbind, score_diag_list)
rownames(score_diag_all) <- NULL

coord_diag_all <- do.call(rbind, coord_diag_list)
rownames(coord_diag_all) <- NULL

fwrite(
  combined_scores,
  file.path(table_dir, "Step12B_all_spatial_cell_scores.csv")
)

write.csv(
  score_diag_all,
  file.path(table_dir, "Step12B_score_gene_coverage_diagnostic.csv"),
  row.names = FALSE
)

write.csv(
  coord_diag_all,
  file.path(table_dir, "Step12B_coordinate_matching_diagnostic.csv"),
  row.names = FALSE
)

cat("\nCoordinate diagnostic:\n")
print(coord_diag_all)

cat("\nScore gene coverage diagnostic:\n")
print(score_diag_all[, c("slide_id", "score_set", "n_input_genes", "n_matched_genes")])

## -------------------------------
## 6. Spatial score maps
## -------------------------------
cat("\nGenerating spatial maps...\n")

score_maps <- c(
  Biba_prioritized_Step8 = "Score_Biba_prioritized_Step8_z",
  Biba_total = "Score_Biba_total_z",
  Biba_NASH = "Score_Biba_NASH_z",
  Biba_fibrosis = "Score_Biba_fibrosis_z",
  Inflammation_STAT3_NFKB = "Score_Mechanism_inflammation_STAT3_NFKB_z",
  TGFB_fibrosis_remodeling = "Score_Mechanism_TGFB_fibrosis_remodeling_z",
  APP_CD74 = "Score_Mechanism_APP_CD74_z",
  EGFR_AREG = "Score_Mechanism_EGFR_AREG_z",
  ICAM = "Score_Mechanism_ICAM_z",
  CXCL12_ACKR3 = "Score_Mechanism_CXCL12_ACKR3_z"
)

for (nm in names(score_maps)) {
  score_col <- score_maps[[nm]]
  
  if (!score_col %in% colnames(combined_scores)) next
  
  out_png <- file.path(
    fig_dir,
    paste0("Step12B_spatial_map_", safe_name(nm), ".png")
  )
  
  plot_spatial_score(
    df = combined_scores,
    score_col = score_col,
    title = paste0("Spatial distribution of ", nm),
    out_file = out_png
  )
  
  cat("Saved:", out_png, "\n")
}

## -------------------------------
## 7. Correlation between Biba scores and mechanism scores
## -------------------------------
cat("\nCalculating spatial score correlations...\n")

biba_cols <- c(
  "Score_Biba_prioritized_Step8_z",
  "Score_Biba_total_z",
  "Score_Biba_NASH_z",
  "Score_Biba_fibrosis_z"
)

biba_cols <- biba_cols[biba_cols %in% colnames(combined_scores)]

mechanism_cols <- grep("^Score_Mechanism_.*_z$", colnames(combined_scores), value = TRUE)

cor_list <- list()

for (sl in unique(combined_scores$slide_id)) {
  df_sl <- combined_scores[combined_scores$slide_id == sl, , drop = FALSE]
  
  for (bcol in biba_cols) {
    for (mcol in mechanism_cols) {
      x <- df_sl[[bcol]]
      y <- df_sl[[mcol]]
      
      ok <- !is.na(x) & !is.na(y)
      
      if (sum(ok) < 20) {
        rho <- NA_real_
        pval <- NA_real_
      } else {
        ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman"))
        rho <- unname(ct$estimate)
        pval <- ct$p.value
      }
      
      cor_list[[length(cor_list) + 1]] <- data.frame(
        slide_id = sl,
        Biba_score = gsub("^Score_|_z$", "", bcol),
        Mechanism_score = gsub("^Score_|_z$", "", mcol),
        Spearman_rho = rho,
        P_value = pval,
        stringsAsFactors = FALSE
      )
    }
  }
}

cor_df <- do.call(rbind, cor_list)
cor_df$FDR <- p.adjust(cor_df$P_value, method = "BH")

write.csv(
  cor_df,
  file.path(table_dir, "Step12B_Biba_mechanism_spatial_score_correlations.csv"),
  row.names = FALSE
)

## correlation heatmap
cor_plot_df <- cor_df
cor_plot_df$Biba_score <- gsub("Biba_", "Biba ", cor_plot_df$Biba_score)
cor_plot_df$Mechanism_score <- gsub("Mechanism_", "", cor_plot_df$Mechanism_score)
cor_plot_df$Mechanism_score <- gsub("_", " ", cor_plot_df$Mechanism_score)

p_cor <- ggplot(
  cor_plot_df,
  aes(x = Biba_score, y = Mechanism_score, fill = Spearman_rho)
) +
  geom_tile(color = "white", linewidth = 0.5) +
  facet_wrap(~ slide_id, nrow = 1) +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    limits = c(-1, 1),
    name = "Spearman\nrho"
  ) +
  theme_bw(base_size = 12) +
  labs(
    title = "Spatial correlation between Biba scores and mechanism modules",
    x = NULL,
    y = NULL
  ) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 16),
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.text.y = element_text(size = 10),
    strip.text = element_text(face = "bold")
  )

ggsave(
  file.path(fig_dir, "Step12B_Biba_mechanism_spatial_correlation_heatmap.png"),
  p_cor,
  width = 12,
  height = 6,
  dpi = 300
)

## -------------------------------
## 8. Key gene spatial maps
## -------------------------------
cat("\nGenerating key gene expression maps...\n")

key_genes <- c(
  "APP", "CD74", "EGFR", "AREG",
  "TGFB1", "TGFB2", "TGFB3", "TGFBR1", "TGFBR2",
  "ICAM1", "PDGFRA", "STAT3", "NFKB1", "BCL2", "CXCL12", "ACKR3"
)

## 用每个 slide 的表达矩阵单独导出关键基因表达图
for (rds_file in rds_files) {
  slide_id <- tools::file_path_sans_ext(basename(rds_file))
  obj <- readRDS(rds_file)
  expr_info <- get_expr_matrix(obj)
  mat <- expr_info$mat
  
  coord_df <- combined_scores[
    combined_scores$slide_id == slide_id,
    c("slide_id", "cell_barcode", "spatial_x", "spatial_y"),
    drop = FALSE
  ]
  
  gene_upper <- toupper(rownames(mat))
  
  for (gene in key_genes) {
    if (!toupper(gene) %in% gene_upper) next
    
    matched_gene <- rownames(mat)[match(toupper(gene), gene_upper)]
    
    expr <- as.numeric(mat[matched_gene, coord_df$cell_barcode])
    
    gene_df <- coord_df
    gene_df$expr <- expr
    
    if (sum(!is.na(gene_df$expr)) < 10) next
    
    if (sd(gene_df$expr, na.rm = TRUE) > 0) {
      gene_df$expr_z <- as.numeric(scale(gene_df$expr))
    } else {
      gene_df$expr_z <- gene_df$expr
    }
    
    p_gene <- ggplot(
      gene_df,
      aes(x = spatial_x, y = spatial_y, color = expr_z)
    ) +
      geom_point(size = 0.08, alpha = 0.85) +
      coord_fixed() +
      scale_color_gradient2(
        low = "#2166AC",
        mid = "grey92",
        high = "#B2182B",
        midpoint = 0,
        name = "Z-score"
      ) +
      theme_void(base_size = 12) +
      ggtitle(paste0(slide_id, " | ", gene)) +
      theme(
        plot.title = element_text(face = "bold", hjust = 0.5, size = 15),
        legend.title = element_text(face = "bold")
      )
    
    out_gene_png <- file.path(
      fig_dir,
      paste0("Step12B_gene_map_", safe_name(slide_id), "_", gene, ".png")
    )
    
    ggsave(out_gene_png, p_gene, width = 5.8, height = 5.2, dpi = 300)
  }
  
  rm(obj, mat)
  gc()
}

## -------------------------------
## 9. Summary table for main interpretation
## -------------------------------
summary_df <- score_diag_all[
  score_diag_all$score_set %in% names(score_maps) |
    score_diag_all$score_set %in% c(
      "Biba_total",
      "Biba_NASH",
      "Biba_fibrosis",
      "Biba_prioritized_Step8"
    ),
  ,
  drop = FALSE
]

write.csv(
  summary_df,
  file.path(table_dir, "Step12B_main_score_gene_coverage_summary.csv"),
  row.names = FALSE
)

## -------------------------------
## 10. Finish
## -------------------------------
cat("\n========== Step12B finished ==========\n")

cat("\nMain output tables:\n")
cat(" - ", file.path(table_dir, "Step12B_coordinate_matching_diagnostic.csv"), "\n")
cat(" - ", file.path(table_dir, "Step12B_score_gene_coverage_diagnostic.csv"), "\n")
cat(" - ", file.path(table_dir, "Step12B_all_spatial_cell_scores.csv"), "\n")
cat(" - ", file.path(table_dir, "Step12B_Biba_mechanism_spatial_score_correlations.csv"), "\n")

cat("\nMain output figures:\n")
cat(" - spatial maps under: ", fig_dir, "\n")
cat(" - Step12B_Biba_mechanism_spatial_correlation_heatmap.png\n")

cat("\nPlease check first:\n")
cat("1. Step12B_coordinate_matching_diagnostic.csv\n")
cat("2. Step12B_score_gene_coverage_diagnostic.csv\n")
cat("3. Spatial maps of Biba_prioritized_Step8, APP_CD74, TGFB_fibrosis_remodeling, EGFR_AREG, ICAM\n")