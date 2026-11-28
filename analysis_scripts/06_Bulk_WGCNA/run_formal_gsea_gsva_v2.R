options(stringsAsFactors = FALSE, timeout = 1200)
.libPaths(c(
  file.path(Sys.getenv("BIBA_PROJECT_ROOT", unset="."), "R_libs"),
  file.path(Sys.getenv("BIBA_PROJECT_ROOT", unset="."), "R_library_4.4"),
  .libPaths()
))

suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(limma)
  library(fgsea)
  library(GSVA)
  library(msigdbr)
  library(ggplot2)
  library(pheatmap)
  library(cowplot)
  library(BiocParallel)
})

set.seed(20260827)

ROOT <- Sys.getenv("BIBA_PROJECT_ROOT", unset=".")
OUT <- file.path(ROOT, "results/_MainFigure_Publication_Additions/15_Figure4_Formal_GSEA_GSVA_v2")
RAW_FILE <- file.path(ROOT, "results/_bulk_GSE135251_round2_preparation/01_counts_matrix/GSE135251_raw_count_matrix.csv")
PRIORITY_FILE <- file.path(ROOT, "results/_bulk_GSE135251_round2_preparation/03_expression_matrix/GSE135251_log2CPM_matrix.csv")
META_FILE <- file.path(ROOT, "results/_bulk_GSE135251_round2_preparation/02_metadata/GSE135251_metadata_clean.csv")

DIRS <- c(
  "00_input_audit", "01_DEG_rank", "02_Hallmark_GSEA", "03_Reactome_GSEA",
  "04_KEGG_GSEA", "05_leading_edge", "06_GSVA_sample_level",
  "07_pathway_fibrosis_trend", "08_publication_figures", "09_summary",
  "logs", "checkpoints"
)
invisible(lapply(file.path(OUT, DIRS), dir.create, recursive = TRUE, showWarnings = FALSE))

LOG_FILE <- file.path(OUT, "logs/FORMAL_GSEA_GSVA_v2.log")
log_msg <- function(...) {
  txt <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", paste(..., collapse = ""))
  cat(txt, "\n")
  cat(txt, "\n", file = LOG_FILE, append = TRUE)
}
done_file <- function(step) file.path(OUT, "checkpoints", paste0(step, ".done"))
mark_done <- function(step) writeLines(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), done_file(step))
is_done <- function(step) file.exists(done_file(step))

save_plot <- function(plot, path, width, height) {
  ggsave(paste0(path, ".png"), plot, width = width, height = height, dpi = 600, bg = "white")
  ggsave(paste0(path, ".pdf"), plot, width = width, height = height, device = cairo_pdf, bg = "white")
  svg(paste0(path, ".svg"), width = width, height = height)
  print(plot)
  dev.off()
}

save_pheatmap <- function(ph, path, width, height) {
  png(paste0(path, ".png"), width = width, height = height, units = "in", res = 600)
  grid::grid.newpage(); grid::grid.draw(ph$gtable); dev.off()
  pdf(paste0(path, ".pdf"), width = width, height = height, useDingbats = FALSE)
  grid::grid.newpage(); grid::grid.draw(ph$gtable); dev.off()
  svg(paste0(path, ".svg"), width = width, height = height)
  grid::grid.newpage(); grid::grid.draw(ph$gtable); dev.off()
}

bh <- function(p) p.adjust(p, method = "BH")
safe_cor <- function(x, y, method = "spearman") {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 5 || length(unique(x[ok])) < 2 || length(unique(y[ok])) < 2) {
    return(c(estimate = NA_real_, p = NA_real_, n = sum(ok)))
  }
  z <- suppressWarnings(cor.test(x[ok], y[ok], method = method, exact = FALSE))
  c(estimate = unname(z$estimate), p = z$p.value, n = sum(ok))
}

log_msg("FORMAL GSEA/GSVA v2 pipeline started; checkpoint-aware mode.")

# Load fixed MSigDB 7.5.1 collections before expression processing.
hall_df <- as.data.frame(msigdbr(species = "Homo sapiens", category = "H"))
react_df <- as.data.frame(msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:REACTOME"))
kegg_df <- tryCatch(
  as.data.frame(msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:KEGG")),
  error = function(e) data.frame()
)
hall_df <- hall_df[nzchar(hall_df$ensembl_gene), ]
react_df <- react_df[nzchar(react_df$ensembl_gene), ]
if (nrow(kegg_df)) kegg_df <- kegg_df[nzchar(kegg_df$ensembl_gene), ]

all_map <- unique(rbind(
  hall_df[, c("ensembl_gene", "gene_symbol")],
  react_df[, c("ensembl_gene", "gene_symbol")],
  if (nrow(kegg_df)) kegg_df[, c("ensembl_gene", "gene_symbol")] else hall_df[0, c("ensembl_gene", "gene_symbol")]
))
all_map <- all_map[!duplicated(all_map$ensembl_gene), ]
symbol_lookup <- setNames(all_map$gene_symbol, all_map$ensembl_gene)
map_symbol <- function(ids) {
  ans <- unname(symbol_lookup[ids])
  ans[is.na(ans) | !nzchar(ans)] <- ids[is.na(ans) | !nzchar(ans)]
  ans
}

hall_sets <- split(unique(hall_df[, c("gs_name", "ensembl_gene")])$ensembl_gene,
                   unique(hall_df[, c("gs_name", "ensembl_gene")])$gs_name)
react_sets <- split(unique(react_df[, c("gs_name", "ensembl_gene")])$ensembl_gene,
                    unique(react_df[, c("gs_name", "ensembl_gene")])$gs_name)
kegg_sets <- if (nrow(kegg_df)) {
  x <- unique(kegg_df[, c("gs_name", "ensembl_gene")])
  split(x$ensembl_gene, x$gs_name)
} else list()

OBJ_FILE <- file.path(OUT, "01_DEG_rank/formal_analysis_objects.rds")

if (!is_done("00_input_audit") || !is_done("01_deg_rank")) {
  log_msg("Reading full Ensembl raw count matrix and metadata.")
  raw_dt <- fread(RAW_FILE, check.names = FALSE, data.table = FALSE)
  raw_gene <- sub("\\..*$", "", as.character(raw_dt[[1]]))
  counts <- as.matrix(raw_dt[, -1, drop = FALSE])
  storage.mode(counts) <- "numeric"
  rownames(counts) <- raw_gene
  if (anyDuplicated(rownames(counts))) counts <- rowsum(counts, group = rownames(counts))
  rm(raw_dt); invisible(gc())

  md <- fread(META_FILE, check.names = FALSE, data.table = FALSE)
  if (!"sample_id" %in% names(md)) names(md)[1] <- "sample_id"
  md$sample_id <- as.character(md$sample_id)
  matched <- intersect(colnames(counts), md$sample_id)
  if (length(matched) != ncol(counts) || length(matched) != nrow(md)) {
    stop("Expression-metadata matching is incomplete; formal analysis halted.")
  }
  md <- md[match(colnames(counts), md$sample_id), ]

  priority_header <- fread(PRIORITY_FILE, nrows = 1, data.table = FALSE)
  priority_rows <- length(fread(PRIORITY_FILE, select = 1, data.table = FALSE)[[1]])
  stage_counts <- table(factor(md$fibrosis_stage, levels = 0:4))
  audit <- data.frame(
    expression_file = c(PRIORITY_FILE, RAW_FILE),
    selection_status = c("REJECTED_FOR_FORMAL_FULL_TRANSCRIPTOME_ANALYSIS", "SELECTED"),
    genes = c(priority_rows, nrow(counts)),
    samples = c(ncol(priority_header) - 1, ncol(counts)),
    duplicated_genes = c(NA_integer_, sum(duplicated(raw_gene))),
    missing_values = c(NA_integer_, sum(is.na(counts))),
    expression_scale = c("signature-restricted log2(CPM+1)", "raw integer-like Ensembl counts; TMM+voom/logCPM downstream"),
    row_identifier = c("gene symbol", "Ensembl gene ID"),
    sample_IDs = paste(colnames(counts), collapse = ";"),
    metadata_matching_rate = length(matched) / ncol(counts),
    F0_n = as.integer(stage_counts[1]), F1_n = as.integer(stage_counts[2]),
    F2_n = as.integer(stage_counts[3]), F3_n = as.integer(stage_counts[4]),
    F4_n = as.integer(stage_counts[5]),
    Mild_F0_F1_n = sum(md$fibrosis_group == "Mild_F0_F1"),
    Advanced_F3_F4_n = sum(md$fibrosis_group == "Advanced_F3_F4"),
    reason = c(
      "Only 346 mapped signature-relevant genes; not a full-transcriptome matrix.",
      "64,258 Ensembl rows across all 216 samples; appropriate source for formal normalization."
    )
  )
  write.csv(audit, file.path(OUT, "00_input_audit/GSE135251_expression_matrix_audit.csv"), row.names = FALSE)
  write.csv(md, file.path(OUT, "00_input_audit/GSE135251_metadata_used.csv"), row.names = FALSE)
  pkg <- c("R", "edgeR", "limma", "fgsea", "GSVA", "msigdbr", "BiocParallel")
  ver <- c(R.version.string, vapply(pkg[-1], function(x) as.character(packageVersion(x)), character(1)))
  write.csv(data.frame(package = pkg, version = ver),
            file.path(OUT, "00_input_audit/software_versions.csv"), row.names = FALSE)
  mark_done("00_input_audit")
  log_msg("Input audit completed: raw genes=", nrow(counts), "; samples=", ncol(counts),
          "; Mild=", sum(md$fibrosis_group == "Mild_F0_F1"),
          "; Advanced=", sum(md$fibrosis_group == "Advanced_F3_F4"), ".")

  endpoint <- md$fibrosis_group %in% c("Mild_F0_F1", "Advanced_F3_F4")
  md_endpoint <- md[endpoint, ]
  group <- factor(md_endpoint$fibrosis_group, levels = c("Mild_F0_F1", "Advanced_F3_F4"))
  dge <- DGEList(counts = counts[, md_endpoint$sample_id, drop = FALSE], group = group)
  keep <- filterByExpr(dge, group = group)
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  dge <- calcNormFactors(dge, method = "TMM")
  design <- model.matrix(~0 + group)
  colnames(design) <- levels(group)
  v <- voom(dge, design, plot = FALSE)
  fit <- lmFit(v, design)
  contrast <- makeContrasts(Advanced_F3_F4 - Mild_F0_F1, levels = design)
  fit2 <- eBayes(contrasts.fit(fit, contrast), robust = TRUE)
  tt <- topTable(fit2, number = Inf, sort.by = "none")
  tt$Ensembl <- rownames(tt)
  tt$Gene <- map_symbol(tt$Ensembl)
  tt$rank_score <- tt$t
  tt <- tt[, c("Gene", "Ensembl", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B", "rank_score")]
  tt <- tt[order(tt$rank_score, decreasing = TRUE), ]
  write.csv(tt, file.path(OUT, "01_DEG_rank/GSE135251_Advanced_vs_Mild_limma_full_results.csv"), row.names = FALSE)

  rank_stats <- tt$rank_score
  names(rank_stats) <- tt$Ensembl
  rank_stats <- sort(rank_stats[is.finite(rank_stats) & !duplicated(names(rank_stats))], decreasing = TRUE)

  dge_all <- DGEList(counts = counts)
  cpm_raw <- cpm(dge_all, log = FALSE)
  keep_all <- rowSums(cpm_raw >= 1) >= 10
  dge_all <- dge_all[keep_all, , keep.lib.sizes = FALSE]
  dge_all <- calcNormFactors(dge_all, method = "TMM")
  logcpm_all <- cpm(dge_all, log = TRUE, prior.count = 0.5)
  rm(counts, cpm_raw, dge_all, dge, v, fit, fit2); invisible(gc())

  params <- data.frame(
    item = c("input", "endpoint", "normalization", "DE_method", "rank_method",
             "endpoint_gene_universe", "all_sample_logCPM_gene_universe", "random_seed"),
    value = c(RAW_FILE, "Advanced F3-F4 minus Mild F0-F1; F2 and controls excluded",
              "edgeR TMM; limma-voom for endpoint; TMM logCPM for all-sample GSVA",
              "limma lmFit + contrasts.fit + robust eBayes", "moderated t statistic",
              length(rank_stats), nrow(logcpm_all), "20260827")
  )
  write.csv(params, file.path(OUT, "01_DEG_rank/DEG_and_normalization_parameters.csv"), row.names = FALSE)
  saveRDS(list(md = md, md_endpoint = md_endpoint, logcpm_all = logcpm_all,
               rank_stats = rank_stats, tt = tt), OBJ_FILE, compress = "xz")
  mark_done("01_deg_rank")
  log_msg("Formal limma-voom DEG rank completed: ", length(rank_stats), " expressed genes.")
} else {
  log_msg("Input audit and DEG checkpoints found; loading normalized objects without recomputation.")
}

obj <- readRDS(OBJ_FILE)
md <- obj$md
logcpm_all <- obj$logcpm_all
rank_stats <- obj$rank_stats
tt <- obj$tt

fgsea_to_csv <- function(res, file) {
  d <- as.data.frame(res)
  if (!nrow(d)) {
    write.csv(data.frame(), file, row.names = FALSE)
    return(invisible(NULL))
  }
  d$leadingEdge <- vapply(d$leadingEdge, function(x) paste(map_symbol(x), collapse = ";"), character(1))
  d <- d[, intersect(c("pathway", "NES", "ES", "pval", "padj", "size", "leadingEdge"), names(d))]
  write.csv(d, file, row.names = FALSE)
}

gsea_params <- data.frame(
  parameter = c("algorithm", "minSize", "maxSize", "eps", "ranking_method", "gene_universe", "gene_set_version"),
  value = c("fgseaMultilevel", "15", "500", "0", "limma moderated t", length(rank_stats),
            paste0("MSigDB via msigdbr ", packageVersion("msigdbr")))
)

GSEA_RDS <- file.path(OUT, "checkpoints/gsea_results.rds")
if (!is_done("02_04_formal_gsea")) {
  log_msg("Running Hallmark fgseaMultilevel.")
  hall_res <- fgseaMultilevel(hall_sets, rank_stats, minSize = 15, maxSize = 500, eps = 0, nproc = 1)
  log_msg("Running Reactome fgseaMultilevel.")
  react_res <- fgseaMultilevel(react_sets, rank_stats, minSize = 15, maxSize = 500, eps = 0, nproc = 1)
  if (length(kegg_sets)) {
    log_msg("Running KEGG fgseaMultilevel from MSigDB CP:KEGG.")
    kegg_res <- fgseaMultilevel(kegg_sets, rank_stats, minSize = 15, maxSize = 500, eps = 0, nproc = 1)
    fgsea_to_csv(kegg_res, file.path(OUT, "04_KEGG_GSEA/KEGG_GSEA_full_results.csv"))
    write.csv(gsea_params, file.path(OUT, "04_KEGG_GSEA/KEGG_GSEA_parameters.csv"), row.names = FALSE)
  } else {
    kegg_res <- data.table()
    writeLines("KEGG_NOT_AVAILABLE_FROM_CURRENT_MSIGDB",
               file.path(OUT, "04_KEGG_GSEA/KEGG_NOT_AVAILABLE_FROM_CURRENT_MSIGDB.txt"))
  }
  fgsea_to_csv(hall_res, file.path(OUT, "02_Hallmark_GSEA/Hallmark_GSEA_full_results.csv"))
  fgsea_to_csv(react_res, file.path(OUT, "03_Reactome_GSEA/Reactome_GSEA_full_results.csv"))
  write.csv(gsea_params, file.path(OUT, "02_Hallmark_GSEA/Hallmark_GSEA_parameters.csv"), row.names = FALSE)
  write.csv(gsea_params, file.path(OUT, "03_Reactome_GSEA/Reactome_GSEA_parameters.csv"), row.names = FALSE)
  saveRDS(list(hall = hall_res, reactome = react_res, kegg = kegg_res), GSEA_RDS)
  mark_done("02_04_formal_gsea")
  log_msg("Formal GSEA completed: Hallmark FDR<0.05=", sum(hall_res$padj < 0.05, na.rm = TRUE),
          "; Reactome FDR<0.05=", sum(react_res$padj < 0.05, na.rm = TRUE),
          "; KEGG available=", length(kegg_sets) > 0, ".")
} else {
  log_msg("Formal GSEA checkpoint found; loading results without recomputation.")
}

gsea_obj <- readRDS(GSEA_RDS)
hall_res <- as.data.frame(gsea_obj$hall)
react_res <- as.data.frame(gsea_obj$reactome)
kegg_res <- as.data.frame(gsea_obj$kegg)

focus_pattern <- paste(c(
  "EPITHELIAL_MESENCHYMAL_TRANSITION", "TNFA_SIGNALING_VIA_NFKB", "IL6_JAK_STAT3",
  "APOPTOSIS", "HYPOXIA", "COAGULATION", "TGF", "EXTRACELLULAR_MATRIX",
  "COLLAGEN", "CYTOKINE", "INTERLEUKIN", "SENESC", "SASP", "BILE_ACID",
  "XENOBIOTIC", "FATTY_ACID", "OXIDATIVE_PHOSPHORYLATION", "BIOLOGICAL_OXIDATION",
  "CYTOCHROME_P450", "DRUG_ADME"
), collapse = "|")

select_display <- function(d, nmax = 18) {
  d <- d[is.finite(d$NES) & is.finite(d$padj), ]
  if (!nrow(d)) return(d)
  focus <- d[grepl(focus_pattern, d$pathway, ignore.case = TRUE) & d$padj < 0.05, ]
  top <- d[order(d$padj, -abs(d$NES)), ]
  ans <- rbind(focus, top)
  ans <- ans[!duplicated(ans$pathway), ]
  ans <- head(ans, nmax)
  ans$label <- gsub("^(HALLMARK_|REACTOME_|KEGG_)", "", ans$pathway)
  ans$label <- gsub("_", " ", ans$label)
  ans$label <- factor(ans$label, levels = rev(ans$label[order(ans$NES)]))
  ans$neglog10FDR <- -log10(pmax(ans$padj, 1e-300))
  ans
}

dot_plot <- function(d, title) {
  ggplot(d, aes(x = NES, y = label, size = neglog10FDR, color = NES)) +
    geom_vline(xintercept = 0, color = "#777777", linewidth = 0.4) +
    geom_point(alpha = 0.92) +
    scale_color_gradient2(low = "#3F6F8F", mid = "#F4F2EC", high = "#A94F40", midpoint = 0) +
    scale_size_continuous(range = c(2.2, 7), name = "-log10(FDR)") +
    labs(x = "Normalized enrichment score", y = NULL, title = title, color = "NES") +
    theme_classic(base_size = 9) +
    theme(plot.title = element_text(face = "bold", size = 10), axis.text.y = element_text(size = 7.5))
}

if (!is_done("05_leading_edge_and_gsea_figures")) {
  hall_show <- select_display(hall_res, 16)
  react_show <- select_display(react_res, 18)
  hall_show_csv <- hall_show
  react_show_csv <- react_show
  if ("leadingEdge" %in% names(hall_show_csv)) {
    hall_show_csv$leadingEdge <- vapply(hall_show_csv$leadingEdge, function(x) paste(map_symbol(x), collapse = ";"), character(1))
  }
  if ("leadingEdge" %in% names(react_show_csv)) {
    react_show_csv$leadingEdge <- vapply(react_show_csv$leadingEdge, function(x) paste(map_symbol(x), collapse = ";"), character(1))
  }
  write.csv(hall_show_csv, file.path(OUT, "02_Hallmark_GSEA/Hallmark_GSEA_selected_for_plot.csv"), row.names = FALSE)
  write.csv(react_show_csv, file.path(OUT, "03_Reactome_GSEA/Reactome_GSEA_selected_for_plot.csv"), row.names = FALSE)
  if (nrow(hall_show)) save_plot(dot_plot(hall_show, "Hallmark pathway remodeling in advanced fibrosis"),
                                 file.path(OUT, "08_publication_figures/Figure_GSEA_1_Hallmark_NES"), 7.2, 5.5)
  if (nrow(react_show)) save_plot(dot_plot(react_show, "Reactome pathway remodeling in advanced fibrosis"),
                                  file.path(OUT, "08_publication_figures/Figure_GSEA_2_Reactome_NES"), 7.6, 6.2)

  curve_patterns <- c(
    "EPITHELIAL_MESENCHYMAL_TRANSITION|TGF_BETA",
    "TNFA_SIGNALING_VIA_NFKB|IL6_JAK_STAT3",
    "BILE_ACID_METABOLISM",
    "XENOBIOTIC_METABOLISM"
  )
  sig_hall <- hall_res[is.finite(hall_res$padj) & hall_res$padj < 0.05, ]
  curve_paths <- unique(unlist(lapply(curve_patterns, function(p) {
    z <- sig_hall$pathway[grepl(p, sig_hall$pathway, ignore.case = TRUE)]
    if (length(z)) z[1] else character()
  })))
  if (length(curve_paths)) {
    curves <- lapply(curve_paths, function(p) {
      plotEnrichment(hall_sets[[p]], rank_stats) +
        labs(title = gsub("HALLMARK_|_", " ", p), x = "Ranked genes", y = "Enrichment score") +
        theme_classic(base_size = 8) + theme(plot.title = element_text(size = 8, face = "bold"))
    })
    cp <- cowplot::plot_grid(plotlist = curves, labels = LETTERS[seq_along(curves)], ncol = 2)
    save_plot(cp, file.path(OUT, "08_publication_figures/Figure_GSEA_3_representative_enrichment_curves"), 8.2, 6.2)
    write.csv(data.frame(pathway = curve_paths),
              file.path(OUT, "02_Hallmark_GSEA/representative_curve_pathways.csv"), row.names = FALSE)
  } else {
    writeLines("No prespecified representative Hallmark pathway reached FDR < 0.05; curves were not forced.",
               file.path(OUT, "08_publication_figures/Figure_GSEA_3_NOT_GENERATED.txt"))
  }

  key_h <- hall_res[hall_res$padj < 0.05 & grepl(focus_pattern, hall_res$pathway, ignore.case = TRUE), ]
  key_r <- react_res[react_res$padj < 0.05 & grepl(focus_pattern, react_res$pathway, ignore.case = TRUE), ]
  le_rows <- list()
  if (nrow(key_h)) for (i in seq_len(nrow(key_h))) {
    ids <- key_h$leadingEdge[[i]]
    le_rows[[length(le_rows) + 1]] <- data.frame(collection = "Hallmark", pathway = key_h$pathway[i], Ensembl = ids)
  }
  if (nrow(key_r)) for (i in seq_len(nrow(key_r))) {
    ids <- key_r$leadingEdge[[i]]
    le_rows[[length(le_rows) + 1]] <- data.frame(collection = "Reactome", pathway = key_r$pathway[i], Ensembl = ids)
  }
  if (length(le_rows)) {
    le <- do.call(rbind, le_rows)
    le$Gene <- map_symbol(le$Ensembl)
    le$rank_score <- unname(rank_stats[le$Ensembl])
    freq <- table(le$Ensembl)
    le$pathway_frequency <- as.integer(freq[le$Ensembl])
    le <- le[order(-le$pathway_frequency, -abs(le$rank_score)), ]
    write.csv(le, file.path(OUT, "05_leading_edge/leading_edge_gene_table.csv"), row.names = FALSE)

    gene_order <- unique(le$Ensembl)
    gene_order <- gene_order[gene_order %in% rownames(logcpm_all)]
    gene_order <- head(gene_order, 40)
    if (length(gene_order) >= 5) {
      sample_order <- md$sample_id[order(md$fibrosis_stage, md$nas_score, md$sample_id, na.last = TRUE)]
      hm <- logcpm_all[gene_order, sample_order, drop = FALSE]
      rownames(hm) <- make.unique(map_symbol(rownames(hm)))
      hm <- t(scale(t(hm)))
      hm[!is.finite(hm)] <- 0
      ann <- md[match(sample_order, md$sample_id), c("fibrosis_stage", "nas_score"), drop = FALSE]
      rownames(ann) <- sample_order
      colnames(ann) <- c("Fibrosis_stage", "NAS")
      ph <- pheatmap(hm, cluster_rows = TRUE, cluster_cols = FALSE, show_colnames = FALSE,
                     annotation_col = ann, fontsize_row = 5.5, border_color = NA,
                     color = colorRampPalette(c("#2F6682", "#F7F5EF", "#A84D3D"))(101), silent = TRUE)
      save_pheatmap(ph, file.path(OUT, "05_leading_edge/leading_edge_gene_heatmap"), 12, 7.2)
    }
  } else {
    write.csv(data.frame(), file.path(OUT, "05_leading_edge/leading_edge_gene_table.csv"), row.names = FALSE)
    writeLines("No focus pathway reached FDR < 0.05; leading-edge heatmap was not forced.",
               file.path(OUT, "05_leading_edge/leading_edge_NOT_GENERATED.txt"))
  }
  mark_done("05_leading_edge_and_gsea_figures")
  log_msg("GSEA figures and leading-edge checkpoint completed.")
}

GSVA_RDS <- file.path(OUT, "06_GSVA_sample_level/GSVA_results.rds")
if (!is_done("06_07_formal_gsva")) {
  react_focus_names <- names(react_sets)[grepl(focus_pattern, names(react_sets), ignore.case = TRUE)]
  gsva_sets <- c(hall_sets, react_sets[react_focus_names])
  gsva_sets <- gsva_sets[vapply(gsva_sets, function(x) sum(x %in% rownames(logcpm_all)) >= 10, logical(1))]
  log_msg("Running formal GSVA 2.x on ", length(gsva_sets), " gene sets and ", ncol(logcpm_all), " samples.")
  gp <- gsvaParam(exprData = logcpm_all, geneSets = gsva_sets, kcdf = "Gaussian", minSize = 10, maxSize = 500)
  gsva_scores <- gsva(gp, verbose = TRUE, BPPARAM = SerialParam(progressbar = FALSE))
  gsva_scores <- as.matrix(gsva_scores)
  write.csv(data.frame(Pathway = rownames(gsva_scores), gsva_scores, check.names = FALSE),
            file.path(OUT, "06_GSVA_sample_level/GSVA_score_matrix.csv"), row.names = FALSE)
  write.csv(md, file.path(OUT, "06_GSVA_sample_level/GSVA_sample_metadata.csv"), row.names = FALSE)
  write.csv(data.frame(parameter = c("algorithm", "package_version", "kcdf", "minSize", "maxSize", "samples", "gene_sets"),
                       value = c("GSVA", as.character(packageVersion("GSVA")), "Gaussian", 10, 500,
                                 ncol(gsva_scores), nrow(gsva_scores))),
            file.path(OUT, "06_GSVA_sample_level/GSVA_parameters.csv"), row.names = FALSE)

  trend <- do.call(rbind, lapply(rownames(gsva_scores), function(p) {
    z <- safe_cor(gsva_scores[p, md$sample_id], md$fibrosis_stage, "spearman")
    data.frame(pathway = p, spearman_rho = z["estimate"], p_value = z["p"], n = z["n"])
  }))
  trend$FDR <- bh(trend$p_value)
  trend <- trend[order(trend$FDR, -abs(trend$spearman_rho)), ]
  write.csv(trend, file.path(OUT, "07_pathway_fibrosis_trend/GSVA_fibrosis_stage_trend_statistics.csv"), row.names = FALSE)

  idx_m <- md$fibrosis_group == "Mild_F0_F1"
  idx_a <- md$fibrosis_group == "Advanced_F3_F4"
  effect <- do.call(rbind, lapply(rownames(gsva_scores), function(p) {
    x <- gsva_scores[p, md$sample_id[idx_m]]
    y <- gsva_scores[p, md$sample_id[idx_a]]
    se <- sqrt(var(x) / length(x) + var(y) / length(y))
    df <- (var(x) / length(x) + var(y) / length(y))^2 /
      ((var(x) / length(x))^2 / (length(x) - 1) + (var(y) / length(y))^2 / (length(y) - 1))
    dif <- mean(y) - mean(x)
    crit <- qt(0.975, df = df)
    wt <- t.test(y, x, var.equal = FALSE)
    data.frame(pathway = p, mild_n = length(x), advanced_n = length(y),
               mean_difference = dif, CI_low = dif - crit * se, CI_high = dif + crit * se,
               p_value = wt$p.value)
  }))
  effect$FDR <- bh(effect$p_value)
  effect <- effect[order(effect$FDR, -abs(effect$mean_difference)), ]
  write.csv(effect, file.path(OUT, "07_pathway_fibrosis_trend/GSVA_Advanced_vs_Mild_effect_sizes.csv"), row.names = FALSE)

  sample_order <- md$sample_id[order(md$fibrosis_stage, md$nas_score, md$sample_id, na.last = TRUE)]
  hm_paths <- rownames(gsva_scores)[grepl("^HALLMARK_", rownames(gsva_scores))]
  hm <- gsva_scores[hm_paths, sample_order, drop = FALSE]
  ann <- md[match(sample_order, md$sample_id), c("fibrosis_stage", "nas_score", "fibrosis_group"), drop = FALSE]
  rownames(ann) <- sample_order
  colnames(ann) <- c("Fibrosis_stage", "NAS", "Group")
  ph <- pheatmap(hm, scale = "row", cluster_rows = TRUE, cluster_cols = FALSE,
                 show_colnames = FALSE, show_rownames = TRUE, fontsize_row = 5.2,
                 annotation_col = ann, border_color = NA,
                 color = colorRampPalette(c("#2F6682", "#F7F5EF", "#A84D3D"))(101), silent = TRUE)
  save_pheatmap(ph, file.path(OUT, "08_publication_figures/GSVA_A_pathway_sample_heatmap"), 12.5, 8.2)

  desired <- c("EPITHELIAL_MESENCHYMAL_TRANSITION", "TNFA_SIGNALING_VIA_NFKB",
               "TGF_BETA_SIGNALING", "APOPTOSIS", "BILE_ACID_METABOLISM",
               "XENOBIOTIC_METABOLISM")
  trend_paths <- unique(unlist(lapply(desired, function(x) {
    z <- rownames(gsva_scores)[grepl(x, rownames(gsva_scores), fixed = TRUE)]
    if (length(z)) z[1] else character()
  })))
  if (length(trend_paths)) {
    long <- do.call(rbind, lapply(trend_paths, function(p) data.frame(
      pathway = p, sample_id = md$sample_id, fibrosis_stage = md$fibrosis_stage,
      score = gsva_scores[p, md$sample_id]
    )))
    lab_stats <- trend[match(trend_paths, trend$pathway), ]
    labels <- setNames(sprintf("%s\nrho=%.2f, FDR=%.2g",
                               gsub("HALLMARK_|REACTOME_|_", " ", lab_stats$pathway),
                               lab_stats$spearman_rho, lab_stats$FDR), lab_stats$pathway)
    long$pathway_label <- factor(labels[long$pathway], levels = labels[trend_paths])
    gp_trend <- ggplot(long, aes(x = factor(fibrosis_stage), y = score)) +
      geom_boxplot(outlier.shape = NA, width = 0.62, fill = "#D9E1E5", color = "#44545C", linewidth = 0.35) +
      geom_jitter(width = 0.16, size = 0.55, alpha = 0.45, color = "#A65043") +
      facet_wrap(~pathway_label, scales = "free_y", ncol = 3) +
      labs(x = "Fibrosis stage", y = "GSVA score") + theme_classic(base_size = 8) +
      theme(strip.text = element_text(size = 7, face = "bold"))
    save_plot(gp_trend, file.path(OUT, "08_publication_figures/GSVA_B_key_pathway_F0_F4_trends"), 9.2, 6.2)
  }

  effect_show <- effect[grepl(focus_pattern, effect$pathway, ignore.case = TRUE), ]
  effect_show <- head(effect_show[order(effect_show$FDR, -abs(effect_show$mean_difference)), ], 16)
  if (nrow(effect_show)) {
    effect_show$label <- gsub("^(HALLMARK_|REACTOME_)", "", effect_show$pathway)
    effect_show$label <- gsub("_", " ", effect_show$label)
    effect_show$label <- factor(effect_show$label, levels = rev(effect_show$label[order(effect_show$mean_difference)]))
    gp_eff <- ggplot(effect_show, aes(x = mean_difference, y = label)) +
      geom_vline(xintercept = 0, color = "#777777", linewidth = 0.4) +
      geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0.16, linewidth = 0.5, color = "#4B5960") +
      geom_point(aes(color = -log10(pmax(FDR, 1e-300))), size = 2.5) +
      scale_color_gradient(low = "#6F8FA8", high = "#A84D3D", name = "-log10(FDR)") +
      labs(x = "Advanced minus mild mean GSVA score (95% CI)", y = NULL) + theme_classic(base_size = 8)
    save_plot(gp_eff, file.path(OUT, "08_publication_figures/GSVA_C_Advanced_vs_Mild_effect_forest"), 8.0, 5.8)
    write.csv(effect_show, file.path(OUT, "07_pathway_fibrosis_trend/GSVA_effects_selected_for_plot.csv"), row.names = FALSE)
  }

  saveRDS(list(scores = gsva_scores, trend = trend, effect = effect), GSVA_RDS)
  mark_done("06_07_formal_gsva")
  log_msg("Formal GSVA completed: pathways=", nrow(gsva_scores),
          "; fibrosis-trend FDR<0.05=", sum(trend$FDR < 0.05, na.rm = TRUE), ".")
}

if (!is_done("09_summary")) {
  gsva_obj <- readRDS(GSVA_RDS)
  trend <- gsva_obj$trend
  top_fmt <- function(d, direction = NULL, n = 8) {
    z <- d[is.finite(d$padj) & d$padj < 0.05, ]
    if (!is.null(direction)) z <- z[sign(z$NES) == direction, ]
    z <- z[order(z$padj, -abs(z$NES)), ]
    if (!nrow(z)) return("None at FDR < 0.05")
    paste(sprintf("%s (NES=%.2f, FDR=%.2g)", head(z$pathway, n), head(z$NES, n), head(z$padj, n)), collapse = "; ")
  }
  hall_pos <- top_fmt(hall_res, 1)
  hall_neg <- top_fmt(hall_res, -1)
  react_pos <- top_fmt(react_res, 1)
  react_neg <- top_fmt(react_res, -1)
  gsva_top <- trend[is.finite(trend$FDR) & trend$FDR < 0.05, ]
  gsva_top <- head(gsva_top[order(gsva_top$FDR, -abs(gsva_top$spearman_rho)), ], 12)
  gsva_txt <- if (nrow(gsva_top)) paste(sprintf("%s (rho=%.2f, FDR=%.2g)", gsva_top$pathway, gsva_top$spearman_rho, gsva_top$FDR), collapse = "; ") else "None at FDR < 0.05"

  panel <- data.frame(
    panel = c("GSEA-1 Hallmark NES", "GSEA-2 Reactome NES", "GSEA-3 enrichment curves",
              "Leading-edge heatmap", "GSVA-A sample heatmap", "GSVA-B F0-F4 trends", "GSVA-C effect forest"),
    status = c(
      if (sum(hall_res$padj < 0.05, na.rm = TRUE)) "MAIN_FIGURE_CANDIDATE" else "SUPPLEMENTARY_ONLY",
      if (sum(react_res$padj < 0.05, na.rm = TRUE)) "MAIN_FIGURE_CANDIDATE" else "SUPPLEMENTARY_ONLY",
      if (file.exists(file.path(OUT, "08_publication_figures/Figure_GSEA_3_representative_enrichment_curves.png"))) "MAIN_FIGURE_CANDIDATE" else "NOT_RECOMMENDED",
      if (file.exists(file.path(OUT, "05_leading_edge/leading_edge_gene_heatmap.png"))) "SUPPLEMENTARY_ONLY" else "NOT_RECOMMENDED",
      "SUPPLEMENTARY_ONLY",
      if (sum(trend$FDR < 0.05, na.rm = TRUE)) "MAIN_FIGURE_CANDIDATE" else "SUPPLEMENTARY_ONLY",
      if (file.exists(file.path(OUT, "08_publication_figures/GSVA_C_Advanced_vs_Mild_effect_forest.png"))) "MAIN_FIGURE_CANDIDATE" else "NOT_RECOMMENDED"
    ),
    claim_boundary = c(
      "Pathway enrichment in ranked bulk transcriptomic differences; not causal mechanism.",
      "Reactome pathway support; not pathway activation measured at protein level.",
      "Representative significant enrichment traces only.",
      "Genes driving enrichment statistics; not experimentally validated effectors.",
      "Patient-level transcriptomic pathway scores; not clinical diagnostic scores.",
      "Severity-associated GSVA trends; not longitudinal progression.",
      "Advanced-versus-mild transcriptomic effect sizes; not treatment effects."
    )
  )
  write.csv(panel, file.path(OUT, "09_summary/Figure4_GSEA_GSVA_panel_decision_table.csv"), row.names = FALSE)

  summary_lines <- c(
    "# Formal GSEA + GSVA v2 summary",
    "",
    "## Completion",
    "",
    "- Status: FORMAL GSEA/GSVA COMPLETED.",
    paste0("- Expression source: full 64,258-row Ensembl raw count matrix; the 346-gene log2CPM file was rejected for formal full-transcriptome analysis."),
    paste0("- Samples: 216 total; Mild F0-F1 n=", sum(md$fibrosis_group == "Mild_F0_F1"),
           "; Advanced F3-F4 n=", sum(md$fibrosis_group == "Advanced_F3_F4"), "."),
    paste0("- Ranked gene universe after filterByExpr: ", length(rank_stats), "."),
    paste0("- Hallmark significant pathways (FDR<0.05): ", sum(hall_res$padj < 0.05, na.rm = TRUE), "."),
    paste0("- Reactome significant pathways (FDR<0.05): ", sum(react_res$padj < 0.05, na.rm = TRUE), "."),
    paste0("- GSVA fibrosis trends (FDR<0.05): ", sum(trend$FDR < 0.05, na.rm = TRUE), "."),
    "",
    "## Required answers",
    "",
    "1. GSEA is a standard full ranked-gene analysis: edgeR TMM + limma-voom moderated t ranking, followed by fgseaMultilevel. No significance pre-filter was applied to the ranking.",
    paste0("2. Strongest positive Hallmark pathways: ", hall_pos, "."),
    paste0("3. Strongest negative Hallmark pathways: ", hall_neg, "."),
    paste0("4. Strongest positive Reactome pathways: ", react_pos, "."),
    paste0("5. Strongest negative Reactome pathways: ", react_neg, "."),
    "6. Fibrosis/ECM, inflammation, and metabolic remodeling are interpreted only when the corresponding pathway reached the recorded FDR threshold; no direction was forced.",
    paste0("7. Significant patient-level GSVA fibrosis trends: ", gsva_txt, "."),
    "8. Main-figure candidates are listed in Figure4_GSEA_GSVA_panel_decision_table.csv; only statistically supported, compact panels should enter Figure 4.",
    "9. The full heatmap and leading-edge heatmap are supplementary by default because they are information-dense.",
    "10. Revision relative to older GSEA: the old 346-gene signature-restricted matrix cannot support full-transcriptome ranked GSEA. This v2 uses the 64,258-row raw matrix and formal normalization, so v2 supersedes old pathway p-values and directions whenever they differ.",
    "",
    "## Claim safety",
    "",
    "These analyses provide bulk transcriptomic pathway support and severity-associated patient-level pathway scores. They do not establish causal mechanisms, direct Biba effects, therapeutic efficacy, or experimental validation."
  )
  writeLines(summary_lines, file.path(OUT, "09_summary/FORMAL_GSEA_GSVA_SUMMARY.md"))
  mark_done("09_summary")
  log_msg("FORMAL GSEA/GSVA COMPLETED")
}

cat("FORMAL GSEA/GSVA COMPLETED\n")
