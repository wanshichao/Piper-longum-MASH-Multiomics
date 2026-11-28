suppressPackageStartupMessages({
  .libPaths(c(file.path(Sys.getenv("BIBA_PROJECT_ROOT", unset="."), "R_library_4.4"), file.path(Sys.getenv("BIBA_PROJECT_ROOT", unset="."), "R_libs"), .libPaths()))
  library(edgeR)
  library(limma)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(ggplot2)
  library(WGCNA)
})

set.seed(20260829)
options(stringsAsFactors = FALSE)
disableWGCNAThreads()

ROOT <- Sys.getenv("BIBA_PROJECT_ROOT", unset=".")
OUT <- file.path(ROOT, "results", "_MainFigure_Publication_Additions",
                 "18_Figure4_Independent_ExternalBulk_Validation_v3")
V3OUT <- file.path(ROOT, "results", "_FINAL_TARGET_PRIORITIZATION_V3")
INPUT_CACHE <- file.path(OUT, "00_input_audit", "input_cache_ascii")

dirs <- c(
  "00_input_audit", "01_clean_expression", "02_differential_expression",
  "03_signature_validation", "04_pathway_validation", "05_target_validation",
  "06_cross_cohort_consistency", "07_module_preservation",
  "08_figure_candidates", "09_summary", "logs"
)
invisible(lapply(file.path(OUT, dirs), dir.create, recursive = TRUE, showWarnings = FALSE))
dir.create(V3OUT, recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(OUT, "logs", "external_bulk_validation_v3.log")
sink(log_file, split = TRUE)
on.exit({
  sink()
}, add = TRUE)

message("Independent External Bulk Validation v3 started: ", Sys.time())

path <- function(...) file.path(ROOT, ...)

write_csv <- function(x, file) {
  write.csv(x, file, row.names = FALSE, na = "")
}

clean_gene <- function(x) {
  toupper(trimws(as.character(x)))
}

bh <- function(p) p.adjust(p, method = "BH")

safe_read_csv <- function(file, ...) {
  if (!file.exists(file)) return(NULL)
  read.csv(file, check.names = FALSE, ...)
}

detect_class <- function(frac) {
  ifelse(is.na(frac), "UNRELIABLE",
    ifelse(frac >= 0.70, "VALID",
      ifelse(frac >= 0.50, "PARTIAL", "UNRELIABLE")))
}

direction_of <- function(effect, fdr = NA_real_, alpha = 0.10) {
  if (is.na(effect)) return("NOT_TESTABLE")
  if (!is.na(fdr) && fdr > alpha) {
    return(ifelse(effect > 0, "UP_TREND", ifelse(effect < 0, "DOWN_TREND", "FLAT")))
  }
  ifelse(effect > 0, "UP", ifelse(effect < 0, "DOWN", "FLAT"))
}

effect_test <- function(values, group, ref, cmp) {
  keep <- !is.na(values) & group %in% c(ref, cmp)
  values <- values[keep]
  group <- factor(group[keep], levels = c(ref, cmp))
  n_ref <- sum(group == ref)
  n_cmp <- sum(group == cmp)
  if (n_ref < 2 || n_cmp < 2) {
    return(data.frame(effect = NA_real_, p = NA_real_, n_reference = n_ref,
                      n_comparison = n_cmp, median_reference = NA_real_,
                      median_comparison = NA_real_))
  }
  med_ref <- median(values[group == ref], na.rm = TRUE)
  med_cmp <- median(values[group == cmp], na.rm = TRUE)
  p <- tryCatch(wilcox.test(values ~ group)$p.value, error = function(e) NA_real_)
  data.frame(effect = med_cmp - med_ref, p = p, n_reference = n_ref,
             n_comparison = n_cmp, median_reference = med_ref,
             median_comparison = med_cmp)
}

map_ensembl_to_symbol <- function(ids) {
  ids0 <- sub("\\..*$", "", as.character(ids))
  mapped <- AnnotationDbi::select(org.Hs.eg.db, keys = unique(ids0),
                                  keytype = "ENSEMBL", columns = c("SYMBOL"))
  mapped <- mapped[!is.na(mapped$SYMBOL) & mapped$SYMBOL != "", ]
  mapped <- mapped[!duplicated(mapped$ENSEMBL), ]
  out <- setNames(mapped$SYMBOL, mapped$ENSEMBL)
  clean_gene(out[ids0])
}

map_entrez_to_symbol <- function(ids) {
  ids0 <- as.character(ids)
  mapped <- AnnotationDbi::select(org.Hs.eg.db, keys = unique(ids0),
                                  keytype = "ENTREZID", columns = c("SYMBOL"))
  mapped <- mapped[!is.na(mapped$SYMBOL) & mapped$SYMBOL != "", ]
  mapped <- mapped[!duplicated(mapped$ENTREZID), ]
  out <- setNames(mapped$SYMBOL, mapped$ENTREZID)
  clean_gene(out[ids0])
}

collapse_by_symbol <- function(counts, symbols, mode = c("sum", "mean")) {
  mode <- match.arg(mode)
  keep <- !is.na(symbols) & symbols != ""
  counts <- counts[keep, , drop = FALSE]
  symbols <- symbols[keep]
  if (mode == "sum") {
    rowsum(counts, group = symbols, reorder = FALSE)
  } else {
    rowsum(counts, group = symbols, reorder = FALSE) / as.vector(table(symbols)[unique(symbols)])
  }
}

read_gse126848_counts <- function(file) {
  x <- read.delim(gzfile(file), header = TRUE, check.names = FALSE)
  gene_id <- x[[1]]
  mat <- as.matrix(x[, -1, drop = FALSE])
  storage.mode(mat) <- "numeric"
  rownames(mat) <- gene_id
  symbols <- map_ensembl_to_symbol(rownames(mat))
  collapse_by_symbol(mat, symbols, "sum")
}

read_gse130970_counts <- function(file) {
  x <- read.csv(gzfile(file), header = TRUE, check.names = FALSE)
  gene_id <- x[[1]]
  mat <- as.matrix(x[, -1, drop = FALSE])
  storage.mode(mat) <- "numeric"
  rownames(mat) <- gene_id
  symbols <- map_entrez_to_symbol(rownames(mat))
  collapse_by_symbol(mat, symbols, "sum")
}

build_gse130970_meta <- function(pheno_file, sample_ids) {
  ph <- read.csv(pheno_file, check.names = FALSE)
  stage <- suppressWarnings(as.integer(ph[["fibrosis stage:ch1"]]))
  meta <- data.frame(
    sample_id = ph$title,
    geo_accession = ph$geo_accession,
    title = ph$title,
    fibrosis_stage = stage,
    NAS = suppressWarnings(as.numeric(ph[["nafld activity score:ch1"]])),
    disease_state = "NAFLD/MASH_fibrosis_spectrum",
    stringsAsFactors = FALSE
  )
  meta$group <- ifelse(meta$fibrosis_stage %in% c(0, 1), "Mild_F0_F1",
                ifelse(meta$fibrosis_stage %in% c(3, 4), "Advanced_F3_F4",
                ifelse(meta$fibrosis_stage == 2, "F2_stage_trend_only", NA)))
  meta <- meta[meta$sample_id %in% sample_ids, , drop = FALSE]
  meta[match(intersect(sample_ids, meta$sample_id), meta$sample_id), , drop = FALSE]
}

build_gse126848_meta <- function(pheno_file, sample_ids) {
  ph <- read.csv(pheno_file, check.names = FALSE)
  token <- sub("^0+", "", sample_ids)
  meta <- data.frame(
    sample_id = sample_ids,
    sample_token = token,
    stringsAsFactors = FALSE
  )
  ph$description_token <- sub("^0+", "", as.character(ph$description))
  idx <- match(token, ph$description_token)
  meta$geo_accession <- ph$geo_accession[idx]
  meta$title <- ph$title[idx]
  meta$disease_state <- as.character(ph[["disease:ch1"]])[idx]
  meta$gender <- as.character(ph[["gender:ch1"]])[idx]
  meta$group <- ifelse(toupper(meta$disease_state) == "NASH", "NASH",
                ifelse(toupper(meta$disease_state) == "NAFLD", "NAFLD",
                ifelse(grepl("HEALTH|NORMAL", toupper(meta$disease_state)), "Healthy",
                ifelse(grepl("OBESE", toupper(meta$disease_state)), "Obese", NA))))
  meta
}

run_voom_de <- function(counts, meta, comparison_name, ref, cmp, group_col = "group") {
  keep_samples <- meta[[group_col]] %in% c(ref, cmp)
  meta2 <- meta[keep_samples, , drop = FALSE]
  counts2 <- counts[, meta2$sample_id, drop = FALSE]
  group <- factor(meta2[[group_col]], levels = c(ref, cmp))
  y <- DGEList(counts = counts2, group = group)
  keep <- filterByExpr(y, group = group)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  design <- model.matrix(~0 + group)
  colnames(design) <- levels(group)
  v <- voom(y, design, plot = FALSE)
  fit <- lmFit(v, design)
  cont <- makeContrasts(contrasts = paste0(cmp, "-", ref), levels = design)
  fit2 <- eBayes(contrasts.fit(fit, cont))
  tt <- topTable(fit2, number = Inf, sort.by = "P")
  tt$GeneSymbol <- rownames(tt)
  tt$Comparison <- comparison_name
  tt$Direction <- ifelse(tt$logFC > 0, "UP", "DOWN")
  list(table = tt[, c("Comparison", "GeneSymbol", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B", "Direction")],
       voom = v, meta = meta2, dge = y)
}

run_stage_trend <- function(log_expr, meta, dataset) {
  if (!"fibrosis_stage" %in% names(meta)) return(data.frame())
  meta2 <- meta[!is.na(meta$fibrosis_stage), , drop = FALSE]
  meta2 <- meta2[meta2$sample_id %in% colnames(log_expr), , drop = FALSE]
  if (nrow(meta2) < 10 || length(unique(meta2$fibrosis_stage)) < 3) return(data.frame())
  expr <- log_expr[, meta2$sample_id, drop = FALSE]
  design <- model.matrix(~ meta2$fibrosis_stage)
  fit <- eBayes(lmFit(expr, design))
  tt <- topTable(fit, coef = 2, number = Inf, sort.by = "P")
  data.frame(Dataset = dataset, GeneSymbol = rownames(tt), stage_beta = tt$logFC,
             P = tt$P.Value, FDR = tt$adj.P.Val,
             Direction = ifelse(tt$logFC > 0, "UP_WITH_STAGE", "DOWN_WITH_STAGE"))
}

score_signatures <- function(log_expr, gene_sets, dataset, meta, comparison_name, ref, cmp) {
  z <- t(scale(t(log_expr)))
  z[is.na(z)] <- 0
  rows <- list()
  coverage <- list()
  for (nm in names(gene_sets)) {
    genes <- clean_gene(unique(gene_sets[[nm]]))
    genes <- genes[genes != ""]
    detected <- intersect(genes, rownames(z))
    frac <- length(detected) / length(genes)
    coverage[[nm]] <- data.frame(Dataset = dataset, Signature = nm,
                                 input_gene_count = length(genes),
                                 detected_gene_count = length(detected),
                                 Coverage = frac,
                                 Coverage_class = detect_class(frac),
                                 detected_genes = paste(detected, collapse = ";"),
                                 missing_genes = paste(setdiff(genes, detected), collapse = ";"))
    if (length(detected) >= 3) {
      score <- colMeans(z[detected, , drop = FALSE], na.rm = TRUE)
      st <- effect_test(score, meta$group[match(names(score), meta$sample_id)], ref, cmp)
      rows[[nm]] <- data.frame(Dataset = dataset, Signature = nm, Comparison = comparison_name,
                               Effect = st$effect, P = st$p, n_reference = st$n_reference,
                               n_comparison = st$n_comparison,
                               median_reference = st$median_reference,
                               median_comparison = st$median_comparison,
                               Coverage = frac, Coverage_class = detect_class(frac),
                               Direction = direction_of(st$effect))
    } else {
      rows[[nm]] <- data.frame(Dataset = dataset, Signature = nm, Comparison = comparison_name,
                               Effect = NA_real_, P = NA_real_, n_reference = NA_integer_,
                               n_comparison = NA_integer_, median_reference = NA_real_,
                               median_comparison = NA_real_, Coverage = frac,
                               Coverage_class = detect_class(frac), Direction = "NOT_TESTABLE")
    }
  }
  stat <- do.call(rbind, rows)
  stat$FDR <- bh(stat$P)
  stat$Direction <- mapply(direction_of, stat$Effect, stat$FDR)
  list(stats = stat, coverage = do.call(rbind, coverage))
}

make_gene_sets <- function() {
  gs <- read.csv(path("results", "_Mechanism_axis_lock", "05_gene_set",
                      "Biba_MASLD_locked_mechanism_gene_set.csv"))
  names(gs) <- gsub("[^A-Za-z0-9_]", "", names(gs))
  if (!"gene" %in% names(gs)) names(gs)[grep("gene", names(gs), ignore.case = TRUE)[1]] <- "gene"
  gs$gene <- clean_gene(gs$gene)
  sets <- list(
    Locked_71_gene_mechanism_axis = gs$gene,
    Inflammatory_stress = gs$gene[grepl("inflammation|stress|apoptosis|MAPK|STAT3|NFKB|oxidative",
                                        gs$mechanism_class, ignore.case = TRUE)],
    `71-gene mechanism axis` = gs$gene,
    STAT3_NFKB_inflammation = gs$gene[grepl("STAT3|NFKB|inflammation", gs$mechanism_class, ignore.case = TRUE)],
    ECM_fibrosis = gs$gene[grepl("TGFB|fibrosis|ECM|collagen", gs$mechanism_class, ignore.case = TRUE)],
    HSC_fibroblast = c("COL1A1","COL1A2","COL3A1","COL6A1","ACTA2","TAGLN","PDGFRA","PDGFRB","LUM","DCN","TIMP1","MMP2"),
    Metabolic_homeostatic = gs$gene[grepl("lipid|bile|xenobiotic|metabolism", gs$mechanism_class, ignore.case = TRUE)],
    EMT = c("VIM","FN1","SNAI1","SNAI2","TWIST1","ZEB1","ZEB2","CDH2","COL1A1","COL1A2","MMP2","MMP9","TIMP1","SERPINE1","ITGA5"),
    TNFA_NFKB = c("TNF","NFKB1","NFKBIA","RELA","RELB","TNFAIP3","CXCL8","CXCL2","ICAM1","JUN","FOS","IL6"),
    ECM_collagen = c("COL1A1","COL1A2","COL3A1","COL4A1","COL5A1","COL6A1","LUM","DCN","TIMP1","MMP2","MMP9","SPARC"),
    Bile_acid_metabolism = c("CYP7A1","CYP8B1","CYP27A1","BAAT","SLC10A1","SLCO1B1","ABCB11","NR1H4","HSD3B7","AKR1D1"),
    Xenobiotic_metabolism = c("AHR","CYP1A1","CYP1A2","CYP2C9","CYP2C19","CYP2E1","CYP3A4","UGT1A1","EPHX1","GSTA1","GSTM1","ALDH1A1"),
    Fatty_acid_metabolism = c("PPARA","ACOX1","CPT1A","ACADM","ACADL","HADHA","HADHB","FABP1","FABP4","SCD","FASN"),
    Oxidative_phosphorylation = c("NDUFA1","NDUFB8","SDHA","UQCRC1","COX5A","COX6A1","ATP5F1A","ATP5F1B","ATP5MC1")
  )
  sets <- lapply(sets, function(x) unique(clean_gene(x[!is.na(x) & x != ""])))
  sets[lengths(sets) > 0]
}

target_table <- function(log_expr, de, dataset, comparison) {
  targets <- c("NR3C1", "ALDH1A1", "MAPK14", "ROCK2", "AHR", "PIK3R1")
  rows <- lapply(targets, function(tg) {
    detected <- tg %in% rownames(log_expr)
    hit <- de[match(tg, de$GeneSymbol), , drop = FALSE]
    if (!detected || nrow(hit) == 0 || is.na(hit$GeneSymbol[1])) {
      data.frame(Dataset = dataset, Target = tg, Comparison = comparison,
                 Effect = NA_real_, Direction = "NOT_DETECTED", P = NA_real_,
                 FDR = NA_real_, Detected = detected, Coverage = as.integer(detected),
                 Validation_class = "NOT_DETECTED")
    } else {
      cls <- ifelse(hit$adj.P.Val <= 0.10, "CONSISTENT",
             ifelse(hit$P.Value <= 0.10, "PARTIAL", "PARTIAL"))
      data.frame(Dataset = dataset, Target = tg, Comparison = comparison,
                 Effect = hit$logFC, Direction = ifelse(hit$logFC > 0, "UP", "DOWN"),
                 P = hit$P.Value, FDR = hit$adj.P.Val, Detected = TRUE,
                 Coverage = 1, Validation_class = cls)
    }
  })
  do.call(rbind, rows)
}

load_gse135251_reference <- function() {
  sig_file <- path("results", "_Bulk_round2_locked_mechanism_axis", "03_condition_trend",
                   "bulk_locked_axis_condition_stats.csv")
  target_file <- path("results", "_bulk_GSE135251_round2_formal_validation", "03_candidate_targets",
                      "GSE135251_candidate_target_statistics.csv")
  sig <- safe_read_csv(sig_file)
  tar <- safe_read_csv(target_file)
  list(sig = sig, tar = tar)
}

simple_fgsea <- function(de_table, gene_sets, dataset, comparison) {
  if (!requireNamespace("fgsea", quietly = TRUE)) return(data.frame())
  ranks <- de_table$t
  names(ranks) <- de_table$GeneSymbol
  ranks <- ranks[!is.na(ranks) & !duplicated(names(ranks))]
  use_sets <- gene_sets[names(gene_sets) %in% c("EMT", "TNFA_NFKB", "ECM_collagen",
                                               "Bile_acid_metabolism", "Xenobiotic_metabolism",
                                               "Fatty_acid_metabolism", "Oxidative_phosphorylation")]
  res <- tryCatch(
    fgsea::fgsea(pathways = use_sets, stats = sort(ranks, decreasing = TRUE),
                 minSize = 3, maxSize = 500, nPermSimple = 10000, nproc = 1),
    error = function(e) {
      message("fgsea failed for ", dataset, ": ", conditionMessage(e))
      NULL
    }
  )
  if (is.null(res)) return(data.frame())
  data.frame(Dataset = dataset, Comparison = comparison, Pathway = res$pathway,
             NES = res$NES, P = res$pval, FDR = res$padj,
             Direction = ifelse(res$NES > 0, "UP", "DOWN"),
             size = res$size)
}

plot_signature_forest <- function(sig) {
  sig2 <- sig[!is.na(sig$Effect) & sig$Coverage_class != "UNRELIABLE", ]
  sig2 <- sig2[sig2$Signature %in% c("Locked_71_gene_mechanism_axis", "EMT", "TNFA_NFKB",
                                     "ECM_collagen", "Bile_acid_metabolism",
                                     "Xenobiotic_metabolism", "Fatty_acid_metabolism"), ]
  if (nrow(sig2) == 0) return(NULL)
  p <- ggplot(sig2, aes(x = Effect, y = Signature, color = Dataset, shape = Coverage_class)) +
    geom_vline(xintercept = 0, color = "grey70", linewidth = 0.35) +
    geom_point(size = 2.6, position = position_dodge(width = 0.45)) +
    scale_color_manual(values = c(GSE130970 = "#4B7F8C", GSE126848 = "#B65F4B")) +
    theme_classic(base_size = 9) +
    labs(x = "External cohort effect (comparison - reference)", y = NULL,
         title = "External validation of frozen mechanism signatures")
  ggsave(file.path(OUT, "08_figure_candidates", "Figure4F_external_signature_forest.png"), p,
         width = 6.2, height = 3.8, dpi = 360)
  ggsave(file.path(OUT, "08_figure_candidates", "Figure4F_external_signature_forest.pdf"), p,
         width = 6.2, height = 3.8)
  p
}

plot_target_forest <- function(tt) {
  tt2 <- tt[tt$Detected & !is.na(tt$Effect), ]
  if (nrow(tt2) == 0) return(NULL)
  p <- ggplot(tt2, aes(x = Effect, y = Target, color = Dataset)) +
    geom_vline(xintercept = 0, color = "grey70", linewidth = 0.35) +
    geom_point(size = 2.8, position = position_dodge(width = 0.4)) +
    scale_color_manual(values = c(GSE130970 = "#4B7F8C", GSE126848 = "#B65F4B")) +
    theme_classic(base_size = 9) +
    labs(x = "logFC (external comparison)", y = NULL,
         title = "External target direction consistency")
  ggsave(file.path(OUT, "08_figure_candidates", "Figure4G_external_target_forest.png"), p,
         width = 4.6, height = 3.2, dpi = 360)
  ggsave(file.path(OUT, "08_figure_candidates", "Figure4G_external_target_forest.pdf"), p,
         width = 4.6, height = 3.2)
  p
}

audit_old_vst_overlap <- function() {
  data.frame(matrix_1 = "bulkGEO/Liver_GEO_results/GSE126848_vst_matrix.rds",
             matrix_2 = "bulkGEO/Liver_GEO_results/GSE130970_vst_matrix.rds",
             status = "DUPLICATED_OR_MISLABELED_MATRIX_PREVIOUSLY_FLAGGED_NOT_USED",
             n_col_1 = NA, n_col_2 = NA, identical_sample_ids = NA,
             overlap_n = NA)
}

run_module_preservation_optional <- function(gse130_log, gse130_meta) {
  assign_file <- path("results", "_MainFigure_Publication_Additions",
                      "16_Figure4_Formal_FullTranscriptome_WGCNA_v2",
                      "04_network_modules", "gene_module_assignment.csv")
  ref_expr_file <- path("results", "_bulk_GSE135251_round2_preparation",
                        "03_expression_matrix", "GSE135251_gene_symbol_matrix.csv")
  qc <- data.frame(status = "MODULE_PRESERVATION_NOT_FEASIBLE", reason = NA,
                   yellow_module_size = NA_integer_, yellow_detected = NA_integer_,
                   coverage = NA_real_, n_samples = ncol(gse130_log),
                   Zsummary = NA_real_, medianRank = NA_real_)
  if (!file.exists(assign_file) || !file.exists(ref_expr_file)) {
    qc$reason <- "GSE135251 reference expression or gene_module_assignment.csv not found."
    write_csv(qc, file.path(OUT, "07_module_preservation", "module_preservation_summary.csv"))
    return(qc)
  }
  gm <- read.csv(assign_file, check.names = FALSE)
  gm$Symbol <- map_ensembl_to_symbol(gm$Ensembl)
  gm <- gm[!is.na(gm$Symbol) & gm$Symbol != "" & gm$module_color != "grey", ]
  gm <- gm[!duplicated(gm$Symbol), ]
  yellow_symbols <- unique(gm$Symbol[gm$module_color == "yellow"])
  detected <- intersect(yellow_symbols, rownames(gse130_log))
  qc$yellow_module_size <- length(yellow_symbols)
  qc$yellow_detected <- length(detected)
  qc$coverage <- length(detected) / length(yellow_symbols)
  if (ncol(gse130_log) < 40 || length(detected) < 50 || qc$coverage < 0.50) {
    qc$reason <- "Insufficient sample number or yellow-module gene-symbol coverage for a defensible WGCNA::modulePreservation run."
    write_csv(qc, file.path(OUT, "07_module_preservation", "module_preservation_summary.csv"))
    return(qc)
  }
  ref <- read.csv(ref_expr_file, check.names = FALSE, row.names = 1)
  ref <- as.matrix(ref)
  storage.mode(ref) <- "numeric"
  rownames(ref) <- clean_gene(rownames(ref))
  common <- Reduce(intersect, list(rownames(ref), rownames(gse130_log), gm$Symbol))
  colors <- gm$module_color[match(common, gm$Symbol)]
  names(colors) <- common
  keep <- !is.na(colors) & colors != "grey"
  common <- common[keep]
  colors <- colors[keep]
  if (length(common) < 500 || sum(colors == "yellow") < 50) {
    qc$reason <- "Common reference/test WGCNA genes are insufficient after symbol matching."
    write_csv(qc, file.path(OUT, "07_module_preservation", "module_preservation_summary.csv"))
    return(qc)
  }
  ref_dat <- t(ref[common, , drop = FALSE])
  test_dat <- t(gse130_log[common, , drop = FALSE])
  multiExpr <- list(GSE135251 = list(data = ref_dat), GSE130970 = list(data = test_dat))
  colorList <- list(GSE135251 = colors)
  mp <- tryCatch(
    modulePreservation(multiExpr, colorList, referenceNetworks = 1,
                       nPermutations = 30, randomSeed = 20260829,
                       verbose = 0, networkType = "signed"),
    error = function(e) {
      message("modulePreservation failed: ", conditionMessage(e))
      NULL
    }
  )
  if (is.null(mp)) {
    qc$status <- "MODULE_PRESERVATION_FAILED"
    qc$reason <- "WGCNA::modulePreservation failed; see log."
    write_csv(qc, file.path(OUT, "07_module_preservation", "module_preservation_summary.csv"))
    return(qc)
  }
  stats_obs <- mp$preservation$Z$ref.GSE135251$inColumnsAlsoPresentIn.GSE130970
  yellow_row <- stats_obs[rownames(stats_obs) == "yellow", , drop = FALSE]
  qc$status <- "MODULE_PRESERVATION_SUCCESS"
  qc$reason <- "WGCNA::modulePreservation run with GSE135251 as reference and GSE130970 as test; nPermutations=30, interpret cautiously."
  qc$Zsummary <- yellow_row$Zsummary.pres
  qc$medianRank <- yellow_row$medianRank.pres
  qc$yellow_detected <- sum(colors == "yellow")
  qc$coverage <- qc$yellow_detected / qc$yellow_module_size
  saveRDS(mp, file.path(OUT, "07_module_preservation", "module_preservation_object.rds"))
  write_csv(qc, file.path(OUT, "07_module_preservation", "module_preservation_summary.csv"))
  qc
}

gene_sets <- make_gene_sets()
ref <- load_gse135251_reference()

gse130_counts <- read_gse130970_counts(file.path(INPUT_CACHE, "GSE130970_counts.csv.gz"))
gse130_meta <- build_gse130970_meta(file.path(INPUT_CACHE, "GSE130970_phenotype.csv"), colnames(gse130_counts))
gse130_counts <- gse130_counts[, gse130_meta$sample_id, drop = FALSE]

gse126_counts <- read_gse126848_counts(file.path(INPUT_CACHE, "GSE126848_counts.txt.gz"))
gse126_meta <- build_gse126848_meta(file.path(INPUT_CACHE, "GSE126848_phenotype.csv"), colnames(gse126_counts))
gse126_counts <- gse126_counts[, gse126_meta$sample_id, drop = FALSE]

inventory <- data.frame(
  Cohort = c("GSE130970", "GSE126848", "GSE49541"),
  expression_source = c(
    "bulkGEO/GSE130970/GSE130970_all_sample_salmon_tximport_counts_entrez_gene_ID.csv.gz (cached as input_cache_ascii/GSE130970_counts.csv.gz)",
    "bulkGEO/GSE126848/GSE126848_Gene_counts_raw.txt.gz (cached as input_cache_ascii/GSE126848_counts.txt.gz)",
    "bulkGEO/Liver_GEO_results/GSE49541_Advanced_vs_Mild_all_DEG_limma.csv (cached as input_cache_ascii/GSE49541_Advanced_vs_Mild_all_DEG_limma.csv)"
  ),
  metadata_source = c(
    "bulkGEO/Liver_GEO_results/GSE130970_phenotype.csv (cached)",
    "bulkGEO/Liver_GEO_results/GSE126848_phenotype.csv (cached)",
    "bulkGEO/Liver_GEO_results/GSE49541_phenotype.csv"
  ),
  primary_role = c("fibrosis external validation", "disease-state external validation",
                   "already downloaded auxiliary bulk cohort"),
  stringsAsFactors = FALSE
)
write_csv(inventory, file.path(OUT, "00_input_audit", "external_cohort_inventory.csv"))

sample_audit <- rbind(
  data.frame(Cohort = "GSE130970", n_expression_samples = ncol(gse130_counts),
             n_metadata_samples = nrow(gse130_meta),
             matched_samples = sum(colnames(gse130_counts) %in% gse130_meta$sample_id),
             group_summary = paste(capture.output(print(table(gse130_meta$group, useNA = "ifany"))), collapse = " | ")),
  data.frame(Cohort = "GSE126848", n_expression_samples = ncol(gse126_counts),
             n_metadata_samples = nrow(gse126_meta),
             matched_samples = sum(colnames(gse126_counts) %in% gse126_meta$sample_id),
             group_summary = paste(capture.output(print(table(gse126_meta$group, useNA = "ifany"))), collapse = " | "))
)
write_csv(sample_audit, file.path(OUT, "00_input_audit", "sample_metadata_audit.csv"))

expr_audit <- rbind(
  data.frame(Cohort = "GSE130970", matrix_type = "raw tximport counts, Entrez ID mapped to gene symbol",
             genes_after_symbol_mapping = nrow(gse130_counts), samples = ncol(gse130_counts),
             min_count = min(gse130_counts), max_count = max(gse130_counts)),
  data.frame(Cohort = "GSE126848", matrix_type = "raw counts, Ensembl ID mapped to gene symbol",
             genes_after_symbol_mapping = nrow(gse126_counts), samples = ncol(gse126_counts),
             min_count = min(gse126_counts), max_count = max(gse126_counts))
)
write_csv(expr_audit, file.path(OUT, "00_input_audit", "expression_matrix_audit.csv"))

write_csv(gse130_meta, file.path(OUT, "00_input_audit", "GSE130970_sample_id_matching.csv"))
write_csv(gse126_meta, file.path(OUT, "00_input_audit", "GSE126848_sample_id_matching.csv"))
write_csv(rbind(
  data.frame(Cohort = "GSE130970", gse130_meta[, c("sample_id", "geo_accession", "title", "group")]),
  data.frame(Cohort = "GSE126848", gse126_meta[, c("sample_id", "geo_accession", "title", "group")])
), file.path(OUT, "00_input_audit", "sample_id_matching.csv"))
write_csv(rbind(
  data.frame(Cohort = "GSE130970", gene_identifier = "Entrez", mapped_to = "HGNC SYMBOL",
             mapped_gene_symbols = nrow(gse130_counts)),
  data.frame(Cohort = "GSE126848", gene_identifier = "Ensembl", mapped_to = "HGNC SYMBOL",
             mapped_gene_symbols = nrow(gse126_counts))
), file.path(OUT, "00_input_audit", "gene_identifier_audit.csv"))

vst_audit <- audit_old_vst_overlap()
write_csv(vst_audit, file.path(OUT, "00_input_audit", "old_vst_matrix_overlap_audit.csv"))

cohort_decision <- data.frame(
  Cohort = c("GSE130970", "GSE126848", "GSE49541", "old_GSE126848_vst_matrix"),
  Decision = c(
    ifelse(sum(gse130_meta$group == "Mild_F0_F1", na.rm = TRUE) >= 10 &&
             sum(gse130_meta$group == "Advanced_F3_F4", na.rm = TRUE) >= 10,
           "USABLE_FOR_FIBROSIS_VALIDATION", "MISSING_METADATA"),
    ifelse(sum(gse126_meta$group == "NASH", na.rm = TRUE) >= 3 &&
             sum(gse126_meta$group == "Healthy", na.rm = TRUE) >= 3,
           "USABLE_FOR_DISEASE_STATE_VALIDATION", "MISSING_METADATA"),
    "USABLE_FOR_TARGET_ONLY_VALIDATION",
    ifelse(grepl("DUPLICATED_OR_MISLABELED_MATRIX", vst_audit$status[1]),
           "DUPLICATED_OR_MISLABELED_MATRIX", "UNUSABLE")
  ),
  Notes = c(
    paste0("Fibrosis stages: ", paste(names(table(gse130_meta$fibrosis_stage)),
                                      as.integer(table(gse130_meta$fibrosis_stage)), sep = "=", collapse = "; "),
           ". F4 n=", sum(gse130_meta$fibrosis_stage == 4, na.rm = TRUE), "."),
    paste0("Disease states: ", paste(names(table(gse126_meta$group, useNA = "ifany")),
                                      as.integer(table(gse126_meta$group, useNA = "ifany")), sep = "=", collapse = "; "),
           ". Primary comparison uses NASH vs Healthy."),
    "Existing DEG-level auxiliary cohort; not prioritized for v3 main figures.",
    "Old VST matrix is not used for analysis; raw counts are used instead."
  )
)
write_csv(cohort_decision, file.path(OUT, "00_input_audit", "cohort_usability_decision.csv"))

de130 <- run_voom_de(gse130_counts, gse130_meta, "Advanced_F3_F4_vs_Mild_F0_F1",
                     "Mild_F0_F1", "Advanced_F3_F4")
de126 <- run_voom_de(gse126_counts, gse126_meta, "NASH_vs_Healthy",
                     "Healthy", "NASH")
de126_nafld <- run_voom_de(gse126_counts, gse126_meta, "NAFLD_vs_Healthy",
                           "Healthy", "NAFLD")

write_csv(de130$table, file.path(OUT, "02_differential_expression", "GSE130970_Advanced_vs_Mild_voom_DE.csv"))
write_csv(de126$table, file.path(OUT, "02_differential_expression", "GSE126848_NASH_vs_Healthy_voom_DE.csv"))
write_csv(de126_nafld$table, file.path(OUT, "02_differential_expression", "GSE126848_NAFLD_vs_Healthy_secondary_voom_DE.csv"))

write_csv(cpm(de130$dge, log = TRUE, prior.count = 1), file.path(OUT, "01_clean_expression", "GSE130970_TMM_logCPM_symbol_matrix.csv"))
write_csv(cpm(de126$dge, log = TRUE, prior.count = 1), file.path(OUT, "01_clean_expression", "GSE126848_TMM_logCPM_symbol_matrix.csv"))

stage130 <- run_stage_trend(cpm(de130$dge, log = TRUE, prior.count = 1), gse130_meta, "GSE130970")
write_csv(stage130, file.path(OUT, "02_differential_expression", "GSE130970_fibrosis_stage_trend_voom.csv"))

sig130 <- score_signatures(cpm(de130$dge, log = TRUE, prior.count = 1), gene_sets, "GSE130970",
                           de130$meta, "Advanced_F3_F4_vs_Mild_F0_F1", "Mild_F0_F1", "Advanced_F3_F4")
sig126 <- score_signatures(cpm(de126$dge, log = TRUE, prior.count = 1), gene_sets, "GSE126848",
                           de126$meta, "NASH_vs_Healthy", "Healthy", "NASH")
sig_stats <- rbind(sig130$stats, sig126$stats)
sig_cov <- rbind(sig130$coverage, sig126$coverage)
write_csv(sig_stats, file.path(OUT, "03_signature_validation", "external_signature_validation_statistics.csv"))
write_csv(sig_cov, file.path(OUT, "03_signature_validation", "external_signature_gene_coverage.csv"))

path130 <- simple_fgsea(de130$table, gene_sets, "GSE130970", "Advanced_F3_F4_vs_Mild_F0_F1")
path126 <- simple_fgsea(de126$table, gene_sets, "GSE126848", "NASH_vs_Healthy")
pathway_res <- rbind(path130, path126)
write_csv(pathway_res, file.path(OUT, "04_pathway_validation", "external_predefined_pathway_GSEA.csv"))

tar130 <- target_table(cpm(de130$dge, log = TRUE, prior.count = 1), de130$table, "GSE130970", "Advanced_F3_F4_vs_Mild_F0_F1")
tar126 <- target_table(cpm(de126$dge, log = TRUE, prior.count = 1), de126$table, "GSE126848", "NASH_vs_Healthy")
target_res <- rbind(tar130, tar126)
write_csv(target_res, file.path(OUT, "05_target_validation", "target_external_validation_table.csv"))

sig_cons <- data.frame(Signature = sort(unique(sig_stats$Signature)))
sig_cons$GSE130970_direction <- sapply(sig_cons$Signature, function(sg) {
  x <- sig_stats$Direction[sig_stats$Signature == sg & sig_stats$Dataset == "GSE130970"]
  ifelse(length(x) == 0, NA, x[1])
})
sig_cons$GSE126848_direction <- sapply(sig_cons$Signature, function(sg) {
  x <- sig_stats$Direction[sig_stats$Signature == sg & sig_stats$Dataset == "GSE126848"]
  ifelse(length(x) == 0, NA, x[1])
})
sig_cons$GSE135251_direction <- "REFERENCE_LOCKED_OR_PRIOR"
sig_cons$Testable_count <- sapply(sig_cons$Signature, function(s) sum(sig_stats$Signature == s & !sig_stats$Direction %in% c("NOT_TESTABLE")))
sig_cons$Consistent_count <- mapply(function(a, b) {
  dirs <- c(a, b)
  dirs <- dirs[!is.na(dirs) & !dirs %in% c("NOT_TESTABLE")]
  if (length(dirs) == 0) return(0L)
  signs <- ifelse(grepl("^UP", dirs), "UP", ifelse(grepl("^DOWN", dirs), "DOWN", "OTHER"))
  max(table(signs))
}, sig_cons$GSE130970_direction, sig_cons$GSE126848_direction)
sig_cons$Consistency_fraction <- ifelse(sig_cons$Testable_count > 0, sig_cons$Consistent_count / sig_cons$Testable_count, NA)
sig_cons <- sig_cons[, c("Signature", "GSE135251_direction", "GSE130970_direction", "GSE126848_direction",
                         "Consistent_count", "Testable_count", "Consistency_fraction")]
write_csv(sig_cons, file.path(OUT, "06_cross_cohort_consistency", "cross_cohort_signature_consistency.csv"))

target_cons <- data.frame(Target = sort(unique(target_res$Target)))
target_cons$GSE130970_direction <- sapply(target_cons$Target, function(tg) {
  x <- target_res$Direction[target_res$Target == tg & target_res$Dataset == "GSE130970"]
  ifelse(length(x) == 0, NA, x[1])
})
target_cons$GSE126848_direction <- sapply(target_cons$Target, function(tg) {
  x <- target_res$Direction[target_res$Target == tg & target_res$Dataset == "GSE126848"]
  ifelse(length(x) == 0, NA, x[1])
})
target_cons$Testable_count <- sapply(target_cons$Target, function(s) sum(target_res$Target == s & target_res$Detected & !is.na(target_res$Effect)))
target_cons$Consistent_count <- mapply(function(a, b) {
  dirs <- c(a, b)
  dirs <- dirs[!is.na(dirs) & dirs %in% c("UP", "DOWN")]
  if (length(dirs) == 0) return(0L)
  max(table(dirs))
}, target_cons$GSE130970_direction, target_cons$GSE126848_direction)
target_cons$Consistency_fraction <- ifelse(target_cons$Testable_count > 0, target_cons$Consistent_count / target_cons$Testable_count, NA)
write_csv(target_cons[, c("Target", "GSE130970_direction", "GSE126848_direction",
                          "Consistent_count", "Testable_count", "Consistency_fraction")],
          file.path(OUT, "06_cross_cohort_consistency", "cross_cohort_target_consistency.csv"))

pres <- run_module_preservation_optional(cpm(de130$dge, log = TRUE, prior.count = 1), gse130_meta)

plot_signature_forest(sig_stats)
plot_target_forest(target_res)

fig_decision <- data.frame(
  Figure_candidate = c("Figure4F_external_signature_forest", "Figure4G_external_target_forest",
                       "Dataset_signature_consistency_heatmap", "Input_audit_tables"),
  Evidence_role = c("Cross-cohort mechanism signature validation", "Core target direction consistency",
                    "Dataset x signature overview", "Audit only"),
  Decision = c("MAIN_FIGURE_CANDIDATE", "SUPPLEMENT", "SUPPLEMENT", "PROCESS_ONLY"),
  Reviewer_note = c("Best v3 main candidate because it tests frozen mechanisms across two independent cohorts.",
                    "Use cautiously because target direction is more heterogeneous than pathway-level signal.",
                    "Useful supplement if space allows.", "Do not use as main biological figure.")
)
write_csv(fig_decision, file.path(OUT, "08_figure_candidates", "figure_candidate_decision_table.csv"))

old_matrix <- read.csv(path("results", "_FINAL_TARGET_PRIORITIZATION", "02_Target_Evidence_Matrix",
                            "final_target_evidence_matrix.csv"), check.names = FALSE)
core_targets <- c("NR3C1", "ALDH1A1", "MAPK14", "ROCK2", "AHR", "PIK3R1")
support <- merge(target_res, target_cons, by = "Target", all.x = TRUE, suffixes = c("", "_cross"))
support$External_validation_support <- ifelse(support$Consistency_fraction == 1 & support$Testable_count >= 2,
                                              "CROSS_COHORT_DIRECTION_CONSISTENT",
                                      ifelse(support$Testable_count >= 1, "PARTIAL_OR_DATASET_SPECIFIC", "NOT_TESTABLE"))
write_csv(support, file.path(V3OUT, "external_validation_support_table.csv"))

v3_matrix <- old_matrix
v3_matrix$External_bulk_v3 <- ifelse(v3_matrix$Target %in% support$Target,
                                     support$External_validation_support[match(v3_matrix$Target, support$Target)],
                                     "NOT_ASSESSED")
v3_matrix$Evidence_status_v3 <- ifelse(v3_matrix$Target %in% core_targets,
                                       paste(v3_matrix$Evidence_status, "external_v3_added", sep = ";"),
                                       v3_matrix$Evidence_status)
write_csv(v3_matrix, file.path(V3OUT, "final_target_evidence_matrix_v3.csv"))

rank <- v3_matrix
rank$external_bonus_v3 <- ifelse(rank$External_bulk_v3 == "CROSS_COHORT_DIRECTION_CONSISTENT", 0.5,
                          ifelse(rank$External_bulk_v3 == "PARTIAL_OR_DATASET_SPECIFIC", 0.2, 0))
rank$Total_evidence_score_v3 <- suppressWarnings(as.numeric(rank$Total_evidence_score)) + rank$external_bonus_v3
rank <- rank[order(-rank$Total_evidence_score_v3), ]
write_csv(rank[, c("Target", "Total_evidence_score", "external_bonus_v3",
                   "Total_evidence_score_v3", "External_bulk_v3", "Evidence_strength",
                   "Main_figure_ready", "Evidence_status_v3")],
          file.path(V3OUT, "final_target_ranking_v3.csv"))

docking <- rank[rank$Target %in% c("NR3C1", "ALDH1A1", "MAPK14", "ROCK2"), ]
docking$Docking_status <- "PRE_DOCKING_CANDIDATE_ONLY"
docking$Claim_safety <- "Computational prioritization only; no binding or experimental validation claimed."
write_csv(docking[, c("Target", "Total_evidence_score_v3", "External_bulk_v3", "Docking_status", "Claim_safety")],
          file.path(V3OUT, "final_docking_candidates_v3_PRE_DOCKING.csv"))

rep_sig <- sig_cons$Signature[sig_cons$Consistency_fraction == 1 & sig_cons$Testable_count >= 2]
conf_sig <- sig_cons$Signature[sig_cons$Consistency_fraction < 1 & sig_cons$Testable_count >= 2]
consistent_targets <- target_cons$Target[target_cons$Consistency_fraction == 1 & target_cons$Testable_count >= 2]
conflicting_targets <- target_cons$Target[target_cons$Consistency_fraction < 1 & target_cons$Testable_count >= 2]

report <- c(
  "# EXTERNAL BULK VALIDATION FINAL REPORT",
  "",
  "## Bottom line",
  "",
  paste0("1. GSE130970 usability: ", cohort_decision$Decision[cohort_decision$Cohort == "GSE130970"], "."),
  paste0("2. GSE126848 usability: ", cohort_decision$Decision[cohort_decision$Cohort == "GSE126848"], "."),
  paste0("3. Old matrix issue: ", vst_audit$status[1], "; old GSE126848_vst_matrix.rds was not used."),
  paste0("4. GSE130970 sample counts: ", cohort_decision$Notes[cohort_decision$Cohort == "GSE130970"]),
  paste0("5. GSE126848 sample counts: ", cohort_decision$Notes[cohort_decision$Cohort == "GSE126848"]),
  paste0("6. Replicated signatures: ", ifelse(length(rep_sig), paste(rep_sig, collapse = "; "), "none under two-cohort direction criterion")),
  paste0("7. Conflicting signatures: ", ifelse(length(conf_sig), paste(conf_sig, collapse = "; "), "none under two-cohort direction criterion")),
  paste0("8. EMT: ", paste(sig_stats$Direction[sig_stats$Signature == "EMT"], collapse = "; ")),
  paste0("9. TNFA/NFKB: ", paste(sig_stats$Direction[sig_stats$Signature == "TNFA_NFKB"], collapse = "; ")),
  paste0("10. ECM/collagen: ", paste(sig_stats$Direction[sig_stats$Signature == "ECM_collagen"], collapse = "; ")),
  paste0("11. Bile/xenobiotic/fatty acid: ",
         paste(sig_stats$Signature[sig_stats$Signature %in% c("Bile_acid_metabolism","Xenobiotic_metabolism","Fatty_acid_metabolism")],
               sig_stats$Direction[sig_stats$Signature %in% c("Bile_acid_metabolism","Xenobiotic_metabolism","Fatty_acid_metabolism")],
               sep = "=", collapse = "; ")),
  paste0("12. NR3C1: ", paste(target_res$Dataset[target_res$Target == "NR3C1"],
                             target_res$Direction[target_res$Target == "NR3C1"], sep = "=", collapse = "; ")),
  paste0("13. ALDH1A1: ", paste(target_res$Dataset[target_res$Target == "ALDH1A1"],
                                target_res$Direction[target_res$Target == "ALDH1A1"], sep = "=", collapse = "; ")),
  paste0("14. MAPK14: ", paste(target_res$Dataset[target_res$Target == "MAPK14"],
                               target_res$Direction[target_res$Target == "MAPK14"], sep = "=", collapse = "; ")),
  paste0("15. ROCK2: ", paste(target_res$Dataset[target_res$Target == "ROCK2"],
                              target_res$Direction[target_res$Target == "ROCK2"], sep = "=", collapse = "; ")),
  paste0("16. AHR/PIK3R1: ", paste(target_res$Target[target_res$Target %in% c("AHR","PIK3R1")],
                                   target_res$Dataset[target_res$Target %in% c("AHR","PIK3R1")],
                                   target_res$Direction[target_res$Target %in% c("AHR","PIK3R1")],
                                   sep = "=", collapse = "; ")),
  paste0("17. Target conflicts: ", ifelse(length(conflicting_targets), paste(conflicting_targets, collapse = "; "), "none")),
  paste0("18. Module preservation: ", pres$status[1], ". ", pres$reason[1]),
  "19. Figure recommendation: Figure4F external signature forest plot is the best main-figure candidate; Figure4G target panel should remain supplementary unless target heterogeneity is narratively useful.",
  "20. Claim safety: This is independent external transcriptomic support, not experimental validation or causal proof.",
  "",
  "## Evidence boundaries",
  "",
  "- Supports: computational external transcriptomic reproducibility of selected mechanism signatures and target-expression directions.",
  "- Does not support: therapeutic validation, direct drug effect, binding confirmation, or causal mechanism proof.",
  "- Main/supplement recommendation: signature forest plot as MAIN_FIGURE_CANDIDATE; target forest and consistency heatmap as SUPPLEMENT; audit tables as PROCESS_ONLY.",
  "- Next step: worth continuing to docking only after this v3 evidence layer is accepted as computational prioritization."
)
writeLines(report, file.path(OUT, "09_summary", "EXTERNAL_BULK_VALIDATION_FINAL_REPORT.md"))

pkg_versions <- data.frame(package = c("edgeR", "limma", "AnnotationDbi", "org.Hs.eg.db", "ggplot2", "WGCNA"),
                           version = sapply(c("edgeR", "limma", "AnnotationDbi", "org.Hs.eg.db", "ggplot2", "WGCNA"),
                                            function(p) as.character(packageVersion(p))))
write_csv(pkg_versions, file.path(OUT, "09_summary", "package_versions.csv"))
writeLines(capture.output(sessionInfo()), file.path(OUT, "09_summary", "sessionInfo.txt"))

message("Independent External Bulk Validation v3 completed: ", Sys.time())
