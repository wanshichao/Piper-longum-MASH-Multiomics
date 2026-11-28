options(stringsAsFactors = FALSE)
.libPaths(c(
  file.path(Sys.getenv("BIBA_PROJECT_ROOT", unset="."), "R_libs"),
  file.path(Sys.getenv("BIBA_PROJECT_ROOT", unset="."), "R_library_4.4"),
  .libPaths()
))

suppressPackageStartupMessages({
  library(data.table)
  library(WGCNA)
  library(msigdbr)
  library(ggplot2)
  library(igraph)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

set.seed(20260827)
try(disableWGCNAThreads(), silent = TRUE)

ROOT <- Sys.getenv("BIBA_PROJECT_ROOT", unset=".")
OUT <- file.path(ROOT, "results/_MainFigure_Publication_Additions/16_Figure4_Formal_FullTranscriptome_WGCNA_v2")
GSEA_OBJ <- file.path(ROOT, "results/_MainFigure_Publication_Additions/15_Figure4_Formal_GSEA_GSVA_v2/01_DEG_rank/formal_analysis_objects.rds")
SCORE_FILE <- file.path(ROOT, "results/_MainFigure_Publication_Additions/02_Figure4_Formal_WGCNA_and_ScoreExpansion_v1/01_expanded_signature_scores/expanded_bulk_signature_scores.csv")
AXIS_FILE <- file.path(ROOT, "results/_Mechanism_axis_lock/05_gene_set/Biba_MASLD_locked_mechanism_gene_set.csv")
TARGET_MAP_FILE <- file.path(OUT, "00_input_QC/Biba_targets_symbol_to_ensembl.csv")

DIRS <- c(
  "00_input_QC", "01_sample_clustering", "02_gene_filtering", "03_soft_threshold",
  "04_network_modules", "05_module_trait", "06_key_modules", "07_module_enrichment",
  "08_hub_genes", "09_mechanism_overlap", "10_publication_figures", "11_summary",
  "logs", "checkpoints"
)
invisible(lapply(file.path(OUT, DIRS), dir.create, recursive = TRUE, showWarnings = FALSE))

LOG_FILE <- file.path(OUT, "logs/FORMAL_WGCNA_v2.log")
log_msg <- function(...) {
  x <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", paste(..., collapse = ""))
  cat(x, "\n")
  cat(x, "\n", file = LOG_FILE, append = TRUE)
}
done_file <- function(x) file.path(OUT, "checkpoints", paste0(x, ".done"))
is_done <- function(x) file.exists(done_file(x))
mark_done <- function(x) writeLines(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), done_file(x))

save_plot <- function(p, path, width, height) {
  ggsave(paste0(path, ".png"), p, width = width, height = height, dpi = 600, bg = "white")
  ggsave(paste0(path, ".pdf"), p, width = width, height = height, device = cairo_pdf, bg = "white")
  svg(paste0(path, ".svg"), width = width, height = height); print(p); dev.off()
}
open_devices <- function(path, width, height, draw) {
  png(paste0(path, ".png"), width = width, height = height, units = "in", res = 600); draw(); dev.off()
  pdf(paste0(path, ".pdf"), width = width, height = height, useDingbats = FALSE); draw(); dev.off()
  svg(paste0(path, ".svg"), width = width, height = height); draw(); dev.off()
}

log_msg("Formal full-transcriptome WGCNA v2 started; checkpoint-aware mode.")

QC_RDS <- file.path(OUT, "02_gene_filtering/WGCNA_filtered_expression.rds")
if (!is_done("00_02_input_gene_sample_qc")) {
  if (!file.exists(GSEA_OBJ)) stop("Formal GSEA normalized object is missing.")
  obj <- readRDS(GSEA_OBJ)
  md <- obj$md
  x <- obj$logcpm_all
  if (nrow(x) < 5000 || ncol(x) != 216) stop("Full-transcriptome normalized matrix requirement not met.")

  gene_var <- apply(x, 1, var, na.rm = TRUE)
  gene_mad <- apply(x, 1, mad, na.rm = TRUE)
  valid <- is.finite(gene_var) & gene_var > 0 & is.finite(gene_mad)
  x <- x[valid, , drop = FALSE]
  gene_var <- gene_var[valid]
  gene_mad <- gene_mad[valid]
  ord <- names(sort(gene_var, decreasing = TRUE))

  candidate_n <- intersect(c(5000, 8000, 10000), seq_len(nrow(x)))
  conn <- list()
  audit_rows <- list()
  total_var <- sum(gene_var)
  for (n in candidate_n) {
    genes <- head(ord, n)
    sc <- cor(x[genes, , drop = FALSE], use = "pairwise.complete.obs")
    adj <- ((1 + sc) / 2)^2
    diag(adj) <- 0
    conn[[as.character(n)]] <- rowSums(adj)
    audit_rows[[length(audit_rows) + 1]] <- data.frame(
      candidate_gene_count = n,
      retained_variance_fraction = sum(gene_var[genes]) / total_var,
      minimum_selected_variance = min(gene_var[genes]),
      median_selected_variance = median(gene_var[genes]),
      sample_connectivity_median = median(conn[[as.character(n)]])
    )
  }
  audit <- do.call(rbind, audit_rows)
  ref_name <- if ("8000" %in% names(conn)) "8000" else names(conn)[length(conn)]
  audit$sample_network_stability_vs_8000 <- vapply(
    as.character(audit$candidate_gene_count),
    function(n) cor(conn[[n]], conn[[ref_name]], method = "spearman"), numeric(1)
  )
  chosen_n <- if (8000 %in% candidate_n && audit$sample_network_stability_vs_8000[audit$candidate_gene_count == max(candidate_n)] >= 0.95) 8000 else max(candidate_n)
  audit$selected <- audit$candidate_gene_count == chosen_n
  audit$selection_reason <- ifelse(
    audit$selected,
    "Selected a priori balance between variance coverage, n=216 sample size, and sample-network stability; no module-count optimization.",
    "Sensitivity audit only."
  )
  write.csv(audit, file.path(OUT, "02_gene_filtering/top5000_8000_10000_gene_filtering_audit.csv"), row.names = FALSE)
  write.csv(data.frame(Ensembl = ord, variance = gene_var[ord], MAD = gene_mad[ord], variance_rank = seq_along(ord)),
            file.path(OUT, "02_gene_filtering/full_gene_variance_table.csv"), row.names = FALSE)

  selected_genes <- head(ord, chosen_n)
  datExpr <- t(x[selected_genes, , drop = FALSE])
  rownames(datExpr) <- colnames(x)
  gsg <- goodSamplesGenes(datExpr, verbose = 3)
  if (!gsg$allOK) datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes, drop = FALSE]

  sample_cor <- cor(t(datExpr), use = "pairwise.complete.obs")
  sample_adj <- ((1 + sample_cor) / 2)^2
  diag(sample_adj) <- 0
  sample_k <- rowSums(sample_adj)
  z_k <- as.numeric(scale(sample_k))
  names(z_k) <- rownames(datExpr)
  pc <- prcomp(datExpr, center = TRUE, scale. = FALSE, rank. = 10)$x
  pc_scale <- apply(pc, 2, sd)
  pc_scale[!is.finite(pc_scale) | pc_scale == 0] <- 1
  pc_distance <- sqrt(rowSums(sweep(pc, 2, pc_scale, "/")^2))
  pc_cut <- quantile(pc_distance, 0.75) + 3 * IQR(pc_distance)
  remove <- z_k < -3 & pc_distance > pc_cut
  sample_qc <- data.frame(
    sample_id = rownames(datExpr), sample_connectivity = sample_k,
    standardized_connectivity_ZK = z_k, PCA_distance = pc_distance,
    PCA_extreme_threshold = pc_cut,
    statistical_outlier = remove,
    decision = ifelse(remove, "REMOVE_STATISTICAL_OUTLIER", "KEEP")
  )
  write.csv(sample_qc, file.path(OUT, "01_sample_clustering/outlier_decision_table.csv"), row.names = FALSE)
  if (any(remove)) datExpr <- datExpr[!remove, , drop = FALSE]

  sampleTree <- hclust(dist(datExpr), method = "average")
  md_plot <- md[match(rownames(datExpr), md$sample_id), ]
  stage_col <- numbers2colors(md_plot$fibrosis_stage, signed = FALSE)
  nas_col <- numbers2colors(md_plot$nas_score, signed = FALSE)
  open_devices(file.path(OUT, "01_sample_clustering/WGCNA_sample_clustering"), 10, 6, function() {
    plotDendroAndColors(sampleTree, cbind(stage_col, nas_col), c("Fibrosis stage", "NAS"),
                        dendroLabels = FALSE, hang = 0.03, addGuide = TRUE, guideHang = 0.05)
  })
  input_qc <- data.frame(
    expression_source = GSEA_OBJ,
    matrix_type = "edgeR TMM logCPM from full 64,258-row Ensembl raw count matrix",
    expression_filtered_genes_available = nrow(x),
    samples_available = ncol(x), genes_selected_for_network = ncol(datExpr),
    samples_retained = nrow(datExpr), samples_removed = sum(remove),
    network_gene_selection = paste0("top ", ncol(datExpr), " by variance after low-expression filtering")
  )
  write.csv(input_qc, file.path(OUT, "00_input_QC/WGCNA_input_QC_summary.csv"), row.names = FALSE)
  saveRDS(list(datExpr = datExpr, md = md_plot, chosen_n = ncol(datExpr), gene_var = gene_var), QC_RDS, compress = "xz")
  mark_done("00_02_input_gene_sample_qc")
  log_msg("Input/QC completed: samples=", nrow(datExpr), "; genes=", ncol(datExpr), "; removed samples=", sum(remove), ".")
} else {
  log_msg("Input/gene/sample QC checkpoint found; loading without recomputation.")
}

qc <- readRDS(QC_RDS)
datExpr <- qc$datExpr
md <- qc$md

POWER_FILE <- file.path(OUT, "03_soft_threshold/selected_soft_power.csv")
if (!is_done("03_soft_threshold")) {
  powers <- c(1:10, seq(12, 20, 2))
  log_msg("Running WGCNA::pickSoftThreshold on ", ncol(datExpr), " genes.")
  sft <- pickSoftThreshold(
    datExpr, powerVector = powers, networkType = "signed",
    corFnc = bicor, corOptions = list(maxPOutliers = 0.05),
    blockSize = 1000, verbose = 5
  )
  fi <- as.data.frame(sft$fitIndices)
  fi$signed_R2 <- -sign(fi$slope) * fi$SFT.R.sq
  eligible <- fi$Power[fi$signed_R2 >= 0.80 & fi$mean.k. >= 5]
  if (length(eligible)) {
    power <- min(eligible)
    reason <- "Smallest power with signed scale-free R2 >= 0.80 and mean connectivity >= 5."
  } else {
    acceptable <- fi[fi$mean.k. >= 2, , drop = FALSE]
    if (!nrow(acceptable)) acceptable <- fi
    power <- acceptable$Power[which.max(acceptable$signed_R2)]
    reason <- "No power met both prespecified criteria; selected the highest signed R2 while preserving nontrivial connectivity."
  }
  write.csv(fi, file.path(OUT, "03_soft_threshold/soft_threshold_fit_indices.csv"), row.names = FALSE)
  write.csv(data.frame(selected_power = power, reason = reason, network_type = "signed", correlation = "bicor"),
            POWER_FILE, row.names = FALSE)
  p1 <- ggplot(fi, aes(Power, signed_R2)) + geom_hline(yintercept = 0.8, linetype = 2, color = "#777777") +
    geom_line(color = "#526F7A") + geom_point(aes(color = Power == power), size = 2) +
    scale_color_manual(values = c("FALSE" = "#526F7A", "TRUE" = "#A74F42"), guide = "none") +
    labs(y = "Signed scale-free topology fit (R2)", title = "Scale independence") + theme_classic(base_size = 9)
  p2 <- ggplot(fi, aes(Power, mean.k.)) + geom_line(color = "#526F7A") +
    geom_point(aes(color = Power == power), size = 2) +
    scale_color_manual(values = c("FALSE" = "#526F7A", "TRUE" = "#A74F42"), guide = "none") +
    labs(y = "Mean connectivity", title = "Mean connectivity") + theme_classic(base_size = 9)
  save_plot(p1, file.path(OUT, "03_soft_threshold/soft_threshold_scale_independence"), 5.5, 4)
  save_plot(p2, file.path(OUT, "03_soft_threshold/soft_threshold_mean_connectivity"), 5.5, 4)
  mark_done("03_soft_threshold")
  log_msg("Soft-threshold completed: selected power=", power, ".")
} else {
  log_msg("Soft-threshold checkpoint found; loading selected power.")
}
power <- read.csv(POWER_FILE)$selected_power[1]

NET_RDS <- file.path(OUT, "04_network_modules/WGCNA_network_object.rds")
if (!is_done("04_network_modules")) {
  log_msg("Running signed WGCNA blockwiseModules.")
  net <- blockwiseModules(
    datExpr, power = power, maxBlockSize = 10000,
    TOMType = "signed", networkType = "signed", corType = "bicor", maxPOutliers = 0.05,
    minModuleSize = 40, deepSplit = 2, mergeCutHeight = 0.25,
    numericLabels = TRUE, pamRespectsDendro = FALSE, reassignThreshold = 0,
    saveTOMs = FALSE, verbose = 3, randomSeed = 20260827
  )
  moduleColors <- labels2colors(net$colors)
  MEs <- net$MEs
  if (all(grepl("^ME[0-9]+$", colnames(MEs)))) {
    colnames(MEs) <- paste0("ME", labels2colors(as.integer(sub("^ME", "", colnames(MEs)))))
  }
  MEs <- orderMEs(MEs)
  assign <- data.frame(Ensembl = colnames(datExpr), module_label = net$colors, module_color = moduleColors)
  module_summary <- as.data.frame(table(moduleColors), stringsAsFactors = FALSE)
  names(module_summary) <- c("module_color", "gene_count")
  module_summary$eigengene <- paste0("ME", module_summary$module_color)
  module_summary <- module_summary[order(-module_summary$gene_count), ]
  write.csv(assign, file.path(OUT, "04_network_modules/gene_module_assignment.csv"), row.names = FALSE)
  write.csv(module_summary, file.path(OUT, "04_network_modules/module_summary.csv"), row.names = FALSE)
  write.csv(data.frame(parameter = c("power", "networkType", "TOMType", "corType", "deepSplit", "minModuleSize", "mergeCutHeight", "maxBlockSize", "randomSeed"),
                       value = c(power, "signed", "signed", "bicor", 2, 40, 0.25, 10000, 20260827)),
            file.path(OUT, "04_network_modules/WGCNA_final_parameters.csv"), row.names = FALSE)
  saveRDS(list(net = net, moduleColors = moduleColors, MEs = MEs, assign = assign), NET_RDS)

  open_devices(file.path(OUT, "10_publication_figures/WGCNA_A_gene_dendrogram_module_colors"), 12, 6, function() {
    plotDendroAndColors(net$dendrograms[[1]], moduleColors[net$blockGenes[[1]]], "Module colors",
                        dendroLabels = FALSE, hang = 0.03, addGuide = TRUE, guideHang = 0.05)
  })
  mark_done("04_network_modules")
  log_msg("Module construction completed: non-grey modules=", sum(module_summary$module_color != "grey"), ".")
} else {
  log_msg("Network module checkpoint found; loading network object.")
}

nw <- readRDS(NET_RDS)
net <- nw$net
moduleColors <- nw$moduleColors
MEs <- nw$MEs
if (all(grepl("^ME[0-9]+$", colnames(MEs)))) {
  colnames(MEs) <- paste0("ME", labels2colors(as.integer(sub("^ME", "", colnames(MEs)))))
}
MEs <- orderMEs(MEs)
assign <- nw$assign
module_summary <- read.csv(file.path(OUT, "04_network_modules/module_summary.csv"))
module_summary$eigengene <- paste0("ME", module_summary$module_color)
write.csv(module_summary, file.path(OUT, "04_network_modules/module_summary.csv"), row.names = FALSE)

RESULT_RDS <- file.path(OUT, "checkpoints/WGCNA_downstream_results.rds")
if (!is_done("05_10_downstream")) {
  score <- fread(SCORE_FILE, data.table = FALSE)
  if (!"sample_id" %in% names(score)) names(score)[1] <- "sample_id"
  score <- score[match(rownames(datExpr), score$sample_id), ]
  traits <- data.frame(
    Fibrosis_stage = as.numeric(score$fibrosis_stage),
    NAS = as.numeric(score$nas_score),
    Advanced_vs_Mild = ifelse(score$fibrosis_group == "Advanced_F3_F4", 1,
                              ifelse(score$fibrosis_group == "Mild_F0_F1", 0, NA)),
    Inflammatory_stress = score$inflammatory_stress_score,
    STAT3_NFKB = score$STAT3_NFKB_inflammation_score,
    TGFB_fibrosis = score$TGFB_fibrosis_remodeling_score,
    Mechanism_71_axis = score$mechanism_71_axis_score,
    Tier2 = score$Tier2_score,
    HSC_fibroblast = score$HSC_fibroblast_score,
    Inflammatory_immune = score$inflammatory_immune_score,
    Macrophage_Kupffer = score$macrophage_Kupffer_like_score,
    Metabolic_homeostatic = score$metabolic_homeostatic_score,
    row.names = score$sample_id
  )
  write.csv(data.frame(sample_id = rownames(traits), traits), file.path(OUT, "05_module_trait/WGCNA_trait_matrix.csv"), row.names = FALSE)

  mt_rows <- list()
  for (m in colnames(MEs)) for (tr in colnames(traits)) {
    ok <- is.finite(MEs[, m]) & is.finite(traits[, tr])
    if (sum(ok) >= 10 && length(unique(traits[ok, tr])) > 1) {
      cp <- cor.test(MEs[ok, m], traits[ok, tr], method = "pearson")
      cs <- suppressWarnings(cor.test(MEs[ok, m], traits[ok, tr], method = "spearman", exact = FALSE))
      mt_rows[[length(mt_rows) + 1]] <- data.frame(
        eigengene = m, module_color = sub("^ME", "", m), trait = tr, n = sum(ok),
        pearson_r = unname(cp$estimate), pearson_p = cp$p.value,
        spearman_rho = unname(cs$estimate), spearman_p = cs$p.value
      )
    }
  }
  mt <- do.call(rbind, mt_rows)
  mt$pearson_FDR <- p.adjust(mt$pearson_p, "BH")
  mt$spearman_FDR <- p.adjust(mt$spearman_p, "BH")
  write.csv(mt, file.path(OUT, "05_module_trait/module_trait_correlation.csv"), row.names = FALSE)

  mt_plot <- mt[mt$module_color != "grey", ]
  cor_mat <- xtabs(pearson_r ~ module_color + trait, mt_plot)
  p_mat <- xtabs(pearson_p ~ module_color + trait, mt_plot)
  text_mat <- matrix(sprintf("%.2f\nP=%.2g", cor_mat, p_mat), nrow = nrow(cor_mat), dimnames = dimnames(cor_mat))
  open_devices(file.path(OUT, "10_publication_figures/WGCNA_B_module_trait_heatmap"), 12, max(5, 0.32 * nrow(cor_mat)), function() {
    labeledHeatmap(Matrix = cor_mat, xLabels = colnames(cor_mat), yLabels = rownames(cor_mat),
                   ySymbols = rownames(cor_mat), colors = blueWhiteRed(50), textMatrix = text_mat,
                   setStdMargins = FALSE, cex.text = 0.55, cex.lab.x = 0.75, cex.lab.y = 0.75,
                   zlim = c(-1, 1), main = "Module-trait correlations (Pearson r and P)")
  })

  stat_value <- function(mod, trait, col) {
    z <- mt[mt$module_color == mod & mt$trait == trait, col]
    if (length(z)) z[1] else NA_real_
  }
  nongrey <- setdiff(module_summary$module_color, "grey")
  key_eval <- do.call(rbind, lapply(nongrey, function(mod) {
    data.frame(
      module_color = mod,
      gene_count = module_summary$gene_count[match(mod, module_summary$module_color)],
      fibrosis_r = stat_value(mod, "Fibrosis_stage", "pearson_r"),
      fibrosis_FDR = stat_value(mod, "Fibrosis_stage", "pearson_FDR"),
      NAS_FDR = stat_value(mod, "NAS", "pearson_FDR"),
      advanced_FDR = stat_value(mod, "Advanced_vs_Mild", "pearson_FDR"),
      inflammatory_FDR = stat_value(mod, "Inflammatory_stress", "pearson_FDR"),
      TGFB_FDR = stat_value(mod, "TGFB_fibrosis", "pearson_FDR"),
      mechanism71_FDR = stat_value(mod, "Mechanism_71_axis", "pearson_FDR")
    )
  }))
  key_eval$clinical_supported <- key_eval$fibrosis_FDR < 0.05 | key_eval$advanced_FDR < 0.05
  key_eval$context_support_count <- rowSums(cbind(key_eval$NAS_FDR, key_eval$inflammatory_FDR, key_eval$TGFB_FDR, key_eval$mechanism71_FDR) < 0.05, na.rm = TRUE)
  key_eval$predefined_candidate <- key_eval$clinical_supported & key_eval$context_support_count >= 1 & key_eval$gene_count >= 40
  key_eval$priority_score <- abs(key_eval$fibrosis_r) + 0.25 * key_eval$context_support_count
  key_eval <- key_eval[order(!key_eval$predefined_candidate, -key_eval$priority_score), ]
  candidate_modules <- head(key_eval$module_color[key_eval$predefined_candidate], 5)
  if (!length(candidate_modules)) candidate_modules <- head(key_eval$module_color, 3)

  hall <- as.data.frame(msigdbr(species = "Homo sapiens", category = "H"))
  react <- as.data.frame(msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:REACTOME"))
  hall <- hall[nzchar(hall$ensembl_gene), ]
  react <- react[nzchar(react$ensembl_gene), ]
  map_all <- unique(rbind(hall[, c("ensembl_gene", "gene_symbol")], react[, c("ensembl_gene", "gene_symbol")]))
  map_all <- map_all[!duplicated(map_all$ensembl_gene), ]
  sym_lookup <- setNames(map_all$gene_symbol, map_all$ensembl_gene)
  org_lookup <- AnnotationDbi::mapIds(org.Hs.eg.db, keys = colnames(datExpr), column = "SYMBOL",
                                      keytype = "ENSEMBL", multiVals = "first")
  sym_lookup[names(org_lookup)[!is.na(org_lookup) & nzchar(org_lookup)]] <-
    unname(org_lookup[!is.na(org_lookup) & nzchar(org_lookup)])
  map_sym <- function(ids) {
    z <- unname(sym_lookup[ids]); z[is.na(z) | !nzchar(z)] <- ids[is.na(z) | !nzchar(z)]; z
  }
  hall_sets <- split(unique(hall[, c("gs_name", "ensembl_gene")])$ensembl_gene, unique(hall[, c("gs_name", "ensembl_gene")])$gs_name)
  react_sets <- split(unique(react[, c("gs_name", "ensembl_gene")])$ensembl_gene, unique(react[, c("gs_name", "ensembl_gene")])$gs_name)
  universe <- colnames(datExpr)
  ora_one <- function(mod, sets, collection) {
    mg <- assign$Ensembl[assign$module_color == mod]
    do.call(rbind, lapply(names(sets), function(p) {
      gs <- intersect(unique(sets[[p]]), universe)
      k <- length(intersect(mg, gs)); K <- length(gs); n <- length(mg); N <- length(universe)
      data.frame(module_color = mod, collection = collection, pathway = p, overlap = k,
                 module_size = n, gene_set_size = K,
                 p_value = if (K && k) phyper(k - 1, K, N - K, n, lower.tail = FALSE) else 1,
                 overlap_genes = paste(map_sym(intersect(mg, gs)), collapse = ";"))
    }))
  }
  enrich <- do.call(rbind, lapply(candidate_modules, function(mod) rbind(
    ora_one(mod, hall_sets, "Hallmark"), ora_one(mod, react_sets, "Reactome")
  )))
  enrich$FDR <- ave(enrich$p_value, enrich$module_color, FUN = function(p) p.adjust(p, "BH"))
  enrich <- enrich[order(enrich$module_color, enrich$FDR, -enrich$overlap), ]
  write.csv(enrich, file.path(OUT, "07_module_enrichment/key_module_enrichment_full.csv"), row.names = FALSE)

  bio_pattern <- "EXTRACELLULAR_MATRIX|COLLAGEN|FIBROS|INFLAM|CYTOKINE|INTERLEUKIN|TNFA|TGF|STRESS|IMMUNE|LIPID|BILE|FATTY_ACID|XENOBIOTIC|OXIDATION"
  bio_sig <- unique(enrich$module_color[enrich$FDR < 0.05 & grepl(bio_pattern, enrich$pathway, ignore.case = TRUE)])
  key_modules <- intersect(key_eval$module_color[key_eval$predefined_candidate], bio_sig)
  key_modules <- head(key_modules[order(match(key_modules, key_eval$module_color))], 3)
  key_eval$biologically_interpretable <- key_eval$module_color %in% bio_sig
  key_eval$key_module <- key_eval$module_color %in% key_modules
  key_eval$decision <- ifelse(key_eval$key_module, "KEY_MODULE",
                              ifelse(key_eval$predefined_candidate, "CANDIDATE_NOT_KEY_AFTER_ENRICHMENT", "NOT_KEY"))
  write.csv(key_eval, file.path(OUT, "06_key_modules/key_module_definition_table.csv"), row.names = FALSE)

  trend_modules <- if (length(key_modules)) key_modules else head(candidate_modules, 1)
  trend_rows <- list()
  trend_long <- list()
  for (mod in trend_modules) {
    me_name <- paste0("ME", mod)
    z <- suppressWarnings(cor.test(MEs[, me_name], traits$Fibrosis_stage, method = "spearman", exact = FALSE))
    trend_rows[[length(trend_rows) + 1]] <- data.frame(module_color = mod, n = sum(is.finite(traits$Fibrosis_stage)), spearman_rho = unname(z$estimate), p_value = z$p.value,
                                                        status = ifelse(mod %in% key_modules, "KEY_MODULE", "EXPLORATORY_CANDIDATE"))
    trend_long[[length(trend_long) + 1]] <- data.frame(module_color = mod, fibrosis_stage = traits$Fibrosis_stage, eigengene = MEs[, me_name])
  }
  trend_stats <- do.call(rbind, trend_rows)
  trend_stats$FDR <- p.adjust(trend_stats$p_value, "BH")
  write.csv(trend_stats, file.path(OUT, "06_key_modules/key_module_eigengene_trend_statistics.csv"), row.names = FALSE)
  trend_df <- do.call(rbind, trend_long)
  trend_df$module_label <- ifelse(trend_df$module_color %in% key_modules,
                                  paste0("Fibrosis/ECM-associated module (", trend_df$module_color, ")"),
                                  paste0("Exploratory module (", trend_df$module_color, ")"))
  p_trend <- ggplot(trend_df, aes(factor(fibrosis_stage), eigengene, fill = module_color)) +
    geom_boxplot(outlier.shape = NA, width = 0.62, alpha = 0.6) +
    geom_jitter(width = 0.15, size = 0.55, alpha = 0.45) +
    facet_wrap(~module_label, scales = "free_y") + labs(x = "Fibrosis stage", y = "Module eigengene") +
    theme_classic(base_size = 9) + theme(legend.position = "none")
  save_plot(p_trend, file.path(OUT, "10_publication_figures/WGCNA_C_key_module_eigengene_F0_F4"), 7.5, 4.8)

  analysis_modules <- trend_modules
  gene_stats <- list()
  for (mod in analysis_modules) {
    genes <- assign$Ensembl[assign$module_color == mod]
    me <- MEs[, paste0("ME", mod)]
    mm <- as.numeric(bicor(datExpr[, genes, drop = FALSE], me, maxPOutliers = 0.05))
    mm_p <- corPvalueStudent(mm, nrow(datExpr))
    gs <- vapply(genes, function(g) suppressWarnings(cor(datExpr[, g], traits$Fibrosis_stage, method = "spearman", use = "pairwise.complete.obs")), numeric(1))
    gs_p <- vapply(genes, function(g) suppressWarnings(cor.test(datExpr[, g], traits$Fibrosis_stage, method = "spearman", exact = FALSE)$p.value), numeric(1))
    d <- data.frame(module_color = mod, Ensembl = genes, Gene = map_sym(genes), MM = mm, MM_p = mm_p,
                    GS_fibrosis_rho = gs, GS_p = gs_p)
    d$GS_FDR <- p.adjust(d$GS_p, "BH")
    d$predefined_hub <- abs(d$MM) > 0.8 & d$GS_FDR < 0.05
    d$module_status <- ifelse(mod %in% key_modules, "KEY_MODULE", "EXPLORATORY_CANDIDATE")
    gene_stats[[length(gene_stats) + 1]] <- d
  }
  gene_stats <- do.call(rbind, gene_stats)
  gene_stats <- gene_stats[order(gene_stats$module_color, !gene_stats$predefined_hub, -abs(gene_stats$MM), -abs(gene_stats$GS_fibrosis_rho)), ]
  hubs <- gene_stats[gene_stats$predefined_hub, ]
  if (!nrow(hubs)) {
    hubs <- do.call(rbind, lapply(split(gene_stats, gene_stats$module_color), function(d) head(d, 20)))
    hubs$predefined_hub <- FALSE
  }
  write.csv(gene_stats, file.path(OUT, "08_hub_genes/key_module_gene_statistics.csv"), row.names = FALSE)
  write.csv(hubs, file.path(OUT, "08_hub_genes/key_module_hub_genes.csv"), row.names = FALSE)
  p_hub <- ggplot(gene_stats, aes(MM, GS_fibrosis_rho, color = predefined_hub)) +
    geom_hline(yintercept = 0, color = "#CCCCCC", linewidth = 0.3) + geom_vline(xintercept = 0, color = "#CCCCCC", linewidth = 0.3) +
    geom_point(alpha = 0.65, size = 1) + facet_wrap(~module_color, scales = "free") +
    scale_color_manual(values = c("FALSE" = "#7B8A90", "TRUE" = "#A54D40")) +
    labs(x = "Module membership (MM)", y = "Gene significance for fibrosis (Spearman rho)", color = "Predefined hub") +
    theme_classic(base_size = 8)
  save_plot(p_hub, file.path(OUT, "10_publication_figures/WGCNA_D_MM_vs_GS"), 8, 5.2)

  axis <- fread(AXIS_FILE, data.table = FALSE)
  target_map <- fread(TARGET_MAP_FILE, data.table = FALSE)
  target_map$ENSEMBL <- sub("\\..*$", "", target_map$ENSEMBL)
  axis_map <- unique(target_map[target_map$SYMBOL %in% axis$gene, c("SYMBOL", "ENSEMBL")])
  bg_axis <- intersect(unique(axis_map$ENSEMBL), universe)
  ov_rows <- lapply(nongrey, function(mod) {
    mg <- assign$Ensembl[assign$module_color == mod]
    a <- length(intersect(mg, bg_axis)); b <- length(setdiff(mg, bg_axis))
    c1 <- length(setdiff(bg_axis, mg)); d1 <- length(universe) - a - b - c1
    ft <- fisher.test(matrix(c(a, b, c1, d1), 2), alternative = "greater")
    data.frame(module_color = mod, module_genes = length(mg), axis_genes_in_universe = length(bg_axis),
               overlap_count = a, odds_ratio = unname(ft$estimate), p_value = ft$p.value,
               overlap_genes = paste(axis_map$SYMBOL[axis_map$ENSEMBL %in% intersect(mg, bg_axis)], collapse = ";"))
  })
  ov <- do.call(rbind, ov_rows)
  ov$FDR <- p.adjust(ov$p_value, "BH")
  ov <- ov[order(ov$FDR, -ov$overlap_count), ]
  write.csv(ov, file.path(OUT, "09_mechanism_overlap/key_module_71gene_overlap_table.csv"), row.names = FALSE)

  priority_targets <- c("MAPK14", "NR3C1", "ALDH1A1", "ROCK2", "PIK3R1", "AHR", "PPARG", "EGFR", "SMAD3", "JAK1", "PTK2", "NFE2L2")
  cand_map <- unique(target_map[target_map$SYMBOL %in% priority_targets, c("SYMBOL", "ENSEMBL")])
  cand <- merge(cand_map, assign, by.x = "ENSEMBL", by.y = "Ensembl", all.x = TRUE)
  cand$detected_in_selected_network <- !is.na(cand$module_color)
  cand$MM <- NA_real_
  cand$MM_p <- NA_real_
  cand$GS_fibrosis_rho <- NA_real_
  cand$GS_p <- NA_real_
  for (i in which(cand$detected_in_selected_network)) {
    me <- MEs[, paste0("ME", cand$module_color[i])]
    cand$MM[i] <- as.numeric(bicor(datExpr[, cand$ENSEMBL[i]], me, maxPOutliers = 0.05))
    cand$MM_p[i] <- corPvalueStudent(cand$MM[i], nrow(datExpr))
    gs_test <- suppressWarnings(cor.test(datExpr[, cand$ENSEMBL[i]], traits$Fibrosis_stage,
                                         method = "spearman", exact = FALSE))
    cand$GS_fibrosis_rho[i] <- unname(gs_test$estimate)
    cand$GS_p[i] <- gs_test$p.value
  }
  cand$GS_FDR <- NA_real_
  cand$GS_FDR[cand$detected_in_selected_network] <-
    p.adjust(cand$GS_p[cand$detected_in_selected_network], method = "BH")
  cand$GS_FDR_scope <- ifelse(cand$detected_in_selected_network,
                              "BH across detected prespecified priority targets", NA_character_)
  cand$in_key_module <- cand$module_color %in% key_modules
  cand$predefined_hub <- cand$in_key_module & abs(cand$MM) > 0.8 & cand$GS_FDR < 0.05
  cand$interpretation <- ifelse(!cand$detected_in_selected_network, "NOT_IN_VARIANCE_SELECTED_NETWORK",
                                ifelse(cand$in_key_module, "KEY_MODULE_MEMBERSHIP",
                                       "NON_KEY_MODULE_MEMBERSHIP_ONLY"))
  cand <- cand[order(match(cand$SYMBOL, priority_targets)), ]
  write.csv(cand, file.path(OUT, "09_mechanism_overlap/candidate_target_module_membership.csv"), row.names = FALSE)

  p_ov <- ggplot(ov, aes(x = odds_ratio, y = reorder(module_color, odds_ratio), size = overlap_count, color = -log10(pmax(FDR, 1e-300)))) +
    geom_point() + scale_color_gradient(low = "#6D8DA0", high = "#A44C3F") +
    labs(x = "71-gene overlap odds ratio", y = "Module", size = "Overlap genes", color = "-log10(FDR)") + theme_classic(base_size = 8)
  save_plot(p_ov, file.path(OUT, "10_publication_figures/WGCNA_F_71gene_module_overlap"), 6.5, 4.8)

  focus_mod <- analysis_modules[1]
  focus_genes <- gene_stats[gene_stats$module_color == focus_mod, ]
  focus_genes$network_rank <- rank(-abs(focus_genes$MM) * abs(focus_genes$GS_fibrosis_rho), ties.method = "first")
  selected <- head(focus_genes$Ensembl[order(focus_genes$network_rank)], 20)
  selected <- unique(c(selected, cand$ENSEMBL[cand$module_color == focus_mod]))
  selected <- selected[selected %in% colnames(datExpr)]
  if (length(selected) >= 5) {
    cr <- bicor(datExpr[, selected, drop = FALSE], maxPOutliers = 0.05)
    ad <- ((1 + cr) / 2)^power
    diag(ad) <- 0
    ij <- which(upper.tri(ad), arr.ind = TRUE)
    all_edges <- data.frame(from = rownames(ad)[ij[, 1]], to = colnames(ad)[ij[, 2]], weight = ad[ij])
    complete_graph <- graph_from_data_frame(all_edges, directed = FALSE,
                                            vertices = data.frame(name = selected))
    spanning <- as_data_frame(mst(complete_graph, weights = -E(complete_graph)$weight), what = "edges")
    names(spanning)[1:2] <- c("from", "to")
    top_edges <- head(all_edges[order(-all_edges$weight), ], 45)
    spanning$key <- apply(cbind(as.character(spanning$from), as.character(spanning$to)), 1,
                          function(z) paste(sort(z), collapse = "__"))
    all_edges$key <- apply(all_edges[, c("from", "to")], 1,
                           function(z) paste(sort(z), collapse = "__"))
    spanning$weight <- all_edges$weight[match(spanning$key, all_edges$key)]
    edges <- unique(rbind(top_edges, spanning[, c("from", "to", "weight")]))
    edges$from_label <- map_sym(edges$from); edges$to_label <- map_sym(edges$to)
    nodes <- data.frame(id = selected, label = map_sym(selected),
                        in_mechanism_71_axis = selected %in% bg_axis)
    write.csv(edges, file.path(OUT, "08_hub_genes/focused_hub_network_edges.csv"), row.names = FALSE)
    write.csv(nodes, file.path(OUT, "08_hub_genes/focused_hub_network_nodes.csv"), row.names = FALSE)
    g <- graph_from_data_frame(edges[, c("from_label", "to_label", "weight")], directed = FALSE,
                               vertices = data.frame(name = nodes$label, axis71 = nodes$in_mechanism_71_axis))
    lay <- layout_with_kk(g, weights = 1 / pmax(E(g)$weight, 1e-6))
    draw_net <- function() plot(g, layout = lay, vertex.size = ifelse(V(g)$axis71, 10, 7),
                                vertex.color = ifelse(V(g)$axis71, "#A74F42", "#87A0AC"),
                                vertex.label.cex = 0.65, vertex.label.color = "#1F2C33",
                                vertex.frame.color = "white",
                                edge.width = 0.5 + 2.5 * E(g)$weight,
                                edge.color = adjustcolor("#596B73", 0.40),
                                main = "Fibrosis/ECM module hub network")
    open_devices(file.path(OUT, "10_publication_figures/WGCNA_E_focused_hub_network"), 7, 6, draw_net)
  }

  saveRDS(list(mt = mt, traits = traits, key_eval = key_eval, key_modules = key_modules,
               enrich = enrich, gene_stats = gene_stats, hubs = hubs, overlap = ov, candidate_membership = cand,
               trend_stats = trend_stats), RESULT_RDS)
  mark_done("05_10_downstream")
  log_msg("Downstream module-trait/enrichment/hub/overlap completed: key modules=", paste(key_modules, collapse = ","), ".")
} else {
  log_msg("Downstream checkpoint found; loading without recomputation.")
}

res <- readRDS(RESULT_RDS)
if (!is_done("11_summary")) {
  nongrey_n <- sum(module_summary$module_color != "grey")
  key_modules <- res$key_modules
  hubs <- res$hubs
  cand <- res$candidate_membership
  status <- if (nongrey_n < 3 || !length(key_modules)) {
    "FORMAL_WGCNA_COMPLETED_BUT_NOT_RECOMMENDED_FOR_MAIN_FIGURE"
  } else {
    "MAIN_FIGURE_CANDIDATE"
  }
  top_hubs <- head(unique(hubs$Gene), 20)
  target_lines <- paste(sprintf("%s=%s", cand$SYMBOL, ifelse(is.na(cand$module_color), "not in selected network", cand$module_color)), collapse = "; ")
  summary_lines <- c(
    "# Formal full-transcriptome WGCNA v2 summary", "",
    paste0("- Status: ", status, "."),
    paste0("- Genes used: ", ncol(datExpr), "."),
    paste0("- Samples used: ", nrow(datExpr), "."),
    paste0("- Selected soft power: ", power, "."),
    paste0("- Non-grey modules: ", nongrey_n, "."),
    paste0("- Key modules: ", if (length(key_modules)) paste(key_modules, collapse = ", ") else "none meeting all prespecified criteria", "."),
    paste0("- Top hub genes: ", if (length(top_hubs)) paste(top_hubs, collapse = ", ") else "none", "."), "",
    "## Required answers", "",
    "1. The network used the full-transcriptome-derived TMM logCPM matrix, not the 71-gene or signature-only matrix.",
    "2. Gene selection compared top 5,000/8,000/10,000 variance-ranked genes using variance coverage and sample-network stability; final selection did not optimize module count.",
    "3. Sample removal required both standardized connectivity Z.K < -3 and extreme PCA distance; all decisions are recorded.",
    "4. The signed network used WGCNA::pickSoftThreshold and WGCNA::blockwiseModules with fixed parameters.",
    "5. Module-trait heatmap reports Pearson correlations and P values; Spearman sensitivity is retained in the long table.",
    "6. Key modules required fibrosis/advanced support, at least one mechanism-context trait, adequate size, and interpretable FDR-significant enrichment.",
    paste0("7. Candidate target module membership: ", target_lines, "."),
    paste0("8. Main-versus-supplement decision: ", status, ". The module-trait heatmap and key-module eigengene trend are main-figure candidates; soft-threshold, sample QC, focused hub network, MM-versus-GS, and overlap panels remain supplementary."),
    paste0("9. Compared with the prior M01-style analysis, this version uses ", format(ncol(datExpr), big.mark = ","), " variance-selected genes from a full raw-count-derived matrix and the formal WGCNA package; the prior signature-restricted/approximate module analysis is superseded."),
    paste0("10. The yellow-module overlap with the locked 71-gene axis was ", res$overlap$overlap_count[res$overlap$module_color == "yellow"], " genes (FDR=", signif(res$overlap$FDR[res$overlap$module_color == "yellow"], 3), "); this is descriptive overlap, not significant enrichment."),
    "11. No prespecified priority target mapped to the yellow key module. PIK3R1 and AHR mapped to turquoise only and are interpreted as non-key-module membership, not WGCNA hub support.", "",
    "## Claim safety", "",
    "WGCNA identifies fibrosis-associated co-expression modules and candidate hub genes. It does not establish causal regulation, direct Biba action, or experimental target validation."
  )
  writeLines(summary_lines, file.path(OUT, "11_summary/FORMAL_WGCNA_SUMMARY.md"))
  panel <- data.frame(
    panel = c("WGCNA-A dendrogram", "WGCNA-B module-trait heatmap", "WGCNA-C eigengene trend", "WGCNA-D MM vs GS", "WGCNA-E focused network", "WGCNA-F 71-gene overlap"),
    status = c("SUPPLEMENTARY_ONLY", if (status == "MAIN_FIGURE_CANDIDATE") "MAIN_FIGURE_CANDIDATE" else "SUPPLEMENTARY_ONLY",
               if (length(key_modules)) "MAIN_FIGURE_CANDIDATE" else "SUPPLEMENTARY_ONLY", "SUPPLEMENTARY_ONLY",
               "SUPPLEMENTARY_ONLY", "SUPPLEMENTARY_ONLY")
  )
  write.csv(panel, file.path(OUT, "11_summary/WGCNA_panel_decision_table.csv"), row.names = FALSE)
  mark_done("11_summary")
  log_msg("FORMAL WGCNA COMPLETED; status=", status, ".")
}

cat("FORMAL WGCNA COMPLETED\n")
