.libPaths(c(Sys.getenv("BIBA_R_USER_LIBRARY", unset=.libPaths()[1]), Sys.getenv("BIBA_R_LIBRARY", unset=.Library)))
library(Matrix)
library(scTenifoldNet)
library(scTenifoldKnk)

target <- "ALDH1A1"
input_rds <- file.path(Sys.getenv("BIBA_PROJECT_ROOT", unset="."), "results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/02_Fixed_GRN_Input/FORMAL_FIXED_GRN_RAW_COUNTS_2500genes.rds")
output_rds <- file.path(Sys.getenv("BIBA_PROJECT_ROOT", unset="."), "results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/ALDH1A1/ALDH1A1_FORMAL_KNK_OUTPUT.rds")

cat("\n====================================\n")
cat("FORMAL scTenifoldKnk: ALDH1A1\n")
cat("====================================\n")

X <- readRDS(input_rds)
cat("Input:", nrow(X), "genes x", ncol(X), "cells\n")
stopifnot(target %in% rownames(X))
if (inherits(X, "dgCMatrix")) {
  stopifnot(!any(X@x < 0))
  stopifnot(all(abs(X@x-round(X@x)) < 1e-8))
}

cat("Target detection:",
    round(mean(X[target,] > 0)*100,2),
    "%\n")

# Formal scTenifold input
# 2500 x ~patient-balanced cells is safe to materialize
X <- as.matrix(X)

# SAME seed for every target
# to maximize comparability of stochastic GRN construction
set.seed(20260908)

cat("Starting formal network construction...\n")

tm <- system.time({
  out <- scTenifoldKnk::scTenifoldKnk(
    countMatrix = X,
    gKO = target,
    transcriptomeWide = FALSE,
    qc = FALSE,
    nc_lambda = 0,
    nc_nNet = 5,
    nc_nCells = min(300L, ncol(X)),
    nc_nComp = 3,
    nc_scaleScores = TRUE,
    nc_symmetric = FALSE,
    nc_q = 0.9,
    nc_priorNetwork = NULL,
    td_K = 3,
    td_maxIter = 1000,
    td_maxError = 1e-5,
    td_nDecimal = 3,
    ma_nDim = 2,
    dr_empiricalNull = FALSE,
    nCores = 8
  )
})

# --------------------------------
# Save complete result
# --------------------------------
saveRDS(out, file.path(Sys.getenv("BIBA_PROJECT_ROOT", unset="."), "results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/ALDH1A1/ALDH1A1_FORMAL_KNK_OUTPUT.rds"), compress=TRUE)
capture.output(str(out, max.level=3), file=file.path(Sys.getenv("BIBA_PROJECT_ROOT", unset="."), "results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/ALDH1A1/ALDH1A1_OUTPUT_STRUCTURE.txt"))

# --------------------------------
# Differential regulation
# --------------------------------
dr <- out$diffRegulation
required_cols <- c(
  "gene",
  "distance",
  "Z",
  "FC",
  "p.value",
  "p.adj"
)
stopifnot(
  all(
    required_cols %in%
      colnames(dr)
  )
)

dr$perturbed_target <- target
dr$FDR05 <-
  !is.na(dr$p.adj) &
  dr$p.adj < 0.05

# downstream flag:
# remove directly perturbed gene from downstream interpretation
dr$downstream_gene <-
  dr$gene != target

# robust ordering
dr <- dr[
  order(
    dr$p.adj,
    -dr$distance
  ),
  ,
  drop=FALSE
]

write.csv(dr, file.path(Sys.getenv("BIBA_PROJECT_ROOT", unset="."), "results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/ALDH1A1/ALDH1A1_FORMAL_diffRegulation.csv"), row.names=FALSE)

sig <- dr[
  dr$FDR05 &
  dr$downstream_gene,
  ,
  drop=FALSE
]
sig <- sig[
  order(
    sig$p.adj,
    -sig$distance
  ),
  ,
  drop=FALSE
]
write.csv(sig, file.path(Sys.getenv("BIBA_PROJECT_ROOT", unset="."), "results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/ALDH1A1/ALDH1A1_FORMAL_FDR05_genes.csv"), row.names=FALSE)

top50 <- head(
  dr[
    dr$downstream_gene,
    ,
    drop=FALSE
  ],
  50
)
write.csv(top50, file.path(Sys.getenv("BIBA_PROJECT_ROOT", unset="."), "results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/ALDH1A1/ALDH1A1_FORMAL_TOP50.csv"), row.names=FALSE)

# --------------------------------
# Summary
# --------------------------------
n_sig <- sum(
  dr$FDR05 &
  dr$downstream_gene,
  na.rm=TRUE
)
min_fdr <- suppressWarnings(
  min(
    dr$p.adj[
      dr$downstream_gene
    ],
    na.rm=TRUE
  )
)
max_dist <- suppressWarnings(
  max(
    dr$distance[
      dr$downstream_gene
    ],
    na.rm=TRUE
  )
)
if (!is.finite(min_fdr)) min_fdr <- NA_real_
if (!is.finite(max_dist)) max_dist <- NA_real_

# Lightweight network summaries
# useful later to verify WT consistency
wt_sum <- sum(
  abs(out$tensorNetworks$WT)
)
ko_sum <- sum(
  abs(out$tensorNetworks$KO)
)
wt_nnz <- sum(
  out$tensorNetworks$WT != 0
)
ko_nnz <- sum(
  out$tensorNetworks$KO != 0
)

status_lines <- c(
  paste0(
    "Target: ",
    target
  ),
  "Status: PASS",
  paste0(
    "Genes: ",
    nrow(X)
  ),
  paste0(
    "Cells: ",
    ncol(X)
  ),
  paste0(
    "FDR<0.05 downstream genes: ",
    n_sig
  ),
  paste0(
    "Minimum downstream FDR: ",
    signif(min_fdr,6)
  ),
  paste0(
    "Maximum downstream distance: ",
    signif(max_dist,6)
  ),
  paste0(
    "WT abs-weight sum: ",
    signif(wt_sum,8)
  ),
  paste0(
    "KO abs-weight sum: ",
    signif(ko_sum,8)
  ),
  paste0(
    "WT nonzero edges: ",
    wt_nnz
  ),
  paste0(
    "KO nonzero edges: ",
    ko_nnz
  ),
  paste0(
    "Elapsed seconds: ",
    unname(tm["elapsed"])
  )
)
writeLines(status_lines, file.path(Sys.getenv("BIBA_PROJECT_ROOT", unset="."), "results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/ALDH1A1/ALDH1A1_FORMAL_STATUS.txt"))
capture.output(sessionInfo(), file=file.path(Sys.getenv("BIBA_PROJECT_ROOT", unset="."), "results/_ADVANCED_SC_REPAIR_RERUN_V2/05_GRN_VirtualPerturbation/04_FORMAL_scTenifoldKnk/ALDH1A1/ALDH1A1_sessionInfo.txt"))

cat("\n====================================\n")
cat("FORMAL KNOCKOUT COMPLETE:", target, "\n")
cat("====================================\n")
cat("FDR<0.05 downstream genes:", n_sig, "\n")
cat("Minimum FDR:", min_fdr, "\n")
cat("Elapsed seconds:", unname(tm["elapsed"]), "\n")

# explicit memory cleanup
rm(out, X, dr, sig, top50)
gc()
