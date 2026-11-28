#!/usr/bin/env Rscript
options(stringsAsFactors=FALSE)
.libPaths(c(file.path(Sys.getenv("BIBA_PROJECT_ROOT", unset="."), "envs/R_normalization"),
            file.path(Sys.getenv("BIBA_PROJECT_ROOT", unset="."), "R_library_4.4"),.libPaths()))
suppressPackageStartupMessages(library(data.table))
set.seed(20260928)
out <- file.path(Sys.getenv("BIBA_PROJECT_ROOT", unset="."), "results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/01_SC_NULL")
real <- fread(file.path(out,"scRNA_real_gene_metrics.csv"))
bg <- fread(file.path(out,"scRNA_background_gene_metrics.csv"))
stopifnot(nrow(real)==336L,nrow(bg)==29781L)
setorder(real,gene);setorder(bg,gene)
scale_expr <- sd(log1p(c(real$mean_expression,bg$mean_expression)))
scale_detect <- sd(c(real$detection_fraction,bg$detection_fraction))
stopifnot(scale_expr>0,scale_detect>0)
# Prespecified quality repair before any biological endpoint was evaluated:
# strict two-dimensional decile matching followed by nearest-neighbour
# sampling among the ten closest unused background genes in the exact bin.
# Only when an exact bin is exhausted is the Chebyshev bin radius expanded.
candidates <- lapply(seq_len(nrow(real)),function(i){
  dist <- abs(log1p(bg$mean_expression)-log1p(real$mean_expression[i]))/scale_expr+
          abs(bg$detection_fraction-real$detection_fraction[i])/scale_detect
  radius <- pmax(abs(bg$mean_bin-real$mean_bin[i]),
                 abs(bg$detection_bin-real$detection_bin[i]))
  order(radius,dist,bg$gene)
})
radius_for <- lapply(seq_len(nrow(real)),function(i)
  pmax(abs(bg$mean_bin[candidates[[i]]]-real$mean_bin[i]),
       abs(bg$detection_bin[candidates[[i]]]-real$detection_bin[i])))
setorder(real,gene)
N <- 5000L; BATCH <- 100L
gene_file <- file.path(out,"random_gene_sets_long_refined.csv")
qc_file <- file.path(out,"random_matching_QC_refined.csv")
if(file.exists(gene_file)||file.exists(qc_file)) stop("Refusing to overwrite refined random-set output")
for(start in seq.int(1L,N,by=BATCH)){
  finish <- min(N,start+BATCH-1L)
  rows <- vector("list",finish-start+1L)
  qcs <- vector("list",length(rows))
  for(iter in start:finish){
    used <- rep(FALSE,nrow(bg));pick <- integer(nrow(real));fallback <- integer(nrow(real))
    for(i in seq_len(nrow(real))){
      ord <- candidates[[i]]; rad <- radius_for[[i]]
      viable <- which(!used[ord])
      if(!length(viable)) stop("Background exhausted")
      r <- rad[viable[1L]]
      near <- viable[rad[viable]==r]
      near <- head(near,10L)
      chosen <- ord[sample(near,1L)]
      used[chosen] <- TRUE;pick[i] <- chosen;fallback[i] <- r
    }
    k <- iter-start+1L
    rows[[k]] <- data.table(iteration=iter,real_gene=real$gene,
      matched_gene=bg$gene[pick],fallback_radius=fallback,
      real_mean_expression=real$mean_expression,
      matched_mean_expression=bg$mean_expression[pick],
      real_detection_fraction=real$detection_fraction,
      matched_detection_fraction=bg$detection_fraction[pick])
    qcs[[k]] <- data.table(iteration=iter,set_size=length(pick),
      n_unique=uniqueN(pick),n_real_overlap=sum(bg$gene[pick] %in% real$gene),
      exact_bin_matches=sum(fallback==0L),fallback_count=sum(fallback>0L),
      max_fallback_radius=max(fallback),
      real_mean_expression=mean(real$mean_expression),
      random_mean_expression=mean(bg$mean_expression[pick]),
      real_mean_detection=mean(real$detection_fraction),
      random_mean_detection=mean(bg$detection_fraction[pick]),
      mean_absolute_expression_difference=mean(abs(real$mean_expression-bg$mean_expression[pick])),
      mean_absolute_detection_difference=mean(abs(real$detection_fraction-bg$detection_fraction[pick])))
  }
  fwrite(rbindlist(rows),gene_file,append=start>1L,col.names=start==1L)
  fwrite(rbindlist(qcs),qc_file,append=start>1L,col.names=start==1L)
  cat("REFINED",finish,"of",N,"sets\n")
}
q <- fread(qc_file)
stopifnot(nrow(q)==N,all(q$set_size==336L),all(q$n_unique==336L),
          all(q$n_real_overlap==0L))
summary <- c("# Refined scRNA expression/detection matching",
  "The first 10x10-bin pass was rejected on expression/detection QC before any endpoint calculation; retained as initial audit. Refined pass is authoritative.",
  "Seed 20260928; 5000 sets; 336 genes per set. Exact bin first; choose randomly among the 10 nearest unused candidates by standardized absolute log1p(mean expression) plus standardized absolute detection difference. Bin radius fallback only when exact bin has no unused candidate.",
  sprintf("Exact-bin picks: median %.0f/336; fallback range %d-%d.",median(q$exact_bin_matches),min(q$fallback_count),max(q$fallback_count)),
  sprintf("Mean expression: real %.6f; null median %.6f, 95%% range %.6f-%.6f.",q$real_mean_expression[1],median(q$random_mean_expression),quantile(q$random_mean_expression,.025),quantile(q$random_mean_expression,.975)),
  sprintf("Detection: real %.6f; null median %.6f, 95%% range %.6f-%.6f.",q$real_mean_detection[1],median(q$random_mean_detection),quantile(q$random_mean_detection,.025),quantile(q$random_mean_detection,.975)))
writeLines(summary,file.path(out,"random_matching_summary_refined.md"))
cat("SC_REFINED_MATCHING_COMPLETE\n")
