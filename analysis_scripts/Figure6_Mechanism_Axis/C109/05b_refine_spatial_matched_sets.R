#!/usr/bin/env Rscript
options(stringsAsFactors=FALSE)
.libPaths(c(file.path(Sys.getenv("BIBA_PROJECT_ROOT", unset="."), "envs/R_normalization"),
            file.path(Sys.getenv("BIBA_PROJECT_ROOT", unset="."), "R_library_4.4"),.libPaths()))
suppressPackageStartupMessages(library(data.table))
out <- file.path(Sys.getenv("BIBA_PROJECT_ROOT", unset="."), "results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1/02_SPATIAL_NULL")
real <- fread(file.path(out,"spatial_real_gene_metrics.csv"));bg <- fread(file.path(out,"spatial_background_gene_metrics.csv"))
stopifnot(nrow(real)==59L,nrow(bg)==941L)
setorder(real,gene);setorder(bg,gene)
scale_expr <- sd(log1p(c(real$mean_expression,bg$mean_expression)))
scale_det <- sd(c(real$detection_fraction,bg$detection_fraction))
orders <- lapply(seq_len(nrow(real)),function(i){
  d <- abs(log1p(bg$mean_expression)-log1p(real$mean_expression[i]))/scale_expr+
       abs(bg$detection_fraction-real$detection_fraction[i])/scale_det
  r <- pmax(abs(bg$mean_bin-real$mean_bin[i]),abs(bg$detection_bin-real$detection_bin[i]))
  order(r,d,bg$gene)
})
radii <- lapply(seq_len(nrow(real)),function(i)
  pmax(abs(bg$mean_bin[orders[[i]]]-real$mean_bin[i]),
       abs(bg$detection_bin[orders[[i]]]-real$detection_bin[i])))
set.seed(20260928)
N <- 5000L;BATCH <- 100L
gene_file <- file.path(out,"spatial_random_gene_sets_long_refined.csv")
qc_file <- file.path(out,"spatial_matching_QC_refined.csv")
if(file.exists(gene_file)||file.exists(qc_file)) stop("Refusing to overwrite refined spatial matching output")
for(start in seq.int(1L,N,by=BATCH)){
  finish <- min(N,start+BATCH-1L)
  rows <- vector("list",finish-start+1L);qcs <- vector("list",length(rows))
  for(iter in start:finish){
    used <- rep(FALSE,nrow(bg));pick <- integer(59L);fallback <- integer(59L)
    for(j in 1:59){
      ord <- orders[[j]];rad <- radii[[j]]
      viable <- which(!used[ord]);if(!length(viable)) stop("Background exhausted")
      r <- rad[viable[1L]]
      near <- head(viable[rad[viable]==r],3L)
      k <- ord[sample(near,1L)]
      used[k] <- TRUE;pick[j] <- k;fallback[j] <- r
    }
    z <- iter-start+1L
    rows[[z]] <- data.table(iteration=iter,real_gene=real$gene,
                           matched_gene=bg$gene[pick],fallback_radius=fallback)
    qcs[[z]] <- data.table(iteration=iter,set_size=59L,n_unique=uniqueN(pick),
      n_real_overlap=sum(bg$gene[pick] %in% real$gene),
      exact_bin_matches=sum(fallback==0L),fallback_count=sum(fallback>0L),
      max_fallback_radius=max(fallback),
      real_mean_expression=mean(real$mean_expression),
      random_mean_expression=mean(bg$mean_expression[pick]),
      real_detection=mean(real$detection_fraction),
      random_detection=mean(bg$detection_fraction[pick]))
  }
  fwrite(rbindlist(rows),gene_file,append=start>1L,col.names=start==1L)
  fwrite(rbindlist(qcs),qc_file,append=start>1L,col.names=start==1L)
  cat("SPATIAL_REFINED",finish,"of",N,"\n")
}
q <- fread(qc_file)
stopifnot(nrow(q)==N,all(q$set_size==59L),all(q$n_unique==59L),all(q$n_real_overlap==0L))
writeLines(c("# Refined spatial expression/detection matching",
  "The first top-10 within-bin pass was retained but rejected for a wide null mean-expression distribution driven by extremely highly expressed panel genes (notably APOA1); no spatial endpoint had been evaluated. This top-3 pass is authoritative.",
  "Seed 20260928, 5000 sets, 59 genes each. Strict 10x10 decile bins; randomly sample among the three nearest unused same-bin candidates by standardized absolute log1p expression plus standardized absolute detection distance; expand bin radius only if exact bin exhausted.",
  sprintf("Exact-bin picks median %d/59, fallback %d-%d.",median(q$exact_bin_matches),min(q$fallback_count),max(q$fallback_count)),
  sprintf("Mean expression real %.6f, null median %.6f [%.6f, %.6f].",q$real_mean_expression[1],median(q$random_mean_expression),quantile(q$random_mean_expression,.025),quantile(q$random_mean_expression,.975)),
  sprintf("Detection real %.6f, null median %.6f [%.6f, %.6f].",q$real_detection[1],median(q$random_detection),quantile(q$random_detection,.025),quantile(q$random_detection,.975))),
  file.path(out,"spatial_matching_summary_refined.md"))
cat("SPATIAL_REFINED_COMPLETE\n")
