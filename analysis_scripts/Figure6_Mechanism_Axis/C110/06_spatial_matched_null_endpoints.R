#!/usr/bin/env Rscript
options(stringsAsFactors=FALSE)
.libPaths(c(file.path(Sys.getenv("BIBA_PROJECT_ROOT", unset="."), "envs/R_normalization"),
            file.path(Sys.getenv("BIBA_PROJECT_ROOT", unset="."), "R_library_4.4"),.libPaths()))
suppressPackageStartupMessages({library(Seurat);library(data.table);library(Matrix)})
root <- Sys.getenv("BIBA_PROJECT_ROOT", unset=".")
base <- file.path(root,"results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1")
out <- file.path(base,"02_SPATIAL_NULL");audit <- file.path(base,"00_AUDIT")
slides <- c("GSM8855042_Slide1_SeuratObject","GSM8855043_Slide2_SeuratObject")
sets <- fread(file.path(out,"spatial_random_gene_sets_long_refined.csv"))
stopifnot(nrow(sets)==5000L*59L,uniqueN(sets$iteration)==5000L)
matched <- fread(file.path(root,"results/spatial/result12C_Biba_hotspot_colocalization/tables/Step12C_matched_genes_for_Biba_and_mechanism_modules.csv"))
realgenes <- sort(matched[slide==slides[1] & set_name=="Biba_prioritized_Step8",matched_gene])
inflam <- sort(matched[slide==slides[1] & set_name=="Inflammation_STAT3_NFKB",matched_gene])
inflam_no_overlap <- setdiff(inflam,realgenes)
stopifnot(length(realgenes)==59L,length(inflam)==14L,length(inflam_no_overlap)==6L)
cat("READING frozen spatial score and repaired niche sources...\n")
score <- fread(file.path(root,"results/spatial/result12C_Biba_hotspot_colocalization/tables/Step12C_cell_level_Biba_hotspot_scores.csv"),
  select=c("slide","cell","fov","Score_Biba_prioritized_Step8","Score_Inflammation_STAT3_NFKB"))
niche <- fread(file.path(root,"results/spatial/result12H_spatial_clean_state_signature_mapping/tables/Step12H_cell_level_clean_state_scores_with_spatial_niche_FIXED_v2.csv"),
  select=c("slide.x","cell_id","spatial_niche"))
setnames(niche,c("slide.x","cell_id"),c("slide","cell"))
stopifnot(nrow(score)==107256L,nrow(niche)==107256L,
          uniqueN(score,by=c("slide","cell"))==nrow(score),
          uniqueN(niche,by=c("slide","cell"))==nrow(niche))
score <- merge(score,niche,by=c("slide","cell"),all.x=TRUE,sort=FALSE)
stopifnot(nrow(score)==107256L)
fwrite(score[,.(slide,cell,fov,spatial_niche)],file.path(audit,"spatial_repaired_niche_join_QC.csv"))
sp <- vector("list",2L)
reconciliation <- vector("list",2L)
for(i in 1:2){
  cat("READING",slides[i],"\n")
  obj <- readRDS(file.path(root,"data/spatial_GSE292268/GSE292268_RAW",paste0(slides[i],".RDS")))
  assay <- if("RNA" %in% Seurat::Assays(obj)) "RNA" else Seurat::Assays(obj)[1]
  x <- tryCatch(Seurat::GetAssayData(obj,assay=assay,layer="data"),error=function(e) NULL)
  layer <- "data"
  if(is.null(x)||nrow(x)==0L||Matrix::nnzero(x)==0L){
    x <- Seurat::GetAssayData(obj,assay=assay,layer="counts")
    x@x <- log1p(x@x);layer <- "log1p(counts) fallback"
  }
  rownames(x) <- toupper(trimws(rownames(x)))
  stopifnot(uniqueN(rownames(x))==nrow(x),all(realgenes %in% rownames(x)))
  ix <- match(colnames(x),score[slide==slides[i],cell])
  si <- score[slide==slides[i]][ix]
  stopifnot(nrow(si)==ncol(x),all(si$cell==colnames(x)),all(is.finite(si$Score_Biba_prioritized_Step8)))
  mu <- Matrix::rowMeans(x)
  sd <- sqrt(pmax(0,(Matrix::rowSums(x^2)-ncol(x)*mu^2)/(ncol(x)-1)))
  names(mu) <- rownames(x)
  names(sd) <- rownames(x)
  score_genes <- function(g){
    stopifnot(all(sd[g]>0))
    as.numeric(Matrix::colMeans(Diagonal(x=1/sd[g])%*%x[g,,drop=FALSE])-mean(mu[g]/sd[g]))
  }
  check <- score_genes(realgenes)
  err <- max(abs(check-si$Score_Biba_prioritized_Step8))
  if(!is.finite(err)||err>1e-6) stop("Spatial score method mismatch: ",slides[i]," max error ",err)
  inflammation_recalc <- score_genes(inflam)
  inflam_err <- max(abs(inflammation_recalc-si$Score_Inflammation_STAT3_NFKB))
  reconciliation[[i]] <- data.table(slide=slides[i],
    biba_reproduction_max_abs_error=err,
    inflammation_14gene_reproduction_max_abs_error=inflam_err,
    inflammation_14gene_reproduction_Pearson=cor(inflammation_recalc,si$Score_Inflammation_STAT3_NFKB),
    inflammation_frozen_column_used_for_primary_S1=TRUE,
    overlap_excluded_six_gene_score_status="RECONSTRUCTED_FROM_RECORDED_GENE_MEMBERSHIP_NOT_EXACT_FROZEN_SCORE")
  if(inflam_err>1e-6) warning("Frozen inflammation score is not exactly reproducible from recorded 14-gene map: ",slides[i]," max error ",inflam_err)
  no_overlap <- score_genes(inflam_no_overlap)
  sp[[i]] <- list(x=x,mu=mu,sd=sd,score=si,
                  inflam_no_overlap=no_overlap,
                  niche_idx=split(which(!is.na(si$spatial_niche)),si$spatial_niche[!is.na(si$spatial_niche)]))
  rm(obj);gc()
  cat("CHECK",slides[i],"real max_abs_error",err,"inflammation max_abs_error",inflam_err,"\n")
}
stopifnot(sum(vapply(sp,function(z) ncol(z$x),integer(1)))==107256L)
fwrite(rbindlist(reconciliation),file.path(audit,"spatial_score_reproduction_QC.csv"))
fwrite(rbindlist(lapply(seq_along(sp),function(i) data.table(
  slide=slides[i],n_cells=ncol(sp[[i]]$x),n_niche_mapped=sum(lengths(sp[[i]]$niche_idx)),
  n_niche_unmapped=ncol(sp[[i]]$x)-sum(lengths(sp[[i]]$niche_idx)),
  n_repaired_niches=length(sp[[i]]$niche_idx)))),file.path(audit,"spatial_endpoint_cell_niche_QC.csv"))
var_niche <- function(v,z){
  med <- vapply(z$niche_idx,function(idx) median(v[idx]),numeric(1))
  stats::var(med)
}
stat <- function(v1,v2){
  c(S1_rho_slide1=suppressWarnings(cor(v1,sp[[1]]$score$Score_Inflammation_STAT3_NFKB,method="spearman")),
    S1_rho_slide2=suppressWarnings(cor(v2,sp[[2]]$score$Score_Inflammation_STAT3_NFKB,method="spearman")),
    S1_rho_pooled=suppressWarnings(cor(c(v1,v2),c(sp[[1]]$score$Score_Inflammation_STAT3_NFKB,
                                                  sp[[2]]$score$Score_Inflammation_STAT3_NFKB),method="spearman")),
    S1_overlap_excluded_rho_slide1=suppressWarnings(cor(v1,sp[[1]]$inflam_no_overlap,method="spearman")),
    S1_overlap_excluded_rho_slide2=suppressWarnings(cor(v2,sp[[2]]$inflam_no_overlap,method="spearman")),
    S1_overlap_excluded_rho_pooled=suppressWarnings(cor(c(v1,v2),c(sp[[1]]$inflam_no_overlap,sp[[2]]$inflam_no_overlap),method="spearman")),
    S2_niche_variance_slide1=var_niche(v1,sp[[1]]),
    S2_niche_variance_slide2=var_niche(v2,sp[[2]]),
    S2_mean_slide_niche_variance=mean(c(var_niche(v1,sp[[1]]),var_niche(v2,sp[[2]]))))
}
real <- stat(sp[[1]]$score$Score_Biba_prioritized_Step8,sp[[2]]$score$Score_Biba_prioritized_Step8)
fwrite(data.table(endpoint=names(real),real_statistic=as.numeric(real)),file.path(out,"spatial_real_endpoint_statistics.csv"))
cat("REAL SPATIAL ENDPOINTS\n");print(real)
stat_file <- file.path(out,"spatial_null_5000_statistics.csv")
if(file.exists(stat_file)) stop("Refusing to overwrite existing spatial null endpoint output")
BATCH <- 20L
for(start in seq.int(1L,5000L,by=BATCH)){
  finish <- min(5000L,start+BATCH-1L)
  sg <- lapply(start:finish,function(iter){
    g <- sets[iteration==iter,matched_gene]
    stopifnot(length(g)==59L,uniqueN(g)==59L,all(g %in% rownames(sp[[1]]$x)),all(g %in% rownames(sp[[2]]$x)))
    g
  })
  batch_scores <- lapply(1:2,function(i){
    z <- sp[[i]]
    W <- sparseMatrix(i=unlist(lapply(seq_along(sg),function(j) match(sg[[j]],rownames(z$x)))),
                      j=rep(seq_along(sg),each=59L),
                      x=unlist(lapply(sg,function(g) 1/(59*z$sd[g]))),
                      dims=c(nrow(z$x),length(sg)))
    offsets <- vapply(sg,function(g) mean(z$mu[g]/z$sd[g]),numeric(1))
    ans <- as.matrix(Matrix::crossprod(W,z$x))
    sweep(ans,1,offsets,"-")
  })
  batch <- rbindlist(lapply(seq_along(sg),function(j){
    data.table(iteration=start+j-1L,t(stat(batch_scores[[1]][j,],batch_scores[[2]][j,])))
  }))
  fwrite(batch,stat_file,append=start>1L,col.names=start==1L)
  cat("SPATIAL_SCORED",finish,"of 5000\n")
}
null <- fread(stat_file)
summary <- rbindlist(lapply(names(real),function(e){
  z <- null[[e]];tr <- real[[e]]
  data.table(endpoint=e,real_statistic=tr,null_median=median(z),
             null_q025=unname(quantile(z,.025)),null_q975=unname(quantile(z,.975)),
             percentile=mean(z<tr),empirical_p_two_sided=(1+sum(abs(z)>=abs(tr)))/(length(z)+1),
             n_random=length(z),interpretation_unit=if(grepl("rho",e)) "cell effect descriptor / matched-set null" else "repaired niche effect / matched-set null")
}))
fwrite(summary,file.path(out,"spatial_null_endpoint_summary.csv"))
cat("SPATIAL_NULL_COMPLETE\n")
