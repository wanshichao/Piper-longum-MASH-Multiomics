#!/usr/bin/env Rscript
options(stringsAsFactors=FALSE)
.libPaths(c(file.path(Sys.getenv("BIBA_PROJECT_ROOT", unset="."), "envs/R_normalization"),
            file.path(Sys.getenv("BIBA_PROJECT_ROOT", unset="."), "R_library_4.4"),.libPaths()))
suppressPackageStartupMessages({library(Seurat);library(data.table);library(Matrix);library(ggplot2)})
root <- Sys.getenv("BIBA_PROJECT_ROOT", unset=".")
base <- file.path(root,"results/_REVIEWER_STRENGTHENING/01_RANDOM_SIGNATURE_NULL_V1")
out <- file.path(base,"01_SC_NULL");audit <- file.path(base,"00_AUDIT")
sets <- fread(file.path(out,"random_gene_sets_long_refined.csv"),select=c("iteration","real_gene","matched_gene"))
stopifnot(nrow(sets)==5000L*336L,uniqueN(sets$iteration)==5000L)
meta <- fread(file.path(root,"results/scRNA/result10A_clean_state_annotation/tables/Step10A_allcell_metadata_with_clean_state.csv"),
              select=c("cell_barcode","Patient.ID","Fibrosis.score..F0.4.","clean_state","clean_major_type"))
hep <- meta[clean_major_type=="Hepatocyte" & !is.na(clean_state)]
setorder(hep,cell_barcode)
stopifnot(uniqueN(hep$Patient.ID)==47L,nrow(hep)==64383L)
patient <- split(seq_len(nrow(hep)),hep$Patient.ID)
paired <- intersect(names(split(which(hep$clean_state=="Stress/inflammatory hepatocytes"),hep$Patient.ID[hep$clean_state=="Stress/inflammatory hepatocytes"])),
                    names(split(which(hep$clean_state=="Core hepatocytes"),hep$Patient.ID[hep$clean_state=="Core hepatocytes"])))
stress <- lapply(paired,function(p) which(hep$Patient.ID==p & hep$clean_state=="Stress/inflammatory hepatocytes"))
core <- lapply(paired,function(p) which(hep$Patient.ID==p & hep$clean_state=="Core hepatocytes"))
patient_fibrosis <- hep[,.(fibrosis=unique(`Fibrosis.score..F0.4.`)),by=Patient.ID]
stopifnot(nrow(patient_fibrosis)==uniqueN(hep$Patient.ID))
mild <- patient_fibrosis[fibrosis %in% 0:1,Patient.ID]
advanced <- patient_fibrosis[fibrosis %in% 3:4,Patient.ID]
stopifnot(length(mild)==14L,length(advanced)==21L,length(paired)==14L)
cat("READING scRNA SCT source...\n")
obj <- readRDS(file.path(root,"results/scRNA/GSE202379_BibaScore_Seurat.rds"))
stopifnot(all(hep$cell_barcode %in% colnames(obj)))
frozen_score <- obj@meta.data[hep$cell_barcode,"Biba_total_score1"]
all_x <- SeuratObject::LayerData(obj[["SCT"]],layer="data")
all_mean <- Matrix::rowMeans(all_x)
x <- all_x[,hep$cell_barcode,drop=FALSE]
rm(all_x,obj);gc()
pool_genes <- rownames(x)
stopifnot(length(pool_genes)==30117L)
all_mean <- all_mean[pool_genes]
all_mean <- all_mean[order(all_mean)]
set.seed(1)
cut <- ggplot2::cut_number(all_mean+rnorm(length(all_mean))/1e30,n=24,labels=FALSE,right=FALSE)
names(cut) <- names(all_mean)
post_bin_rng <- .Random.seed
bins <- split(names(cut),cut)
all_bin_sizes <- lengths(bins)
stopifnot(all(all_bin_sizes>=100L),all(!is.na(cut)))
fwrite(data.table(bin=seq_along(bins),n_genes=all_bin_sizes),file.path(audit,"scRNA_AddModuleScore_control_bin_sizes.csv"))
inflam <- fread(file.path(audit,"Primary_Inflammatory_Stress_frozen_313.csv"))$gene
inflam_no_overlap <- fread(file.path(audit,"Primary_Inflammatory_Stress_overlap_excluded.csv"))$gene
program_score <- function(genes){
  genes <- intersect(genes,pool_genes)
  y <- x[genes,,drop=FALSE]
  mu <- Matrix::rowMeans(y)
  sdev <- sqrt(pmax(0,Matrix::rowMeans(y^2)-mu^2))
  keep <- is.finite(sdev)&sdev>0
  y <- y[keep,,drop=FALSE];mu <- mu[keep];sdev <- sdev[keep]
  ans <- as.numeric(Matrix::colMeans(Diagonal(x=1/sdev)%*%y)-mean(mu/sdev))
  list(score=ans,n_matched=length(genes),n_variable=length(mu))
}
pg1 <- program_score(inflam);pg2 <- program_score(inflam_no_overlap)
fwrite(data.table(program=c("frozen_313","overlap_excluded_288"),
                  n_source=c(length(inflam),length(inflam_no_overlap)),
                  n_matched=c(pg1$n_matched,pg2$n_matched),
                  n_nonzero_sd=c(pg1$n_variable,pg2$n_variable)),
       file.path(audit,"scRNA_program_score_gene_QC.csv"))
patient_program <- function(s) vapply(patient,function(i) median(s[i]),numeric(1))
pg_pat1 <- patient_program(pg1$score);pg_pat2 <- patient_program(pg2$score)
stdscore <- function(s) as.numeric((s-mean(s))/sd(s))
# Cliff's delta: P(advanced > mild) - P(advanced < mild).
cliff_delta <- function(a,b){d <- outer(a,b,"-");(sum(d>0)-sum(d<0))/length(d)}
endpoint <- function(s){
  s <- stdscore(s)
  med <- vapply(patient,function(i) median(s[i]),numeric(1))
  delta <- vapply(seq_along(paired),function(k) median(s[stress[[k]]])-median(s[core[[k]]]),numeric(1))
  c(rho_inflammatory=suppressWarnings(cor(med[names(pg_pat1)],pg_pat1,method="spearman")),
    rho_overlap_excluded=suppressWarnings(cor(med[names(pg_pat2)],pg_pat2,method="spearman")),
    advanced_mild_cliff=cliff_delta(med[as.character(advanced)],med[as.character(mild)]),
    stress_core_median_paired_delta=median(delta))
}
real <- endpoint(frozen_score)
fwrite(data.table(endpoint=names(real),real_statistic=as.numeric(real),
                  n_patients=c(length(patient),length(patient),length(mild)+length(advanced),length(paired)),
                  unit=c("patient","patient","patient","paired patient")),
       file.path(out,"scRNA_real_endpoint_statistics.csv"))
calc_controls <- function(features){
  .Random.seed <<- post_bin_rng
  ctr <- lapply(features,function(g) sample(bins[[as.character(cut[[g]])]],size=100L,replace=FALSE))
  unique(unlist(ctr,use.names=FALSE))
}
batch_n <- 20L
smoke <- identical(Sys.getenv("BIBA_SC_SMOKE"),"1")
max_iter <- if(smoke) 20L else 5000L
stat_file <- file.path(out,if(smoke) "scRNA_null_smoke_20.csv" else "scRNA_null_5000_statistics.csv")
control_file <- file.path(out,if(smoke) "scRNA_null_smoke_control_QC.csv" else "scRNA_null_control_QC.csv")
if(file.exists(stat_file)||file.exists(control_file)) stop("Refusing to overwrite existing endpoint output")
for(start in seq.int(1L,max_iter,by=batch_n)){
  finish <- min(max_iter,start+batch_n-1L)
  ww <- vector("list",finish-start+1L)
  ctr_qc <- vector("list",length(ww))
  for(iter in start:finish){
    g <- sets[iteration==iter,matched_gene]
    stopifnot(length(g)==336L,uniqueN(g)==336L,all(g %in% pool_genes))
    ctrl <- calc_controls(g)
    w <- numeric(length(pool_genes));names(w) <- pool_genes
    w[g] <- w[g]+1/length(g)
    w[ctrl] <- w[ctrl]-1/length(ctrl)
    ww[[iter-start+1L]] <- Matrix(w,ncol=1,sparse=TRUE)
    ctr_qc[[iter-start+1L]] <- data.table(iteration=iter,n_controls=length(ctrl),
                                          n_control_signature_overlap=sum(ctrl %in% g))
  }
  W <- do.call(cbind,ww)
  scores <- as.matrix(Matrix::crossprod(W,x))
  stat <- rbindlist(lapply(seq_len(nrow(scores)),function(j){
    data.table(iteration=start+j-1L,t(endpoint(as.numeric(scores[j,]))))
  }))
  fwrite(stat,stat_file,append=start>1L,col.names=start==1L)
  fwrite(rbindlist(ctr_qc),control_file,append=start>1L,col.names=start==1L)
  cat("SCORED",finish,"of",max_iter,"sets\n")
}
if(!smoke){
  null <- fread(stat_file)
  res <- rbindlist(lapply(names(real),function(e){
    z <- null[[e]];tr <- real[[e]]
    data.table(endpoint=e,real_statistic=tr,null_median=median(z),
               null_q025=unname(quantile(z,.025)),null_q975=unname(quantile(z,.975)),
               percentile=mean(z<tr),
               empirical_p_two_sided=(1+sum(abs(z)>=abs(tr)))/(length(z)+1),
               n_random=length(z))
  }))
  fwrite(res,file.path(out,"scRNA_null_endpoint_summary.csv"))
}
cat(if(smoke) "SC_SMOKE_COMPLETE\n" else "SC_NULL_COMPLETE\n")
