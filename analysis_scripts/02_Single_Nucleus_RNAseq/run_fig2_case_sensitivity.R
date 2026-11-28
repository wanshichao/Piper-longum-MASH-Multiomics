options(stringsAsFactors=FALSE)
root <- Sys.getenv("BIBA_PROJECT_ROOT", unset=".");out<-Sys.getenv('SENS_OUT');stopifnot(dir.exists(out))
.libPaths(c(file.path(root,'R_library_4.4'),Sys.getenv("BIBA_R_LIBRARY", unset=.Library),.libPaths()))
suppressPackageStartupMessages(library(edgeR))
rd<-function(p) read.csv(file.path(root,p),check.names=FALSE,fileEncoding='UTF-8-BOM')
cross<-rd('results/_FOUR_GEO_CLINICAL_AUDIT_FINAL/04_GSE202379_PATIENT_SAMPLE_CROSSWALK.csv')
patients<-unique(cross[,c('Local_patient_ID','Local_disease_status','Local_fibrosis_stage')]);names(patients)<-c('Patient.ID','Disease.status','Fibrosis.stage');stopifnot(nrow(patients)==47)
patients$healthy<-patients$Disease.status=='Healthy control'
unique_ids<-function(p,col='Patient.ID') unique(as.character(rd(p)[[col]]))
patients$in_patient_state_fraction<-patients$Patient.ID %in% unique_ids('results/_Figure2_hepatocyte_state_deepening_v1/02_patient_state_abundance/patient_state_fractions.csv')
patients$in_state_pseudobulk_any<-patients$Patient.ID %in% unique_ids('results/_Figure2_hepatocyte_state_deepening_v1/03_patient_state_pseudobulk/pseudobulk_sample_metadata.csv')
patients$in_patient_state_score<-patients$Patient.ID %in% unique_ids('results/_Figure2_hepatocyte_state_deepening_v1/04_patient_level_scores/patient_state_signature_scores.csv')
coremeta<-rd('results/_Figure2_core_hepatocyte_formal_v3/02_pseudobulk/core_primary_metadata_cell50.csv');coremeta$Patient.ID<-as.character(coremeta$Patient.ID)
patients$in_final_Figure2D_core50<-patients$Patient.ID %in% coremeta$Patient.ID
patients$in_matched_null_patient_endpoint<-TRUE
patients$in_matched_null_advanced_mild<-patients$in_matched_null_patient_endpoint & suppressWarnings(as.numeric(patients$Fibrosis.stage)) %in% c(0,1,3,4)
patients$GSM_IDs<-vapply(patients$Patient.ID,function(p) paste(cross$GSM_ID[cross$Local_patient_ID==p],collapse=';'),character(1))
patients$SLX_IDs<-vapply(patients$Patient.ID,function(p) paste(unique(cross$Local_expression_library_ID[cross$Local_patient_ID==p]),collapse=';'),character(1))
patients$GSM_SLX_mapping_formal<-FALSE
patients$matched_null_input_basis<-'script 04_scRNA_matched_null_endpoints.R reads 47 patient IDs from frozen Step10A metadata; no separate endpoint ID manifest'
write.csv(patients,file.path(out,'03_GSE202379_PATIENT_INPUT_AUDIT.csv'),row.names=FALSE)
cat('Patient source counts:',sapply(patients[,grep('^in_',names(patients)),drop=FALSE],sum),' healthy included:',sapply(patients[,grep('^in_',names(patients)),drop=FALSE],function(z)sum(z&patients$healthy)),'\n')
# Refit only the already frozen core-hepatocyte patient pseudobulk counts with the original edgeR formula.
cts<-readRDS(file.path(root,'results/_Figure2_core_hepatocyte_formal_v3/02_pseudobulk/core_primary_raw_counts_cell50.rds'))
meta<-coremeta;meta$Age<-as.numeric(meta$Age);meta$BMI<-as.numeric(meta$BMI);meta$Gender<-factor(meta$Gender);meta$Diabetes.type.2<-factor(meta$Diabetes.type.2);meta$fibrosis_score_num<-as.numeric(meta$fibrosis_score_num);meta$fibrosis_binary<-factor(meta$fibrosis_binary,levels=c('mild','advanced'))
stopifnot(setequal(colnames(cts),meta$Patient.ID),nrow(meta)==37)
run_edger<-function(design_type,case_only){
 m<-meta[if(case_only) meta$Disease.status!='Healthy control' else rep(TRUE,nrow(meta)),,drop=FALSE]
 if(design_type=='binary')m<-m[!is.na(m$fibrosis_binary),,drop=FALSE]
 form<-if(design_type=='binary') ~Age+Gender+BMI+Diabetes.type.2+fibrosis_binary else ~Age+Gender+BMI+Diabetes.type.2+fibrosis_score_num
 mf<-model.frame(form,data=m,na.action=na.omit);m<-m[rownames(mf),,drop=FALSE];dm<-model.matrix(form,data=mf)
 y<-DGEList(counts=cts[,m$Patient.ID,drop=FALSE]);keep<-filterByExpr(y,design=dm);y<-y[keep,,keep.lib.sizes=FALSE];y<-calcNormFactors(y,method='TMM');y<-estimateDisp(y,dm,robust=TRUE);fit<-glmQLFit(y,dm,robust=TRUE);term<-if(design_type=='binary') 'fibrosis_binaryadvanced' else 'fibrosis_score_num';ql<-glmQLFTest(fit,coef=term);tt<-topTags(ql,n=Inf,sort.by='none')$table;tt$gene<-rownames(tt)
 data.frame(design=design_type,case_only=case_only,n=nrow(m),healthy_n=sum(m$Disease.status=='Healthy control'),tested_genes=nrow(tt),FDR05=sum(tt$FDR<0.05),up=sum(tt$FDR<0.05&tt$logFC>0),down=sum(tt$FDR<0.05&tt$logFC<0),source_gene_count=nrow(cts),stringsAsFactors=FALSE)->summary
 list(summary=summary,genes=tt)
}
ed<-list();for(de in c('ordinal','binary'))for(co in c(FALSE,TRUE)){key<-paste(de,co,sep='_');cat('Running edgeR',key,'\n');ed[[key]]<-run_edger(de,co)}
edsum<-do.call(rbind,lapply(ed,'[[','summary'));write.csv(edsum,file.path(out,'09_FIGURE2_CORE_DEG_SENSITIVITY.csv'),row.names=FALSE)
orig<-rd('results/_Figure2_core_hepatocyte_formal_v3/04_edgeR/core_fibrosis_ordinal_edgeR.csv');same<-merge(orig[,c('gene','logFC','PValue','FDR')],ed[['ordinal_FALSE']]$genes[,c('gene','logFC','PValue','FDR')],by='gene',suffixes=c('.frozen','.reproduced'))
cat('Formal Figure2D original reproduction: genes',nrow(same),'max logFC difference',max(abs(same$logFC.frozen-same$logFC.reproduced)),'max FDR difference',max(abs(same$FDR.frozen-same$FDR.reproduced)),'\n')
stopifnot(nrow(same)==nrow(orig),max(abs(same$logFC.frozen-same$logFC.reproduced))<1e-8)
for(key in names(ed)){if(grepl('TRUE',key))write.csv(ed[[key]]$genes,file.path(out,paste0('10_FIGURE2_',key,'_edgeR.csv')),row.names=FALSE)}
# Original v4 patient-fraction regression, covariates and BH family retained.
frac<-rd('results/_Figure2_core_identity_plasticity_audit_v4/05_patient_level_fractions/patient_category_fractions_A_B.csv');frac$Patient.ID<-as.character(frac$Patient.ID)
fr<-do.call(rbind,lapply(split(frac,list(frac$scheme,frac$category),drop=TRUE),function(d)do.call(rbind,lapply(c(FALSE,TRUE),function(co){if(co)d<-d[!d$Patient.ID %in% patients$Patient.ID[patients$healthy],,drop=FALSE];form<-fraction~Age+Gender+BMI+Diabetes.type.2+fibrosis_score_num;fit<-try(lm(form,data=d),silent=TRUE);if(inherits(fit,'try-error')||!'fibrosis_score_num'%in%rownames(summary(fit)$coefficients)){form<-fraction~fibrosis_score_num;fit<-lm(form,data=d)};cc<-summary(fit)$coefficients;data.frame(scheme=d$scheme[1],category=d$category[1],case_only=co,n=nrow(model.frame(fit)),healthy_n=sum(d$Patient.ID%in%patients$Patient.ID[patients$healthy]),effect=cc['fibrosis_score_num',1],se=cc['fibrosis_score_num',2],PValue=cc['fibrosis_score_num',4],formula=paste(deparse(formula(fit)),collapse=' '))}))))
for(co in c(FALSE,TRUE)){ix<-fr$case_only==co;fr$FDR[ix]<-p.adjust(fr$PValue[ix],method='BH')}
write.csv(fr,file.path(out,'11_FIGURE2_PATIENT_FRACTION_SENSITIVITY.csv'),row.names=FALSE)
oldfr<-rd('results/_Figure2_core_identity_plasticity_audit_v4/05_patient_level_fractions/patient_fraction_fibrosis_trend_statistics.csv');mm<-merge(oldfr,fr[!fr$case_only,],by=c('scheme','category'));cat('Patient fraction original max coefficient difference:',max(abs(mm$effect.x-mm$effect.y)),'\n')
cat('edgeR version:',as.character(packageVersion('edgeR')),'\n')
