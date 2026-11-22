#!/usr/bin/env Rscript
# Secondary sensitivity: reproduce the former CZ comparison in the direct
# 0-10 y baseline disease-free risk set. Published CZ weights are unchanged.
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
config_file <- if (length(args)) normalizePath(args[1]) else normalizePath("config.R")
e <- new.env(parent=baseenv()); sys.source(config_file,envir=e); cfg <- as.list(e)

ref_root <- file.path(cfg$INTERMEDIATE_DATA_ROOT,"reference","carrasco_zanini_2024")
out_root <- cfg$PREDICTION_CZ_UNIVARIATE_RISKSET_ROOT
model_out <- file.path(out_root,"model_level")
dir.create(model_out,recursive=TRUE,showWarnings=FALSE)
need_file <- function(f,label=f) if(!file.exists(f) || !is.finite(file.info(f)$size) || file.info(f)$size<=0) stop("Missing/empty ",label,": ",f,call.=FALSE)
rank_normal <- function(x){x<-as.numeric(x);ok<-is.finite(x);z<-rep(NA_real_,length(x));n<-sum(ok);if(n>1L){r<-frank(x[ok],ties.method="average");z[ok]<-qnorm((r-.5)/n)};m<-mean(z,na.rm=TRUE);if(!is.finite(m))m<-0;z[!is.finite(z)]<-m;z}

weights_file <- file.path(ref_root,"cz_weights.tsv")
pm_file <- file.path(ref_root,"cz_protein_to_olink.tsv")
ready_file <- file.path(ref_root,"cz_model_readiness.tsv")
sec_summary <- file.path(cfg$PREDICTION_UNIVARIATE_RISKSET_ROOT,"summary","prediction_secondary_univariate_riskset_fullK.tsv")
legacy_summary <- file.path(cfg$PREDICTION_PRIMARY_ROOT,"summary","prediction_primary_fullK.tsv")
pred_summary_file <- if(file.exists(sec_summary)) sec_summary else legacy_summary
for(f in c(weights_file,pm_file,ready_file,pred_summary_file,cfg$RAW_OLINK)) need_file(f)

W<-fread(weights_file);PM<-fread(pm_file);READY<-fread(ready_file);PS<-fread(pred_summary_file)
W[,cz_disease:=as.character(cz_disease)];PM[,protein_id:=as.character(protein_id)]
READY[,cz_disease:=as.character(cz_disease)];READY[,code:=as.character(code)];PS[,code:=as.character(code)]
READY<-READY[analysis_status=="READY" & !is.na(code)]
needed_pid<-unique(W[cz_disease%in%READY$cz_disease,protein_id])
PMap<-PM[protein_id%in%needed_pid & protein_mapping_status=="matched" & !is.na(protein_column)]
needed_cols<-sort(unique(PMap$protein_column));if(!length(needed_cols))stop("No mapped CZ proteins")
PROT<-fread(cfg$RAW_OLINK,select=c("eid",needed_cols),colClasses=list(character="eid"));if(anyDuplicated(PROT$eid))stop("Duplicate eid in raw Olink source")
for(pp in needed_cols)set(PROT,j=pp,value=rank_normal(PROT[[pp]]))
source(file.path(cfg$PACKAGE_ROOT,"workflow", "prediction","prediction_engine.R"))

preferred_input_root<-cfg$PREDICTION_UNIVARIATE_RISKSET_ROOT
legacy_input_root<-cfg$PREDICTION_PRIMARY_ROOT
rows<-vector("list",nrow(READY))
for(i in seq_len(nrow(READY))){
 czname<-READY$cz_disease[i];code<-READY$code[i]
 p1<-file.path(preferred_input_root,"model_inputs",code,"full_k00.rds")
 p0<-file.path(legacy_input_root,"model_inputs",code,"full_k00.rds")
 pred_input<-if(file.exists(p1))p1 else p0
 if(!file.exists(pred_input)){rows[[i]]<-data.table(code=code,cz_disease=czname,status="missing_univariate_prediction_input");next}
 obj<-readRDS(pred_input);ww<-merge(W[cz_disease==czname],PMap[,.(protein_id,protein_column)],by="protein_id",all.x=TRUE,sort=FALSE)
 if(anyNA(ww$protein_column)||anyDuplicated(ww$protein_column)){rows[[i]]<-data.table(code=code,cz_disease=czname,status="incomplete_or_duplicate_protein_mapping");next}
 jj<-match(obj$eid,PROT$eid);if(anyNA(jj)){rows[[i]]<-data.table(code=code,cz_disease=czname,status="prediction_eid_absent_from_raw_olink");next}
 pcols<-as.character(ww$protein_column);X<-as.matrix(PROT[jj,..pcols]);storage.mode(X)<-"double";score<-as.numeric(X%*%as.numeric(ww$weight));rr<-compute_partial_r2(obj$y,score,obj$C)
 code_i<-code; ps<-PS[as.character(code)==code_i & mode=="full" & as.integer(k)==0L];if(nrow(ps)>1L)ps<-ps[.N]
 mult<-if(nrow(ps)&&"liability_multiplier_prediction_riskset"%in%names(ps))as.numeric(ps$liability_multiplier_prediction_riskset[1])else NA_real_
 pdv<-if(nrow(ps)&&"PDV_liability_current_if_available"%in%names(ps))as.numeric(ps$PDV_liability_current_if_available[1])else NA_real_
 blup_r2<-if(nrow(ps)&&"R2_liab_predictor_direct_riskset"%in%names(ps))as.numeric(ps$R2_liab_predictor_direct_riskset[1])else NA_real_
 r2_liab<-if(is.finite(rr$r2)&&is.finite(mult)&&mult>0)rr$r2*mult else NA_real_
 rows[[i]]<-data.table(code=code,cz_disease=czname,status="ok",evaluation_framework="univariate_direct_0to10_baseline_disease_free_riskset",analysis_role="secondary",mapping_source=READY$mapping_source[i],mapping_confidence=READY$mapping_confidence[i],n_proteins=nrow(ww),n_eval=rr$n,n_cases_eval=rr$n_cases,n_controls_eval=rr$n_controls,score_partial_r=rr$r,R2_CZ_obs=rr$r2,liability_multiplier_prediction_riskset=mult,R2_CZ_liab=r2_liab,PDV_0to10=pdv,CZ_capture=if(is.finite(r2_liab)&&is.finite(pdv)&&pdv>0)r2_liab/pdv else NA_real_,BLUP_R2_liab=blup_r2,BLUP_capture=if(is.finite(blup_r2)&&is.finite(pdv)&&pdv>0)blup_r2/pdv else NA_real_,prediction_input=pred_input,protein_preprocessing="raw Olink NPX; rank inverse-normal transform across full raw Olink source; transformed-mean imputation; published CZ weights unchanged")
}
OUT<-rbindlist(rows,fill=TRUE,use.names=TRUE)
fwrite(OUT,file.path(model_out,"cz_sparse_score_model_level_univariate_riskset.tsv"),sep="\t")
message("Secondary univariate-risk-set CZ evaluation complete: ",OUT[status=="ok",.N]," successful")
