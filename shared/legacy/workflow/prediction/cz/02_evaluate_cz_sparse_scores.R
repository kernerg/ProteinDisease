#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly=TRUE)
config_file <- if (length(args)) normalizePath(args[1]) else normalizePath("config.R")
e <- new.env(parent=baseenv()); sys.source(config_file,envir=e); cfg <- as.list(e)

ref_root <- file.path(cfg$INTERMEDIATE_DATA_ROOT,"reference","carrasco_zanini_2024")
out_root <- cfg$PREDICTION_CZ_PRIMARY_ROOT
model_out <- file.path(out_root,"model_level")
dir.create(model_out,recursive=TRUE,showWarnings=FALSE)

need_file <- function(f,label=f) if(!file.exists(f) || !is.finite(file.info(f)$size) || file.info(f)$size<=0) stop("Missing/empty ",label,": ",f,call.=FALSE)
rank_normal <- function(x){
  x<-as.numeric(x); ok<-is.finite(x); z<-rep(NA_real_,length(x)); n<-sum(ok)
  if(n>1L){r<-frank(x[ok],ties.method="average");z[ok]<-qnorm((r-.5)/n)}
  m<-mean(z,na.rm=TRUE); if(!is.finite(m))m<-0; z[!is.finite(z)]<-m; z
}

weights_file <- file.path(ref_root,"cz_weights.tsv")
map_file <- file.path(ref_root,"cz_disease_to_icd.tsv")
pm_file <- file.path(ref_root,"cz_protein_to_olink.tsv")
ready_file <- file.path(ref_root,"cz_model_readiness.tsv")
pred_summary_file <- file.path(
  cfg$PREDICTION_BIVARIATE_PRIMARY_ROOT,"summary","prediction_primary_bivariate_fullK.tsv"
)
for(f in c(weights_file,map_file,pm_file,ready_file,pred_summary_file,cfg$RAW_OLINK)) need_file(f)

W<-fread(weights_file); MAP<-fread(map_file); PM<-fread(pm_file); READY<-fread(ready_file); PS<-fread(pred_summary_file)
W[,cz_disease:=as.character(cz_disease)]; MAP[,cz_disease:=as.character(cz_disease)]; PM[,protein_id:=as.character(protein_id)]
READY[,cz_disease:=as.character(cz_disease)]; READY[,code:=as.character(code)]; PS[,code:=as.character(code)]
READY <- READY[analysis_status=="READY" & !is.na(code)]
if(!nrow(READY)) stop("No READY CZ models in ",ready_file)

# Protein transformation intentionally follows the validated historical CZ
# reconstruction exactly: rank-normalize each required raw Olink NPX column
# across the full raw Olink table, then mean-impute on the transformed scale.
needed_pid <- unique(W[cz_disease %in% READY$cz_disease,protein_id])
PMap <- PM[protein_id %in% needed_pid & protein_mapping_status=="matched" & !is.na(protein_column)]
needed_cols <- sort(unique(PMap$protein_column))
if(!length(needed_cols)) stop("No mapped CZ proteins")
message("Reading raw Olink IDs + ",length(needed_cols)," CZ protein columns...")
PROT <- fread(cfg$RAW_OLINK,select=c("eid",needed_cols),colClasses=list(character="eid"))
if(anyDuplicated(PROT$eid)) stop("Duplicate eid in raw Olink source")
for(j in seq_along(needed_cols)){
  pp<-needed_cols[j]
  if(j==1L || j%%25L==0L || j==length(needed_cols)) message("  transform ",j,"/",length(needed_cols)," ",pp)
  set(PROT,j=pp,value=rank_normal(PROT[[pp]]))
}

engine <- file.path(cfg$PACKAGE_ROOT,"workflow", "prediction","prediction_engine.R")
source(engine)

rows <- vector("list",nrow(READY))
for(i in seq_len(nrow(READY))){
  czname <- READY$cz_disease[i]; code <- READY$code[i]
  message("CZ model ",i,"/",nrow(READY),": ",czname," -> ",code)

  # Main comparison uses the exact same participant set, C0/C10 representation,
  # incident contrast and liability multiplier as the primary bivariate BLUP.
  pred_input <- file.path(cfg$PREDICTION_BIVARIATE_PRIMARY_ROOT,"model_inputs",code,"full_k00.rds")
  if(!file.exists(pred_input)){
    rows[[i]]<-data.table(code=code,cz_disease=czname,status="missing_bivariate_prediction_input",prediction_input=pred_input);next
  }
  obj<-readRDS(pred_input)
  if(!identical(obj$framework,"bivariate_cumulative_C0_C10")){
    rows[[i]]<-data.table(code=code,cz_disease=czname,status="wrong_prediction_framework",prediction_input=pred_input);next
  }

  ww<-W[cz_disease==czname]
  ww<-merge(ww,PMap[,.(protein_id,protein_column)],by="protein_id",all.x=TRUE,sort=FALSE)
  if(anyNA(ww$protein_column) || anyDuplicated(ww$protein_column)){
    rows[[i]]<-data.table(code=code,cz_disease=czname,status="incomplete_or_duplicate_protein_mapping",prediction_input=pred_input);next
  }
  jj<-match(obj$eid,PROT$eid)
  if(anyNA(jj)){
    rows[[i]]<-data.table(code=code,cz_disease=czname,status="prediction_eid_absent_from_raw_olink",n_missing_eid=sum(is.na(jj)),prediction_input=pred_input);next
  }

  pcols<-as.character(ww$protein_column)
  X<-as.matrix(PROT[jj,..pcols]); storage.mode(X)<-"double"
  beta<-as.numeric(ww$weight); score<-as.numeric(X%*%beta)
  rr<-compute_partial_r2(obj$y_incident,score,obj$C)

  code_i<-code; ps<-PS[as.character(code)==code_i & mode=="full" & as.integer(k)==0L]
  if(nrow(ps)>1L) ps<-ps[.N]
  mult<-as.numeric(obj$liability_scale)
  pdv<-if(nrow(ps)&&"PDV_liability_bivariate"%in%names(ps))as.numeric(ps$PDV_liability_bivariate[1])else NA_real_
  pdv_obs<-if(nrow(ps)&&"PDV_observed_bivariate"%in%names(ps))as.numeric(ps$PDV_observed_bivariate[1])else NA_real_
  blup_r2<-if(nrow(ps)&&"R2_liab_predictor_bivariate"%in%names(ps))as.numeric(ps$R2_liab_predictor_bivariate[1])else NA_real_
  blup_r2_obs<-if(nrow(ps)&&"R2_obs_predictor"%in%names(ps))as.numeric(ps$R2_obs_predictor[1])else NA_real_
  r2_liab<-if(is.finite(rr$r2)&&is.finite(mult)&&mult>0)rr$r2*mult else NA_real_
  cz_capture<-if(is.finite(r2_liab)&&is.finite(pdv)&&pdv>0)r2_liab/pdv else NA_real_
  cz_capture_obs<-if(is.finite(rr$r2)&&is.finite(pdv_obs)&&pdv_obs>0)rr$r2/pdv_obs else NA_real_
  if(is.finite(cz_capture)&&is.finite(cz_capture_obs)&&abs(cz_capture-cz_capture_obs)>1e-8*max(1,abs(cz_capture),abs(cz_capture_obs)))
    stop("CZ observed/liability capture mismatch for ",code," / ",czname)

  rows[[i]]<-data.table(
    code=code,cz_disease=czname,status="ok",
    evaluation_framework="bivariate_cumulative_C0_C10",
    analysis_role="main_CZ_comparison",
    mapping_source=READY$mapping_source[i],mapping_confidence=READY$mapping_confidence[i],
    n_proteins=nrow(ww),n_eval=rr$n,n_cases_eval=rr$n_cases,n_controls_eval=rr$n_controls,
    n_prevalent=sum(obj$Y_cumulative[,"C0"]==1),
    score_partial_r=rr$r,R2_CZ_obs=rr$r2,
    liability_multiplier_bivariate=mult,R2_CZ_liab=r2_liab,
    PDV_observed_0to10=pdv_obs,PDV_0to10=pdv,
    CZ_capture=cz_capture,CZ_capture_observed=cz_capture_obs,
    BLUP_R2_obs=blup_r2_obs,BLUP_R2_liab=blup_r2,
    BLUP_capture=if(is.finite(blup_r2)&&is.finite(pdv)&&pdv>0)blup_r2/pdv else NA_real_,
    prediction_input=pred_input,
    phenotype_representation="C0/C10 cumulative bivariate framework; prediction target C10-C0 on common paper cohort",
    protein_preprocessing="raw Olink NPX; rank inverse-normal transform across full raw Olink source; transformed-mean imputation; published CZ weights unchanged"
  )
}
OUT<-rbindlist(rows,fill=TRUE,use.names=TRUE)
fwrite(OUT,file.path(model_out,"cz_sparse_score_model_level.tsv"),sep="\t")
fwrite(data.table(status=names(table(OUT$status)),n=as.integer(table(OUT$status))),file.path(model_out,"status_counts.tsv"),sep="\t")
message("CZ BIVARIATE model-level evaluation complete: ",OUT[status=="ok",.N]," successful / ",nrow(OUT)," READY mappings")
