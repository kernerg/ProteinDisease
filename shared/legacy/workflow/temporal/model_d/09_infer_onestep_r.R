#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=3L) stop('Usage: Rscript temporal/model_d/09_infer_onestep_r.R config.R MODALITY CODE')
config_file <- normalizePath(args[1]); modality <- tolower(args[2]); code <- args[3]
if(!modality%in%c('protein','snp')) stop('MODALITY must be protein or snp')
if(!grepl('^[A-Z][0-9][0-9]$',code)) stop('Invalid ICD code: ',code)
e <- new.env(parent=baseenv()); sys.source(config_file,envir=e); cfg <- as.list(e)
this_file <- sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
package_root <- dirname(dirname(dirname(dirname(normalizePath(this_file)))))
source(file.path(package_root,"core", "model",'lowrank_multivariate_reml.R'))
source(file.path(package_root,"core", "model",'liability_scale.R'))
source(file.path(package_root,"core", "model",'interval_basis_reml.R'))
source(file.path(package_root,"core", "model",'model_d_temporal_inference.R'))
source(file.path(package_root,"core", "model",'model_d_temporal_onestep.R'))

if(modality=='protein') {
  input_file <- file.path(cfg$TEMPORAL_BROAD_WINDOW_ROOT,'model_inputs',code,'trivariate_full_k00.rds')
  reference_file <- file.path(cfg$TEMPORAL_BROAD_WINDOW_ROOT,'model_fits',code,'trivariate_full_k00','fit.rds')
} else {
  input_file <- file.path(cfg$TEMPORAL_SNP_MODEL_INPUT_ROOT,code,'trivariate_full_k00.rds')
  reference_file <- file.path(cfg$TEMPORAL_SNP_C_FIT_ROOT,code,'trivariate_full_k00','fit.rds')
}
if(!file.exists(input_file)) stop('Missing trivariate input: ',input_file)
if(!file.exists(reference_file)) stop('Missing PSD reference fit: ',reference_file)

input_C <- readRDS(input_file)
reference_C <- readRDS(reference_file)
basis <- model_d_trivariate_basis()
input_D <- model_d_transform_input(input_C,basis)
reference_D <- model_d_transform_fit(reference_C,basis$T,basis$new_traits)

ans <- tryCatch(model_d_temporal_onestep_r(input_D,reference_D,preferred_method='Fisher'),error=function(err)err)
outdir <- file.path(cfg$TEMPORAL_MODEL_D_BROAD_WINDOW_ROOT,modality,code)
dir.create(outdir,recursive=TRUE,showWarnings=FALSE)

if(inherits(ans,'error')) {
  row <- data.table(
    code=code,modality=modality,estimator='one_step_unbounded_r_v9',
    r_point_estimate_ok=FALSE,r_se_ok=FALSE,r_base_psd=NA_real_,r_onestep=NA_real_,
    r_correction=NA_real_,r_se=NA_real_,r_CI_low=NA_real_,r_CI_high=NA_real_,
    z_r_equal_1=NA_real_,p_r_equal_1=NA_real_,estimate_outside_unit_interval=NA,
    failure_reason=conditionMessage(ans)
  )
  detail <- NULL
} else {
  row <- as.data.table(model_d_temporal_onestep_summary(ans))
  row[,`:=`(code=code,modality=modality)]
  detail <- ans
}

# Attach the historical saved Model-D result only as a comparison diagnostic.
old_summary <- file.path(outdir,'summary.tsv')
if(file.exists(old_summary)) {
  z <- fread(old_summary)
  if(nrow(z)) {
    row[,saved_modelD_r:=as.numeric(z$D_normalized_component_covariance[1])]
    row[,n_incident_0to10:=as.numeric(z$n_incident_0to10[1])]
    row[,saved_modelD_min_eig_component:=as.numeric(z$min_eig_component[1])]
    row[,saved_modelD_nll:=as.numeric(z$nll[1])]
  }
}
# Attach v8 result if present; it is NOT required by the one-step estimator.
v8_file <- file.path(outdir,'temporal_inference.tsv')
if(file.exists(v8_file)) {
  z <- tryCatch(fread(v8_file),error=function(e)NULL)
  if(!is.null(z) && nrow(z) && 'r_temporal'%in%names(z)) {
    row[,v8_r:=as.numeric(z$r_temporal[1])]
    row[,v8_point_ok:=as.logical(z$r_point_estimate_ok[1])]
  }
}

fwrite(row,file.path(outdir,'temporal_r_onestep.tsv'),sep='\t')
if(!is.null(detail)) saveRDS(detail,file.path(outdir,'temporal_r_onestep.rds'),compress=FALSE)
message('One-step temporal r written: ',modality,' ',code,
        '; ok=',row$r_point_estimate_ok[1],
        '; base=',format(row$r_base_psd[1],digits=5),
        '; one-step=',format(row$r_onestep[1],digits=5),
        '; SE=',format(row$r_se[1],digits=4),
        '; method=',if('information_method'%in%names(row))row$information_method[1] else 'NA')
if(!isTRUE(row$r_point_estimate_ok[1])) warning('One-step temporal r unavailable: ',row$failure_reason[1],call.=FALSE)
