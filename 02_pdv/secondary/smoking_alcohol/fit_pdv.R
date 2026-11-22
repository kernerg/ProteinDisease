#!/usr/bin/env Rscript
# Fit three covariate-omission sensitivities for one disease.
# Keep the cohort, proteins, target-medication selection and REML engine fixed.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=2L)stop('Usage: fit_pdv.R settings.R ICD10')
script <- sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
source(file.path(dirname(normalizePath(script)),'helpers.R'))
settings <- read_settings(args[1]);load_backend(settings)
disease_code <- args[2]
stopifnot(file.exists(file.path(settings$output_directory,'COVARIATE_CONTRIBUTIONS_COMPLETE')))
a <- readRDS(settings$analysis_bundle)
stopifnot(disease_code %in% a$codes)
members <- fread(settings$medication_members,data.table=FALSE)
design <- expanded_design(a,members,disease_code)
C <- design$C;raw <- a$Y[[disease_code]]
groups <- exposure_groups(C)
reference <- primary_point(settings,disease_code)
Y <- cbind(D0_10=raw[,3]-raw[,1],C0=raw[,1])
stopifnot(sum(Y[,1])==reference$n_incident)
output <- file.path(settings$output_directory,'pdv_fits')
dir.create(output,showWarnings=FALSE)
paths <- setNames(file.path(output,paste0(disease_code,'_without_',names(groups),'.tsv')),names(groups))
if(all(file.exists(paths)))quit(save='no')

# 1. Reuse the same standardized, unresidualized protein matrix and full-panel
# denominator. Different covariate projections require different geometries.
proteins <- readRDS(a$d$files$canonical_X)
F <- proteins[a$d$canonical_row_index,,drop=FALSE]/sqrt(a$d$full_kernel_denominator)
rm(proteins);gc()
linear <- readRDS(file.path(settings$output_directory,'threshold_fits',paste0(disease_code,'.rds')))$linear
for (group in names(groups)) {
  if(file.exists(paths[[group]]))next
  reduced <- C[,setdiff(colnames(C),groups[[group]]),drop=FALSE]
  stopifnot(all(c('AGE','AGE2')%in%colnames(reduced)),qr(reduced)$rank==ncol(reduced))
  # 2. Refit liability calibration for precisely this covariate design.
  calibration <- fit_age_quadratic_threshold(raw,reduced,design$age_center,linear)
  factor <- subset(interval_factors(raw,calibration$b),interval=='full')$factor
  # 3. Project both proteins and observed phenotypes on the reduced covariates
  # and use the same primary bivariate optimizer/retry procedure.
  geom <- geometry(F,reduced)
  fit <- fit_one(geom,Y,factor,geom$ne)
  result <- data.table(code=disease_code,omitted_group=group,N=nrow(raw),n_incident=sum(Y[,1]),
    primary_PDV=reference$PDV,PDV=fit$H,change_if_omitted=fit$H-reference$PDV,
    full_factor=factor,n_covariates=ncol(reduced),fit_ok=fit$fit$fit_ok,nll=fit$fit$nll,
    omitted_columns=paste(groups[[group]],collapse=';'))
  temporary <- paste0(paths[[group]],'.tmp');fwrite(result,temporary,sep='\t')
  stopifnot(file.rename(temporary,paths[[group]]))
  saveRDS(list(fit=fit$fit,covariates=colnames(reduced),factor=factor),sub('[.]tsv$','.rds',paths[[group]]))
  rm(geom,fit,calibration);gc()
  message('PDV complete: ',disease_code,' without ',group)
}
