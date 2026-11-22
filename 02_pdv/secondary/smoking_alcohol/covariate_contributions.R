#!/usr/bin/env Rscript
# Quantify smoking/alcohol shares in the existing covariate-only liability model.
# No protein variance-component model is refitted in this stage.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=1L)stop('Usage: covariate_contributions.R settings.R')
script <- sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
source(file.path(dirname(normalizePath(script)),'helpers.R'))
settings <- read_settings(args[1]);load_backend(settings)
a <- readRDS(settings$analysis_bundle)
members <- fread(settings$medication_members,data.table=FALSE)
stopifnot(length(a$codes)==125L,!anyDuplicated(a$codes))
for (folder in c('covariate_contributions','threshold_fits'))dir.create(file.path(settings$output_directory,folder),showWarnings=FALSE)
hashes <- input_hashes(settings)
all <- list()
for (disease_code in a$codes) {
  # 1. Reconstruct precisely the primary disease-specific covariates.
  design <- expanded_design(a,members,disease_code)
  C <- design$C;raw <- a$Y[[disease_code]]
  groups <- exposure_groups(C)
  reference <- primary_point(settings,disease_code)
  stopifnot(reference$n_incident==sum(raw[,3]-raw[,1]))
  cache <- file.path(settings$output_directory,'threshold_fits',paste0(disease_code,'.rds'))
  if(file.exists(cache)) {
    saved <- readRDS(cache)
    stopifnot(identical(saved$input_hashes,hashes),identical(saved$columns,colnames(C)))
  } else {
    # 2. Recover the fitted individual threshold distances, which were not
    # retained in the earlier aggregate CPDV output. Check against primary
    # calibration before calculating any exposure-specific quantity.
    linear <- fit_age_linear_temporal_model(raw[,1],raw[,2],raw[,3],C[,'AGE'])
    fit <- fit_age_quadratic_threshold(raw,C,design$age_center,linear)
    saved <- list(b=fit$b,linear=linear,columns=colnames(C),input_hashes=hashes)
    temporary <- paste0(cache,'.tmp');saveRDS(saved,temporary,compress=FALSE)
    stopifnot(file.rename(temporary,cache))
  }
  factor <- subset(interval_factors(raw,saved$b),interval=='full')$factor
  # Optimizer/BLAS rounding can move a large conversion factor slightly.
  # Check both relative agreement AND its impact on the reported PDV, rather
  # than demanding near-byte identity of a nuisance multiplier. The old
  # disease-specific CPDV is independently checked at all three timepoints.
  # Absolute PDV/CPDV tolerances are 0.001 percentage points, well below
  # the reporting precision; these are optimizer-replay checks, not SEs.
  relative_error <- factor/reference$full_factor-1
  pdv_scale_error <- abs(reference$PDV*relative_error)
  calibration_control <- data.table(code=disease_code,recomputed_factor=factor,
    saved_factor=reference$full_factor,relative_error=relative_error,
    implied_PDV_difference=pdv_scale_error,
    passed=abs(relative_error)<1e-4 & pdv_scale_error<1e-5)
  dir.create(file.path(settings$output_directory,'calibration_controls'),showWarnings=FALSE)
  fwrite(calibration_control,file.path(settings$output_directory,'calibration_controls',paste0(disease_code,'.tsv')),sep='\t')
  # 3. Report all members of a categorical term jointly, with a common
  # full-model denominator. Individual shares need not add up to CPDV.
  table <- index_shares(saved$b,C,groups)
  table[,`:=`(code=disease_code,N=nrow(raw),n_incident=reference$n_incident,
              primary_PDV=reference$PDV,full_factor=factor)]
  fwrite(table,file.path(settings$output_directory,'covariate_contributions',paste0(disease_code,'.tsv')),sep='\t')
  all[[disease_code]] <- table
  message('Threshold attribution complete: ',disease_code)
}
fwrite(rbindlist(all),file.path(settings$output_directory,'covariate_contributions.tsv'),sep='\t')
# The exposure attribution is a new estimand. Its internal checks above and
# primary-calibration checks below are required; an earlier CPDV summary is
# not a prerequisite for this analysis.
controls <- rbindlist(lapply(file.path(settings$output_directory,'calibration_controls',paste0(a$codes,'.tsv')),fread))
stopifnot(nrow(controls)==125L,all(controls$passed))
fwrite(controls,file.path(settings$output_directory,'calibration_reproduction.tsv'),sep='\t')
writeLines('125 primary calibrations reproduced; smoking/alcohol attribution complete',file.path(settings$output_directory,'COVARIATE_CONTRIBUTIONS_COMPLETE'))
