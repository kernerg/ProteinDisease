# Shared setup and definitions for smoking/alcohol attribution analyses.
suppressPackageStartupMessages(library(data.table))
read_settings <- function(path) {
  environment <- new.env(parent=baseenv())
  sys.source(normalizePath(path),environment)
  settings <- environment$settings
  required <- c('analysis_bundle','primary_fit_directory','medication_members',
                'backend_script','design_script','calibration_script','output_directory','matched_diseases')
  stopifnot(is.list(settings),all(required %in% names(settings)))
  for (name in setdiff(required,c('output_directory','primary_fit_directory'))) {
    if (!file.exists(settings[[name]])) stop('Missing ',name,': ',settings[[name]])
  }
  dir.create(settings$output_directory,recursive=TRUE,showWarnings=FALSE)
  settings
}
load_backend <- function(settings) {
  # Reuse the scientific implementations used by the primary PDV analysis.
  for (name in c('backend_script','design_script','calibration_script')) {
    source(settings[[name]],local=.GlobalEnv)
  }
}
input_hashes <- function(settings) {
  paths <- unlist(settings[c('analysis_bundle','medication_members','backend_script','design_script','calibration_script')])
  tools::md5sum(paths)
}
exposure_groups <- function(covariates) {
  smoking <- grep('^SMOKING_STATUS',colnames(covariates),value=TRUE)
  alcohol <- grep('^ALCOHOL_DRINKER_STATUS',colnames(covariates),value=TRUE)
  if(!length(smoking)||!length(alcohol))stop('Smoking/alcohol terms missing from primary design')
  list(smoking=smoking,alcohol=alcohol,smoking_and_alcohol=c(smoking,alcohol))
}
primary_point <- function(settings,code) {
  point <- fread(file.path(settings$primary_fit_directory,paste0(code,'_00.tsv')))
  stopifnot(nrow(point)==1L,point$code==code,point$replicate==0L,is.finite(point$PDV),is.finite(point$full_factor))
  point
}
index_shares <- function(thresholds,covariates,groups) {
  # The fitted threshold is T minus the fixed-effect index. Its negative
  # differs from the index only by a constant, so all variances agree.
  # The same FULL-model total variance 1+Var(index) is used for every group.
  stopifnot(ncol(thresholds)==3L,nrow(thresholds)==nrow(covariates),qr(covariates)$rank==ncol(covariates))
  rows <- list()
  for (time in seq_len(ncol(thresholds))) {
    index <- -thresholds[,time]
    coefficients <- qr.coef(qr(covariates),index)
    stopifnot(all(is.finite(coefficients)),max(abs(index-drop(covariates%*%coefficients)))<1e-7)
    variance <- mean((index-mean(index))^2)
    denominator <- 1+variance
    for (group in names(groups)) {
      selected <- groups[[group]]
      other <- covariates[,setdiff(colnames(covariates),selected),drop=FALSE]
      # Project the full fitted index on the other covariates. The residual
      # is the group-associated part linearly distinct from those covariates.
      unique_index <- qr.resid(qr(other),index)
      unique_variance <- mean((unique_index-mean(unique_index))^2)
      score <- drop(covariates[,selected,drop=FALSE]%*%coefficients[selected])
      score_variance <- mean((score-mean(score))^2)
      stopifnot(unique_variance <= variance+1e-8)
      rows[[length(rows)+1L]] <- data.table(
        group=group,year=c(0L,5L,10L)[time],full_CPDV=variance/denominator,
        unique_CPDV=unique_variance/denominator,
        group_score_share=score_variance/denominator,
        full_index_variance=variance,unique_index_variance=unique_variance,
        covariate_columns=paste(selected,collapse=';')
      )
    }
  }
  rbindlist(rows)
}
