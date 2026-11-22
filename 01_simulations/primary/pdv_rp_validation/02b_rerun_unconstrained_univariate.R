#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=4L) {
  stop("Usage: Rscript 02b_rerun_unconstrained_univariate.R config.R DESIGN TASK_ID RERUN_MANIFEST")
}
config_file <- normalizePath(args[1])
design <- tolower(args[2])
task_id <- as.integer(args[3])
manifest_file <- normalizePath(args[4])

this_file <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])
here <- dirname(normalizePath(this_file))
package_root <- normalizePath(file.path(here, "..", "..", "..", "shared", "legacy"))
source(file.path(here, "..", "..", "shared", "simulation_helpers.R"))
cfg <- sim_read_config(config_file)

scenario_file <- file.path(sim_manifest_dir(cfg,design),"scenario_manifest.tsv")
if (!file.exists(manifest_file) || !file.exists(scenario_file)) stop("Missing simulation manifest(s)")
rm <- fread(manifest_file)
sc <- fread(scenario_file)
if (!is.finite(task_id) || task_id<1L || task_id>nrow(rm)) stop("Invalid task_id")
r <- rm[task_id]
s <- sc[scenario_id==r$scenario_id]
if (nrow(s)!=1L) stop("Could not resolve scenario ",r$scenario_id)
if (!identical(as.character(s$family),"pdv_age_linear")) {
  stop("Targeted univariate rerun accepts only pdv_age_linear scenarios; got ",s$family)
}

geom_file <- sim_geometry_file(cfg,r$geometry_id)
if (!file.exists(geom_file)) stop("Missing geometry: ",geom_file)
geom <- readRDS(geom_file)

# Reuse the exact liability calibration used by the production simulation.
source(file.path(package_root,"workflow", "legacy", "fresh_build","01_simulation_functions.R"))
source(file.path(package_root,"workflow", "legacy", "fresh_build","liability_scales.R"))

univ_maxit <- as.integer(cfg$SIMULATION_PDV_RP_UNIVARIATE_MAXIT %||% 800L)
seed <- as.integer(r$seed)
set.seed(seed)

outdir <- file.path(sim_result_dir(cfg,design),s$scenario_id)
outfile <- file.path(outdir,sprintf("rep_%05d.tsv",as.integer(r$replicate_id)))
if (!file.exists(outfile)) {
  stop("Existing replicate result is required for targeted rerun: ",outfile,
       "\nRun the original simulation first, or use 70_simulations_submit for a fresh full replicate.")
}

# -----------------------------------------------------------------------------
# Regenerate only the deterministic PDV phenotype for this scenario/replicate.
# No cumulative Model-D or rP fit is repeated.
# -----------------------------------------------------------------------------
thetaP <- as.numeric(s$pdv_true)
thetaE <- 1-thetaP
if (s$architecture=="kernel_dense") {
  G <- sim_kernel_random_effect(geom,thetaP,seed+101L)
} else if (s$architecture=="sparse_beta") {
  G <- sim_sparse_score(geom,thetaP,as.integer(s$n_causal),seed+101L)$score
} else stop("Unknown PDV architecture: ",s$architecture)
E <- as.numeric(sim_residual_random_effect(geom,matrix(thetaE,1,1),seed+211L))
Rlatent <- G+E
tr <- sim_age_linear_traits(Rlatent,geom$age,as.numeric(s$gamma),as.numeric(s$K0))
dt <- data.table(C0=tr$C0,C5=tr$C5,C10=tr$C10,AGE=geom$age)
age_fit <- fit_age_linear_temporal_model(dt$C0,dt$C5,dt$C10,dt$AGE)
scale_fit <- age_fit
scale_source <- "estimated_age_linear"
scales <- make_scales_v5(dt,scale_fit)$table
sc10_try <- tryCatch(sim_scale_row(scales,"0-10 years","age_linear"),error=function(e)e)
if (inherits(sc10_try,"error") && identical(design,"smoke")) {
  scale_fit <- list(gamma=as.numeric(s$gamma),T=as.numeric(tr$T),convergence=0L)
  scale_source <- "oracle_generating_age_model_smoke_only"
  scales <- make_scales_v5(dt,scale_fit)$table
  sc10 <- sim_scale_row(scales,"0-10 years","age_linear")
} else if (inherits(sc10_try,"error")) {
  stop("Estimated age-linear liability calibration failed during targeted rerun. scenario=",
       s$scenario_id," replicate=",r$replicate_id,". ",conditionMessage(sc10_try))
} else sc10 <- sc10_try
scale10 <- as.numeric(sc10$scale)
y10 <- tr$C10-tr$C0
eligible <- tr$C0==0L

dg <- sim_selection_diagnostics(G,E,eligible)
common_extra <- as.list(dg[1])
common_extra <- c(common_extra,list(
  realized_pdv_full=var(G)/var(G+E),realized_var_G=var(G),realized_var_E=var(E),
  n_prevalent=sum(tr$C0),n_incident_0to5=sum(tr$C5-tr$C0),n_incident_5to10=sum(tr$C10-tr$C5),
  n_incident_0to10=sum(y10),gamma_hat=age_fit$gamma,threshold_hat=age_fit$T,
  liability_scale_0to10=scale10,age_fit_convergence=age_fit$convergence,
  liability_scale_source=scale_source,liability_scale_gamma=scale_fit$gamma,
  liability_scale_threshold=scale_fit$T,
  univariate_refit_version="unconstrained_20261001"
))

rows <- list()
add_row <- function(estimator,estimand,true_value,estimate=NA_real_,fit_ok=FALSE,status="not_run",extra=list()) {
  z <- data.table(
    design=design,scenario_id=s$scenario_id,family=s$family,geometry_id=s$geometry_id,
    replicate_id=as.integer(r$replicate_id),seed=seed,
    primary_validation=as.logical(s$primary_validation),architecture=as.character(s$architecture),
    estimator=estimator,estimand=estimand,true_value=as.numeric(true_value),estimate=as.numeric(estimate),
    bias=as.numeric(estimate)-as.numeric(true_value),squared_error=(as.numeric(estimate)-as.numeric(true_value))^2,
    fit_ok=as.logical(fit_ok),status=as.character(status),
    pdv_true=as.numeric(s$pdv_true),pdv_early=as.numeric(s$pdv_early),pdv_late=as.numeric(s$pdv_late),
    rp_true=as.numeric(s$rp_true),K0=as.numeric(s$K0),gamma=as.numeric(s$gamma),residual_r=as.numeric(s$residual_r),
    N=geom$N,P=geom$P,kernel_rank=geom$rank
  )
  for (nm in names(extra)) z[,(nm):=extra[[nm]]]
  rows[[length(rows)+1L]] <<- z
}

fit_extra <- function(f,scale=1,n_risk=NA_integer_,n_cases=NA_integer_,sample_fraction=NA_real_) {
  c(common_extra,list(
    univariate_kernel_trace=f$kernel_trace,
    univariate_constraint="unconstrained_total_covariance_pd",
    univariate_Vg=f$Vg,
    univariate_Ve=f$Ve,
    univariate_min_total_spectral_variance=f$min_total_spectral_variance,
    univariate_nll_gain_vs_psd=f$nll_gain_vs_psd,
    constrained_univariate_h2_obs_trace=f$constrained_h2_obs_trace,
    constrained_univariate_PDV=scale*f$constrained_h2_obs_trace,
    univariate_coefficient_pdv=scale*f$h2_obs_coefficient,
    n_risk=n_risk,n_risk_cases=n_cases,riskset_sample_fraction=sample_fraction
  ))
}

fulat <- tryCatch(sim_fit_univariate_full_unconstrained(Rlatent,geom,maxit=univ_maxit),error=function(e)e)
if (!inherits(fulat,"error")) {
  add_row("univariate_full_population_latent_oracle","latent_PDV",thetaP,fulat$h2_obs_trace,
          fulat$convergence==0L,"diagnostic_only",fit_extra(fulat))
} else add_row("univariate_full_population_latent_oracle","latent_PDV",thetaP,NA_real_,FALSE,conditionMessage(fulat),common_extra)

rulat <- tryCatch(sim_fit_univariate_selected_unconstrained(Rlatent,eligible,geom,maxit=univ_maxit),error=function(e)e)
if (!inherits(rulat,"error")) {
  add_row("univariate_prevalent_excluded_latent","latent_PDV",thetaP,rulat$h2_obs_trace,
          rulat$convergence==0L,"diagnostic_only",
          fit_extra(rulat,1,rulat$n_analyzed,NA_integer_,NA_real_))
} else add_row("univariate_prevalent_excluded_latent","latent_PDV",thetaP,NA_real_,FALSE,conditionMessage(rulat),common_extra)

fu <- tryCatch(sim_fit_univariate_full_unconstrained(y10,geom,maxit=univ_maxit),error=function(e)e)
if (!inherits(fu,"error")) {
  add_row("univariate_full_population_oracle","PDV_0to10",thetaP,scale10*fu$h2_obs_trace,
          fu$convergence==0L,"ok",fit_extra(fu,scale10))
} else add_row("univariate_full_population_oracle","PDV_0to10",thetaP,NA_real_,FALSE,conditionMessage(fu),common_extra)

ru <- tryCatch(sim_fit_univariate_selected_unconstrained(y10,eligible,geom,maxit=univ_maxit),error=function(e)e)
if (!inherits(ru,"error")) {
  add_row("univariate_prevalent_excluded","PDV_0to10",thetaP,scale10*ru$h2_obs_trace,
          ru$convergence==0L,"ok",
          fit_extra(ru,scale10,ru$n_analyzed,ru$n_cases,ru$sample_fraction))
} else add_row("univariate_prevalent_excluded","PDV_0to10",thetaP,NA_real_,FALSE,conditionMessage(ru),common_extra)

new_rows <- rbindlist(rows,fill=TRUE)

# -----------------------------------------------------------------------------
# Replace only the four univariate rows in the existing replicate result.
# Preserve the pre-patch constrained rows once, under explicit legacy names, so
# the boundary effect remains auditable but is not used by the primary figure.
# -----------------------------------------------------------------------------
old <- fread(outfile)
target <- c(
  "univariate_full_population_latent_oracle",
  "univariate_prevalent_excluded_latent",
  "univariate_full_population_oracle",
  "univariate_prevalent_excluded"
)
legacy_names <- paste0(target,"_constrained_legacy")

has_constraint_col <- "univariate_constraint" %in% names(old)
old_target <- old[estimator %in% target]
old_was_legacy <- if (!has_constraint_col) rep(TRUE,nrow(old_target)) else {
  is.na(old_target$univariate_constraint) | !nzchar(as.character(old_target$univariate_constraint))
}
legacy <- old_target[old_was_legacy]
if (nrow(legacy)) {
  legacy[,estimator:=paste0(estimator,"_constrained_legacy")]
  legacy[,status:="diagnostic_legacy_constrained"]
}

# Keep any previously stored legacy rows, remove current target rows, then append
# freshly computed unconstrained rows.
keep <- old[!estimator %in% target]
if (nrow(legacy)) {
  # Avoid duplicate legacy rows if a partial rerun already created them.
  keep <- keep[!estimator %in% legacy$estimator]
}
out <- rbindlist(list(keep,legacy,new_rows),fill=TRUE,use.names=TRUE)
setorder(out,estimator,estimand)

tmp <- tempfile(pattern="rep_unconstrained_",tmpdir=outdir,fileext=".tsv")
fwrite(out,tmp,sep="\t")
if (!file.rename(tmp,outfile)) {
  unlink(tmp)
  stop("Atomic replacement failed for ",outfile)
}

rdsfile <- sub("\\.tsv$",".rds",outfile)
if (file.exists(rdsfile)) {
  obj <- tryCatch(readRDS(rdsfile),error=function(e)NULL)
  if (is.list(obj)) {
    obj$results <- out
    obj$univariate_refit_version <- "unconstrained_20261001"
    saveRDS(obj,rdsfile,compress=FALSE)
  }
}

message("Unconstrained univariate rerun complete: ",s$scenario_id,
        " replicate ",r$replicate_id," -> ",outfile)
