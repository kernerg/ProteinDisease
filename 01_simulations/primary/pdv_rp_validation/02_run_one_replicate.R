#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args)<3L || length(args)>4L) stop("Usage: Rscript 02_run_one_replicate.R config.R DESIGN TASK_ID [REPLICATE_MANIFEST]")
config_file <- normalizePath(args[1]); design <- tolower(args[2]); task_id <- as.integer(args[3])
this_file <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1]); here <- dirname(normalizePath(this_file))
package_root <- normalizePath(file.path(here, "..", "..", "..", "shared", "legacy"))
source(file.path(here, "..", "..", "shared", "simulation_helpers.R"))
cfg <- sim_read_config(config_file)
manifest_file <- if(length(args)==4L) normalizePath(args[4]) else file.path(sim_manifest_dir(cfg,design),"replicate_manifest.tsv")
scenario_file <- file.path(sim_manifest_dir(cfg,design),"scenario_manifest.tsv")
if (!file.exists(manifest_file) || !file.exists(scenario_file)) stop("Missing simulation manifest(s)")
rm <- fread(manifest_file); sc <- fread(scenario_file)
if (!is.finite(task_id) || task_id<1L || task_id>nrow(rm)) stop("Invalid task_id")
r <- rm[task_id]
s <- sc[scenario_id==r$scenario_id]
if (nrow(s)!=1L) stop("Could not resolve scenario ",r$scenario_id)
geom_file <- sim_geometry_file(cfg,r$geometry_id)
if (!file.exists(geom_file)) stop("Missing geometry: ",geom_file)
geom <- readRDS(geom_file)

source(file.path(package_root,"core", "model","lowrank_multivariate_reml.R"))
source(file.path(package_root,"core", "model","liability_scale.R"))
source(file.path(package_root,"core", "model","unbounded_lowrank_reml.R"))
source(file.path(package_root,"core", "model","unbounded_univariate_lowrank_reml.R"))
source(file.path(package_root,"core", "model","trivariate_unbounded_temporal_inference.R"))
source(file.path(package_root,"core", "model","trivariate_unbounded_temporal_onestep.R"))
source(file.path(package_root,"core", "model","trivariate_unbounded_cross_interval_correlation.R"))
# Reuse the exact age-model fitting and liability-scale construction used by the package.
source(file.path(package_root,"workflow", "legacy", "fresh_build","01_simulation_functions.R"))
source(file.path(package_root,"workflow", "legacy", "fresh_build","liability_scales.R"))

maxit <- as.integer(cfg$SIMULATION_PDV_RP_MAXIT %||% 1800L)
rp_maxit <- as.integer(cfg$SIMULATION_PDV_RP_RP_MAXIT %||% 1500L)
univ_maxit <- as.integer(cfg$SIMULATION_PDV_RP_UNIVARIATE_MAXIT %||% 800L)
seed <- as.integer(r$seed); set.seed(seed)
outdir <- file.path(sim_result_dir(cfg,design),s$scenario_id)
dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
outfile <- file.path(outdir,sprintf("rep_%05d.tsv",as.integer(r$replicate_id)))
if (file.exists(outfile)) { message("Result exists; reusing: ",outfile); quit(save="no",status=0L) }

rows <- list()
add_row <- function(estimator,estimand,true_value,estimate=NA_real_,fit_ok=FALSE,status="not_run",extra=list()) {
  z <- data.table(
    design=design,scenario_id=s$scenario_id,family=s$family,geometry_id=s$geometry_id,
    replicate_id=as.integer(r$replicate_id),seed=seed,
    primary_validation=as.logical(s$primary_validation),architecture=as.character(s$architecture),
    estimator=estimator,estimand=estimand,true_value=as.numeric(true_value),estimate=as.numeric(estimate),
    bias=as.numeric(estimate)-as.numeric(true_value),squared_error=(as.numeric(estimate)-as.numeric(true_value))^2,
    fit_ok=as.logical(fit_ok),status=as.character(status),
    se=NA_real_,se_observed=NA_real_,se_method=NA_character_,se_status=NA_character_,
    pdv_true=as.numeric(s$pdv_true),pdv_early=as.numeric(s$pdv_early),pdv_late=as.numeric(s$pdv_late),
    rp_true=as.numeric(s$rp_true),K0=as.numeric(s$K0),gamma=as.numeric(s$gamma),residual_r=as.numeric(s$residual_r),
    N=geom$N,P=geom$P,kernel_rank=geom$rank
  )
  for (nm in names(extra)) z[,(nm):=extra[[nm]]]
  rows[[length(rows)+1L]] <<- z
}

safe_psd_fit <- function(input) tryCatch(fit_multivariate_lowrank_reml(input,maxit=maxit),error=function(e)e)

if (s$family=="pdv_age_linear") {
  thetaP <- as.numeric(s$pdv_true); thetaE <- 1-thetaP
  if (s$architecture=="kernel_dense") {
    G <- sim_kernel_random_effect(geom,thetaP,seed+101L)
  } else if (s$architecture=="sparse_beta") {
    G <- sim_sparse_score(geom,thetaP,as.integer(s$n_causal),seed+101L)$score
  } else stop("Unknown PDV architecture")
  E <- as.numeric(sim_residual_random_effect(geom,matrix(thetaE,1,1),seed+211L))
  Rlatent <- G+E
  tr <- sim_age_linear_traits(Rlatent,geom$age,as.numeric(s$gamma),as.numeric(s$K0))
  dt <- data.table(C0=tr$C0,C5=tr$C5,C10=tr$C10,AGE=geom$age)
  age_fit <- fit_age_linear_temporal_model(dt$C0,dt$C5,dt$C10,dt$AGE)
  scale_fit <- age_fit
  scale_source <- "estimated_age_linear"
  scales <- make_scales_v5(dt,scale_fit)$table
  sc10_try <- tryCatch(sim_scale_row(scales,"0-10 years","age_linear"),error=function(e)e)

  # The smoke test is a plumbing test, not a scientific simulation. At N=1,200
  # the two-parameter age calibration can occasionally return a non-zero optim
  # convergence code even when the generated interval counts are perfectly usable.
  # Do not let that prevent testing the REML/rP stack. For smoke only, fall back to
  # the KNOWN generating gamma and threshold. Pilot/full simulations never use this
  # fallback: an invalid estimated liability scale remains a hard failure there.
  if (inherits(sc10_try,"error") && identical(design,"smoke")) {
    message("Smoke-only liability calibration fallback: ",conditionMessage(sc10_try))
    scale_fit <- list(gamma=as.numeric(s$gamma),T=as.numeric(tr$T),convergence=0L)
    scale_source <- "oracle_generating_age_model_smoke_only"
    scales <- make_scales_v5(dt,scale_fit)$table
    sc10 <- sim_scale_row(scales,"0-10 years","age_linear")
  } else if (inherits(sc10_try,"error")) {
    stop("Estimated age-linear liability calibration failed in a scientific simulation. ",
         "scenario=",s$scenario_id," replicate=",r$replicate_id,
         " age_fit_convergence=",age_fit$convergence," gamma_hat=",signif(age_fit$gamma,6),
         " T_hat=",signif(age_fit$T,6),". ",conditionMessage(sc10_try))
  } else {
    sc10 <- sc10_try
  }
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
    liability_scale_threshold=scale_fit$T
  ))

  # Canonical bivariate unbounded low-rank REML: (C0,C10) -> (D0_10=C10-C0,C0).
  inpCb <- sim_make_model_input(geom,cbind(C0=tr$C0,C10=tr$C10),c("C0","C10"),scales,paste0(s$scenario_id,"_B"))
  fitB <- tryCatch(fit_bivariate_unbounded_lowrank_reml(inpCb,reference_fit=NULL,maxit=maxit),error=function(e)e)
  est_b <- NA_real_
  if (!inherits(fitB,"error")) {
    est_b <- sim_component_pdv(fitB$fit,fitB$input_interval,c(1,0),scale10)$pdv_liability
    sefit <- paper_spectral_pdv_inference(fitB$fit$Sigma_P,fitB$fit$Sigma_E,fitB$input_interval$lambda,fitB$input_interval$n_perp,c(1,0),scale10)
    add_row("bivariate_unbounded_lowrank_REML_C0_C10minusC0","PDV_0to10",thetaP,est_b,isTRUE(fitB$fit$fit_ok),"ok",c(common_extra,sefit[c("se","se_observed","se_method","se_status")]))
  } else add_row("bivariate_unbounded_lowrank_REML_C0_C10minusC0","PDV_0to10",thetaP,NA_real_,FALSE,conditionMessage(fitB),common_extra)

  # Canonical trivariate unbounded low-rank REML: (C0,C5,C10) -> (D0_5,D5_10,C0).
  inpCt <- sim_make_model_input(geom,cbind(C0=tr$C0,C5=tr$C5,C10=tr$C10),c("C0","C5","C10"),scales,paste0(s$scenario_id,"_T"))
  fitT <- tryCatch(fit_trivariate_unbounded_lowrank_reml(inpCt,reference_fit=NULL,maxit=maxit),error=function(e)e)
  est_t <- NA_real_
  if (!inherits(fitT,"error")) {
    est_t <- sim_component_pdv(fitT$fit,fitT$input_interval,c(1,1,0),scale10)$pdv_liability
    sefit <- paper_spectral_pdv_inference(fitT$fit$Sigma_P,fitT$fit$Sigma_E,fitT$input_interval$lambda,fitT$input_interval$n_perp,c(1,1,0),scale10)
    add_row("trivariate_unbounded_lowrank_REML_C0_C5minusC0_C10minusC5","PDV_0to10",thetaP,est_t,isTRUE(fitT$fit$fit_ok),"ok",c(common_extra,sefit[c("se","se_observed","se_method","se_status")]))
  } else add_row("trivariate_unbounded_lowrank_REML_C0_C5minusC0_C10minusC5","PDV_0to10",thetaP,NA_real_,FALSE,conditionMessage(fitT),common_extra)

  if (is.finite(est_b) && is.finite(est_t))
    add_row("bivariate_minus_trivariate_unbounded_lowrank_REML","PDV_0to10_difference",0,est_b-est_t,TRUE,"ok",common_extra)
  else add_row("bivariate_minus_trivariate_unbounded_lowrank_REML","PDV_0to10_difference",0,NA_real_,FALSE,"missing paired fit",common_extra)

  # Latent-liability oracle diagnostics isolate the selection mechanism from
  # binary thresholding and observed-to-liability conversion.
  fulat <- tryCatch(sim_fit_univariate_full_unconstrained(Rlatent,geom,maxit=univ_maxit),error=function(e)e)
  if (!inherits(fulat,"error")) {
    add_row("univariate_full_population_latent_oracle","latent_PDV",thetaP,fulat$h2_obs_trace,fulat$convergence==0L,"diagnostic_only",
            c(common_extra,list(univariate_kernel_trace=fulat$kernel_trace,
                                univariate_constraint="unconstrained_total_covariance_pd",
                                univariate_Vg=fulat$Vg,univariate_Ve=fulat$Ve,
                                univariate_min_total_spectral_variance=fulat$min_total_spectral_variance,
                                univariate_nll_gain_vs_psd=fulat$nll_gain_vs_psd,
                                constrained_univariate_h2_obs_trace=fulat$constrained_h2_obs_trace)))
  } else add_row("univariate_full_population_latent_oracle","latent_PDV",thetaP,NA_real_,FALSE,conditionMessage(fulat),common_extra)

  rulat <- tryCatch(sim_fit_univariate_selected_unconstrained(Rlatent,eligible,geom,maxit=univ_maxit),error=function(e)e)
  if (!inherits(rulat,"error")) {
    add_row("univariate_prevalent_excluded_latent","latent_PDV",thetaP,rulat$h2_obs_trace,rulat$convergence==0L,"diagnostic_only",
            c(common_extra,list(univariate_kernel_trace=rulat$kernel_trace,n_risk=rulat$n_analyzed,
                                univariate_constraint="unconstrained_total_covariance_pd",
                                univariate_Vg=rulat$Vg,univariate_Ve=rulat$Ve,
                                univariate_min_total_spectral_variance=rulat$min_total_spectral_variance,
                                univariate_nll_gain_vs_psd=rulat$nll_gain_vs_psd,
                                constrained_univariate_h2_obs_trace=rulat$constrained_h2_obs_trace)))
  } else add_row("univariate_prevalent_excluded_latent","latent_PDV",thetaP,NA_real_,FALSE,conditionMessage(rulat),common_extra)

  # Full-population univariate interval model is an oracle diagnostic only.
  fu <- tryCatch(sim_fit_univariate_full_unconstrained(y10,geom,maxit=univ_maxit),error=function(e)e)
  if (!inherits(fu,"error")) {
    add_row("univariate_full_population_oracle","PDV_0to10",thetaP,scale10*fu$h2_obs_trace,fu$convergence==0L,"ok",
            c(common_extra,list(se=scale10*fu$se_h2_observed_trace,se_observed=fu$se_h2_observed_trace,se_method=fu$se_method,se_status=fu$se_status,univariate_kernel_trace=fu$kernel_trace,univariate_coefficient_pdv=scale10*fu$h2_obs_coefficient,
                                univariate_constraint="unconstrained_total_covariance_pd",
                                univariate_Vg=fu$Vg,univariate_Ve=fu$Ve,
                                univariate_min_total_spectral_variance=fu$min_total_spectral_variance,
                                univariate_nll_gain_vs_psd=fu$nll_gain_vs_psd,
                                constrained_univariate_PDV=scale10*fu$constrained_h2_obs_trace)))
  } else add_row("univariate_full_population_oracle","PDV_0to10",thetaP,NA_real_,FALSE,conditionMessage(fu),common_extra)

  # Risk-set construction: exclude prevalent cases and fit direct incidence, but use
  # the same unbounded scalar variance-component treatment as the canonical estimator so that
  # the comparison isolates conditioning on C0=0 rather than a non-negative
  # component boundary. Apply the SAME full-cohort age-linear multiplier as the
  # real-data direct-incidence sensitivity analysis.
  ru <- tryCatch(sim_fit_univariate_selected_unconstrained(y10,eligible,geom,maxit=univ_maxit),error=function(e)e)
  if (!inherits(ru,"error")) {
    add_row("univariate_prevalent_excluded","PDV_0to10",thetaP,scale10*ru$h2_obs_trace,ru$convergence==0L,"ok",
            c(common_extra,list(se=scale10*ru$se_h2_observed_trace,se_observed=ru$se_h2_observed_trace,se_method=ru$se_method,se_status=ru$se_status,univariate_kernel_trace=ru$kernel_trace,univariate_coefficient_pdv=scale10*ru$h2_obs_coefficient,
                                n_risk=ru$n_analyzed,n_risk_cases=ru$n_cases,riskset_sample_fraction=ru$sample_fraction,
                                univariate_constraint="unconstrained_total_covariance_pd",
                                univariate_Vg=ru$Vg,univariate_Ve=ru$Ve,
                                univariate_min_total_spectral_variance=ru$min_total_spectral_variance,
                                univariate_nll_gain_vs_psd=ru$nll_gain_vs_psd,
                                constrained_univariate_PDV=scale10*ru$constrained_h2_obs_trace)))
  } else add_row("univariate_prevalent_excluded","PDV_0to10",thetaP,NA_real_,FALSE,conditionMessage(ru),common_extra)

  # Same one-step Fisher estimator used by the real temporal analysis.
  if (!inherits(fitT,"error")) {
    cr <- tryCatch(estimate_unbounded_cross_interval_component_correlation_onestep(fitT$input_interval,fitT$psd_fit,"Fisher"),error=function(e)e)
    if (!inherits(cr,"error")) {
      zz <- summarize_unbounded_cross_interval_component_correlation_onestep(cr)[1,]
      add_row("unbounded_cross_interval_component_correlation_onestep","rP_0to5_vs_5to10",1,zz$r_onestep,isTRUE(zz$r_point_estimate_ok),"ok",
              c(common_extra,list(r_se=zz$r_se,p_r_equal_1=zz$p_r_equal_1)))
    } else add_row("unbounded_cross_interval_component_correlation_onestep","rP_0to5_vs_5to10",1,NA_real_,FALSE,conditionMessage(cr),common_extra)
  }

} else if (s$family=="rp_gaussian_exact") {
  v1 <- as.numeric(s$pdv_early); v2 <- as.numeric(s$pdv_late); rho <- as.numeric(s$rp_true); re <- as.numeric(s$residual_r)
  Sp <- matrix(0,3,3); Sp[1,1]<-v1; Sp[2,2]<-v2; Sp[1,2]<-Sp[2,1]<-rho*sqrt(v1*v2); Sp[3,3]<-.10
  e1 <- 1-v1; e2 <- 1-v2
  Se <- matrix(0,3,3); Se[1,1]<-e1; Se[2,2]<-e2; Se[1,2]<-Se[2,1]<-re*sqrt(e1*e2); Se[3,3]<-.90
  inp <- sim_gaussian_spectral_input(geom,Sp,Se,c("D0_5","D5_10","C0"),seed+301L,paste0(s$scenario_id,"_G"))
  fitT <- tryCatch(fit_unbounded_reml_direct_psd(inp,target_dims=c(1L,2L),maxit=maxit),error=function(e)e)
  if (!inherits(fitT,"error")) {
    cr <- tryCatch(estimate_unbounded_cross_interval_component_correlation_onestep(inp,fitT$psd_fit,"Fisher"),error=function(e)e)
    if (!inherits(cr,"error")) {
      zz <- summarize_unbounded_cross_interval_component_correlation_onestep(cr)[1,]
      add_row("unbounded_cross_interval_component_correlation_onestep","rP_0to5_vs_5to10",rho,zz$r_onestep,isTRUE(zz$r_point_estimate_ok),"ok",
              list(r_se=zz$r_se,p_r_equal_1=zz$p_r_equal_1,true_kernel_variance_early=v1,true_kernel_variance_late=v2))
      ff<-fitT$fit;normD<-if(ff$Sigma_P[1,1]>0&&ff$Sigma_P[2,2]>0)ff$Sigma_P[1,2]/sqrt(ff$Sigma_P[1,1]*ff$Sigma_P[2,2])else NA_real_
      add_row("trivariate_unbounded_normalized_covariance_diagnostic","rP_0to5_vs_5to10",rho,normD,is.finite(normD),"diagnostic_only")
    } else add_row("unbounded_cross_interval_component_correlation_onestep","rP_0to5_vs_5to10",rho,NA_real_,FALSE,conditionMessage(cr))
  } else add_row("unbounded_cross_interval_component_correlation_onestep","rP_0to5_vs_5to10",rho,NA_real_,FALSE,conditionMessage(fitT))

} else if (s$family=="rp_nested_binary_stress") {
  z <- sim_nested_binary_rp(geom,as.numeric(s$pdv_early),as.numeric(s$pdv_late),as.numeric(s$rp_true),
                            as.numeric(s$residual_r),as.numeric(s$K0),as.numeric(s$p_early_cond),as.numeric(s$p_late_cond),
                            as.numeric(s$gamma),seed+401L)
  inp <- sim_make_model_input(geom,cbind(D0_5=z$D1,D5_10=z$D2,C0=z$C0),c("D0_5","D5_10","C0"),NULL,paste0(s$scenario_id,"_S"))
  fitT <- tryCatch(fit_unbounded_reml_direct_psd(inp,target_dims=c(1L,2L),maxit=maxit),error=function(e)e)
  extra <- list(realized_rP=z$realized_rP,n_prevalent=z$n_prevalent,n_incident_0to5=z$n_early,n_incident_5to10=z$n_late)
  if (!inherits(fitT,"error")) {
    cr <- tryCatch(estimate_unbounded_cross_interval_component_correlation_onestep(inp,fitT$psd_fit,"Fisher"),error=function(e)e)
    if (!inherits(cr,"error")) {
      zz <- summarize_unbounded_cross_interval_component_correlation_onestep(cr)[1,]
      add_row("unbounded_cross_interval_component_correlation_onestep","rP_0to5_vs_5to10",as.numeric(s$rp_true),zz$r_onestep,isTRUE(zz$r_point_estimate_ok),"ok",
              c(extra,list(r_se=zz$r_se,p_r_equal_1=zz$p_r_equal_1)))
    } else add_row("unbounded_cross_interval_component_correlation_onestep","rP_0to5_vs_5to10",as.numeric(s$rp_true),NA_real_,FALSE,conditionMessage(cr),extra)
  } else add_row("unbounded_cross_interval_component_correlation_onestep","rP_0to5_vs_5to10",as.numeric(s$rp_true),NA_real_,FALSE,conditionMessage(fitT),extra)
} else stop("Unknown simulation family: ",s$family)

out <- rbindlist(rows,fill=TRUE)
if (!nrow(out)) stop("No simulation rows produced")
out[,`:=`(ci_low=estimate-1.96*se,ci_high=estimate+1.96*se,covered_95=is.finite(se)&se>0&abs(estimate-true_value)<=1.96*se)]
if (s$family=="pdv_age_linear") {
  sc3 <- as.data.table(scales)[interval=="0-10 years" & liability_model%in%c("age_linear","age_invariant")]
  zage <- copy(sc3[liability_model=="age_linear"]);zage[,liability_model:="all_fixed_effects"]
  sc3 <- rbindlist(list(sc3,zage),fill=TRUE)
  variants <- merge(out[estimand=="PDV_0to10"][,join_key:=1L],sc3[,.(liability_model,scale)][,join_key:=1L],by="join_key",allow.cartesian=TRUE)[,join_key:=NULL]
  variants[,`:=`(estimate=estimate/liability_scale_0to10*scale,se=abs(scale)*se_observed,
    transform_definition=fifelse(liability_model=="all_fixed_effects","equals age-only: AGE is the only simulated fixed effect","estimated transform"))]
  variants[,`:=`(ci_low=estimate-1.96*se,ci_high=estimate+1.96*se,bias=estimate-true_value,squared_error=(estimate-true_value)^2,covered_95=is.finite(se)&se>0&abs(estimate-true_value)<=1.96*se)]
  variant_dir <- file.path(dirname(outfile),"liability_transforms");dir.create(variant_dir,showWarnings=FALSE)
  fwrite(variants,file.path(variant_dir,paste0("transforms_",basename(outfile))),sep="\t")
}
fwrite(out,outfile,sep="\t")
saveRDS(list(task=r,scenario=s,results=out),sub("\\.tsv$",".rds",outfile),compress=FALSE)
message("Simulation complete: ",s$scenario_id," replicate ",r$replicate_id," -> ",outfile)
