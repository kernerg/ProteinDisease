#!/usr/bin/env Rscript
# ============================================================
# Run one SECONDARY direct-risk-set cross-fitted REML/BLUP protein predictor
# ============================================================
# Reads a disease adapter object, constructs the requested full/residualized
# protein matrix, then calls the generic engine.  All phenotype-dependent REML
# and coefficient estimates are training-fold only.

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2L) stop("Usage: Rscript ... config.R prediction_input.rds")
config_file <- normalizePath(args[1]); input_file <- normalizePath(args[2])
e <- new.env(parent=globalenv()); sys.source(config_file,envir=e)
getcfg <- function(n,default=NULL) if (exists(n,envir=e,inherits=FALSE)) get(n,e) else default
GCTA <- getcfg("GCTA")
OUTROOT <- Sys.getenv(
  "PROTEINDISEASE_PAPER_PREDICTION_OUTROOT",
  unset = getcfg("PREDICTION_OUTROOT",file.path(getcfg("RESULTS_ROOT",GCTA),"Prediction","primary"))
)
MAXIT <- getcfg("PREDICTION_MAXIT",500L)
CORE_RESULTS <- getcfg("PREDICTION_CORE_RESULTS_FILE",file.path(GCTA,"manuscript_summary_final/derived/core_disease_results.tsv"))

here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(here,"prediction_engine.R"))
obj <- readRDS(input_file)
X0 <- readRDS(obj$input_files$canonical_X); pca <- readRDS(obj$input_files$natural_pca)

# Construct protein features in original protein coordinates.  This is exactly
# the same natural-PPC residualization documented by input_build stage 5.
X <- X0
if (obj$k>0L) X <- X - pca$scores[,seq_len(obj$k),drop=FALSE] %*% t(pca$loadings[,seq_len(obj$k),drop=FALSE])
X <- X[obj$canonical_row_index,obj$protein_column_index,drop=FALSE]
colnames(X) <- obj$protein_names
P <- ncol(X)

fit <- crossfit_blup(obj$y,X,obj$C,obj$fold,obj$Z_fixed,denominator=P,maxit=MAXIT)
rr <- fit$pooled
rr_protein <- compute_partial_r2(obj$y, fit$pred_protein, obj$C)
rr_fixed <- if (ncol(obj$Z_fixed)) compute_partial_r2(obj$y, fit$pred_fixed_ppc, obj$C) else
  list(r=NA_real_, r2=NA_real_, n=length(obj$y), n_cases=sum(obj$y==1), n_controls=sum(obj$y==0))

# Three explicit SourceData transform variants; preserve the current population-target convention.
source(file.path(getcfg("PACKAGE_ROOT"),"core/model/riskset_liability_scales.R"))
sc3<-riskset_three_liability_scales(as.list(e),obj$code,obj$eid,obj$y)
mult_hist<-sc3[liability_model==getcfg("PRIMARY_LIABILITY_MODEL")]$population_target_scale
stopifnot(length(mult_hist)==1,is.finite(mult_hist))
h2_obs_hist<-h2_liab_hist<-capture_hist<-NA_real_
R2_liab_hist<-rr$r2*mult_hist

# Matching current standalone PDV denominator.  Prediction itself is evaluated
# in the direct 0-10 y GCTA risk set, so its observed R2 must keep the direct
# risk-set liability multiplier above.  We use the matching current bivariate
# PDV only as the denominator for the recovery fraction.
vc_mode <- if (obj$mode=="full") "full" else if (obj$mode=="residualized") "removed_only" else "fixed_addback"
# analysis/02_run_model.R writes directories as:
#   bivariate_<mode>_kXX
# Prediction is a direct 0-10 y analysis, so recovery is matched to the
# corresponding BIVARIATE PDV estimate, not to a trivariate output.
# Match each prediction to the corresponding PDV model. k=0 and legacy k=1
# may live in the main OUTROOT; the cumulative production series lives under
# PPC_AXES_OUTROOT/cumulative.
pdv_candidates <- c(
  if(obj$k==0L)file.path(getcfg("PDV_BIVARIATE_UNBOUNDED_ROOT"),"model_fits",obj$code,"bivariate_interval_basis_k00","summary.tsv")else character(),
  file.path(
    getcfg("OUTROOT",""), "model_fits", obj$code,
    sprintf("bivariate_%s_k%02d", vc_mode, obj$k), "summary.tsv"
  )
)
if (obj$k > 0L) {
  ppc_axes_root <- getcfg("PPC_AXES_OUTROOT", file.path(getcfg("RESULTS_ROOT",GCTA),"PPC","primary"))
  pdv_candidates <- c(
    pdv_candidates,
    file.path(ppc_axes_root,"cumulative",obj$code,sprintf("k%02d",obj$k),vc_mode,"summary.tsv")
  )
}
pdv_existing <- pdv_candidates[file.exists(pdv_candidates)]
pdv_file <- if (length(pdv_existing)) pdv_existing[1] else NA_character_

pdv_current <- pdv_scale <- NA_real_
if (is.character(pdv_file) && length(pdv_file)==1L && !is.na(pdv_file) && file.exists(pdv_file)) {
  z <- fread(pdv_file,showProgress=FALSE)
  if (nrow(z)>=1L) {
    if ("PDV_liability"%in%names(z)) pdv_current <- as.numeric(z$PDV_liability[1])
    if ("scale"%in%names(z)) pdv_scale <- as.numeric(z$scale[1])
  }
}

# IMPORTANT: the held-out R2 is measured in the direct 0-10 y GCTA risk set.
# Its liability conversion must therefore use the multiplier from THAT SAME
# risk-set phenotype, as in the validated historical prediction pipeline.  The
# bivariate cumulative-model scale belongs to a different phenotype/sample and
# is retained only as provenance for the PDV denominator; it is not applied to
# prediction R2.
R2_liab_current <- R2_liab_hist
R2_liab_protein_component <- if (is.finite(rr_protein$r2)&&is.finite(mult_hist)&&mult_hist>0) rr_protein$r2*mult_hist else NA_real_
R2_liab_fixed_ppc_component <- if (is.finite(rr_fixed$r2)&&is.finite(mult_hist)&&mult_hist>0) rr_fixed$r2*mult_hist else NA_real_
recovery_current <- if (is.finite(R2_liab_current)&&is.finite(pdv_current)&&pdv_current>0) R2_liab_current/pdv_current else NA_real_

outdir <- file.path(getcfg("PREDICTION_UNIVARIATE_RISKSET_ROOT"),"fits",obj$code,sprintf("%s_k%02d",obj$mode,obj$k)); dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
pred <- data.table(code=obj$code,eid=obj$eid,fold=obj$fold,y=obj$y,
                   score_protein=fit$pred_protein,score_ppc_fixed=fit$pred_fixed_ppc,score_total=fit$pred_total)
fwrite(pred,file.path(outdir,"crossfit_predictions.tsv.gz"),sep="\t")
fm <- as.data.table(fit$fold_metrics); fm[,`:=`(code=obj$code,k=obj$k,mode=obj$mode)]; fwrite(fm,file.path(outdir,"fold_metrics.tsv"),sep="\t")

# Write protein and fixed-PPC coefficients fold-by-fold in a readable long form.
coef_rows <- rbindlist(lapply(seq_along(fit$fold_coefficients),function(i) {
  cc <- fit$fold_coefficients[[i]]
  a <- data.table(heldout_fold=i,component="protein",name=colnames(X),coefficient=cc$beta)
  if (length(cc$alpha)) a <- rbind(a,data.table(heldout_fold=i,component="ppc_fixed",name=colnames(obj$Z_fixed),coefficient=cc$alpha),fill=TRUE)
  a
}),fill=TRUE); coef_rows[,`:=`(code=obj$code,k=obj$k,mode=obj$mode)]
fwrite(coef_rows,file.path(outdir,"fold_coefficients.tsv.gz"),sep="\t")

summary <- data.table(
  code=obj$code,k=obj$k,mode=obj$mode,
  prediction_framework="univariate_direct_0to10_baseline_disease_free_riskset",
  analysis_role="secondary",
  n_eval=rr$n,n_cases_eval=rr$n_cases,n_controls_eval=rr$n_controls,
  n_folds=obj$metadata$n_folds,fold_seed=obj$metadata$fold_seed,P=ncol(X),
  score_partial_r=rr$r,R2_obs_predictor=rr$r2,
  score_partial_r_random_remainder=rr_protein$r,
  R2_obs_predictor_random_remainder=rr_protein$r2,
  score_partial_r_fixed_ppc=rr_fixed$r,
  R2_obs_predictor_fixed_ppc=rr_fixed$r2,
  R2_liab_predictor_historical_gcta=R2_liab_hist,
  R2_liab_predictor_random_remainder=R2_liab_protein_component,
  R2_liab_predictor_fixed_ppc=R2_liab_fixed_ppc_component,
  H2P_GCTA_obs_historical=h2_obs_hist,H2P_GCTA_liab_historical=h2_liab_hist,
  liability_multiplier_historical_gcta=mult_hist,
  capture_fraction_liab_historical=capture_hist,
  R2_liab_predictor_direct_riskset=R2_liab_current,
  # Backward-compatible alias retained for collectors written against v10.
  R2_liab_predictor_current_if_available=R2_liab_current,
  liability_multiplier_prediction_riskset=mult_hist,
  PDV_liability_multiplier_current_model_if_available=pdv_scale,
  PDV_liability_current_if_available=pdv_current,
  PDV_reference_file=if (is.character(pdv_file) && length(pdv_file)==1L && !is.na(pdv_file)) pdv_file else NA_character_,
  recovery_R2_over_current_PDV_if_available=recovery_current,
  feature_source=obj$feature_source,
  status="ok")
sc3[,`:=`(R2_observed=rr$r2,R2_liability=rr$r2*population_target_scale,R2_liability_sample_fraction_candidate=rr$r2*sample_fraction_adjusted_candidate)]
fwrite(sc3,file.path(outdir,"liability_transform_variants.tsv"),sep="\t")
fwrite(summary,file.path(outdir,"summary.tsv"),sep="\t")
message("Prediction complete: ",obj$code," / ",obj$mode," / k=",obj$k,
        "; R2_obs=",signif(rr$r2,5),"; R2_liab(hist)=",signif(R2_liab_hist,5))
