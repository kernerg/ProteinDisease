#!/usr/bin/env Rscript
# ============================================================
# Run PRIMARY cross-fitted bivariate C0/C10 REML/BLUP predictor
# ============================================================

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2L) stop("Usage: Rscript 02_run_crossfit_bivariate_prediction.R config.R prediction_input.rds")
config_file <- normalizePath(args[1]); input_file <- normalizePath(args[2])
e <- new.env(parent=baseenv()); sys.source(config_file,envir=e); cfg <- as.list(e)

this_file <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])
here <- dirname(normalizePath(this_file))
package_root <- dirname(dirname(here))
source(file.path(package_root,"core", "model","lowrank_multivariate_reml.R"))
source(file.path(here,"prediction_engine.R"))
source(file.path(here,"bivariate_prediction_engine.R"))

obj <- readRDS(input_file)
if (!identical(obj$framework,"bivariate_cumulative_C0_C10"))
  stop("Input is not a primary bivariate prediction object")
if (obj$k!=0L || obj$mode!="full") stop("Primary bivariate prediction currently requires full k=0")

X0 <- readRDS(obj$input_files$canonical_X)
X <- X0[obj$canonical_row_index,obj$protein_column_index,drop=FALSE]
colnames(X) <- obj$protein_names
P <- ncol(X)
if (P != length(obj$protein_names)) stop("Protein-column mismatch")

fit <- crossfit_bivariate_blup(
  Y=obj$Y_cumulative,
  X=X,
  C=obj$C,
  fold=obj$fold,
  denominator=as.numeric(obj$kernel_denominator),
  maxit=cfg$PREDICTION_BIVARIATE_MAXIT
)
rr <- fit$pooled

# Exact liability multiplier and PDV denominator from the same primary
# bivariate C0/C10 phenotype/cohort/model family.
scale <- as.numeric(obj$liability_scale)
if (!is.finite(scale) || scale<=0) stop("Invalid bivariate liability multiplier")
R2_liab <- if (is.finite(rr$r2)) rr$r2 * scale else NA_real_

pdv_file <- obj$pdv_reference_file
if (!file.exists(pdv_file))
  stop("Primary bivariate-unbounded PDV denominator is missing; run 12_pdv_primary_bivariate_unbounded_C0_C10minusC0 first: ",pdv_file)
pdv <- fread(pdv_file,showProgress=FALSE)
if (nrow(pdv)!=1L) stop("Expected one primary PDV row in ",pdv_file)
if ("model_type" %in% names(pdv) && !identical(as.character(pdv$model_type[1]),"bivariate"))
  stop("PDV denominator is not bivariate")
if ("mode" %in% names(pdv) && !identical(as.character(pdv$mode[1]),"full"))
  stop("PDV denominator is not full-kernel")
if ("k" %in% names(pdv) && as.integer(pdv$k[1])!=0L)
  stop("PDV denominator is not k=0")

pdv_liab <- if ("PDV_liability" %in% names(pdv)) as.numeric(pdv$PDV_liability[1]) else NA_real_
pdv_obs <- if ("PDV_observed" %in% names(pdv)) as.numeric(pdv$PDV_observed[1]) else NA_real_
pdv_scale <- if ("scale" %in% names(pdv)) as.numeric(pdv$scale[1]) else NA_real_
if (!is.finite(pdv_liab) || pdv_liab<=0) stop("Invalid bivariate PDV liability denominator")
if (!is.finite(pdv_obs) || pdv_obs<=0) stop("Invalid bivariate PDV observed-scale denominator")
if (!is.finite(pdv_scale) || pdv_scale<=0) stop("Invalid bivariate PDV scale")
if (abs(pdv_scale-scale) > 1e-10*max(1,abs(scale)))
  stop("Prediction and PDV liability multipliers differ: ",scale," vs ",pdv_scale)

capture_liab <- if (is.finite(R2_liab)) R2_liab/pdv_liab else NA_real_
capture_obs <- if (is.finite(rr$r2)) rr$r2/pdv_obs else NA_real_
if (is.finite(capture_liab) && is.finite(capture_obs) &&
    abs(capture_liab-capture_obs) > 1e-8*max(1,abs(capture_liab),abs(capture_obs)))
  stop("Observed- and liability-scale capture fractions disagree")

outroot <- cfg$PREDICTION_BIVARIATE_PRIMARY_ROOT
outdir <- file.path(outroot,"fits",obj$code,"full_k00")
dir.create(outdir,recursive=TRUE,showWarnings=FALSE)

pred <- data.table(
  code=obj$code,
  eid=obj$eid,
  fold=obj$fold,
  C0=as.numeric(obj$Y_cumulative[,"C0"]),
  C10=as.numeric(obj$Y_cumulative[,"C10"]),
  y_incident=as.numeric(obj$y_incident),
  score_C0=as.numeric(fit$pred_traits[,"C0"]),
  score_C10=as.numeric(fit$pred_traits[,"C10"]),
  score_incident=as.numeric(fit$pred_incident)
)
fwrite(pred,file.path(outdir,"crossfit_predictions.tsv.gz"),sep="\t")

fm <- as.data.table(fit$fold_metrics)
fm[,`:=`(code=obj$code,k=0L,mode="full",framework="bivariate_cumulative_C0_C10")]
fwrite(fm,file.path(outdir,"fold_metrics.tsv"),sep="\t")

coef_rows <- rbindlist(lapply(seq_along(fit$fold_coefficients),function(i){
  cc <- fit$fold_coefficients[[i]]
  rbindlist(list(
    data.table(heldout_fold=i,trait="C0",name=colnames(X),coefficient=cc$beta_C0),
    data.table(heldout_fold=i,trait="C10",name=colnames(X),coefficient=cc$beta_C10),
    data.table(heldout_fold=i,trait="incident_C10_minus_C0",name=colnames(X),coefficient=cc$beta_incident)
  ))
}),fill=TRUE)
coef_rows[,`:=`(code=obj$code,k=0L,mode="full",framework="bivariate_cumulative_C0_C10")]
fwrite(coef_rows,file.path(outdir,"fold_coefficients.tsv.gz"),sep="\t")

summary <- data.table(
  code=obj$code,
  k=0L,
  mode="full",
  prediction_framework="bivariate_cumulative_C0_C10",
  analysis_role="primary",
  n_eval=rr$n,
  n_prevalent=obj$metadata$n_prevalent,
  n_cases_eval=rr$n_cases,
  n_controls_eval=rr$n_controls,
  n_folds=obj$metadata$n_folds,
  fold_seed=obj$metadata$fold_seed,
  P=P,
  kernel_raw_trace_mean=as.numeric(obj$kernel_raw_trace_mean),
  kernel_denominator=as.numeric(obj$kernel_denominator),
  score_partial_r=rr$r,
  R2_obs_predictor=rr$r2,
  liability_multiplier_bivariate=scale,
  R2_liab_predictor_bivariate=R2_liab,
  PDV_observed_bivariate=pdv_obs,
  PDV_liability_bivariate=pdv_liab,
  PDV_liability_multiplier_bivariate=pdv_scale,
  capture_fraction_bivariate=capture_liab,
  capture_fraction_observed_bivariate=capture_obs,
  PDV_reference_file=pdv_file,
  phenotype_representation="C0/C10 cumulative bivariate model; held-out target C10-C0",
  cohort_definition=obj$metadata$cohort_definition,
  # Generic compatibility aliases.  Main manuscript collectors use the explicit
  # bivariate fields above; these aliases avoid needless breakage in ad-hoc code.
  R2_liab_predictor_current_if_available=R2_liab,
  PDV_liability_current_if_available=pdv_liab,
  recovery_R2_over_current_PDV_if_available=capture_liab,
  status="ok"
)
fwrite(summary,file.path(outdir,"summary.tsv"),sep="\t")

writeLines(c(
  paste0("prediction_input=",input_file),
  paste0("pdv_reference=",pdv_file),
  "framework=bivariate cumulative C0/C10 REML; BLUP of C10-C0",
  paste0("completed=",format(Sys.time(),"%Y-%m-%d %H:%M:%S %Z"))
),file.path(outdir,"provenance.txt"))

message("PRIMARY bivariate prediction complete: ",obj$code,
        "; R2_obs=",signif(rr$r2,5),
        "; R2_liab=",signif(R2_liab,5),
        "; PDV=",signif(pdv_liab,5),
        "; capture=",signif(capture_liab,5))
