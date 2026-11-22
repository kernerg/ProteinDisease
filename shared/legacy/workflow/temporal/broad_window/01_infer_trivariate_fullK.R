#!/usr/bin/env Rscript
# ============================================================
# Backfill covariance-aware inference for one primary temporal fit
# ============================================================
# Usage:
#   Rscript temporal/broad_window/01_infer_trivariate_fullK.R config.R E11
#
# Reuses the existing unrestricted full-K trivariate model input + fit.
# It does NOT refit the unrestricted model. It adds:
#   * AI/delta-method SEs for PDV(0-5), PDV(5-10), delta PDV, rP;
#   * constrained H0:rP=1 REML and conservative chi-square(df=2) LRT.

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2L)
  stop("Usage: Rscript temporal/broad_window/01_infer_trivariate_fullK.R config.R CODE")

config_file <- normalizePath(args[1])
code <- args[2]
if (!grepl("^[A-Z][0-9][0-9]$",code)) stop("Invalid ICD-10 code: ",code)
e <- new.env(parent=baseenv()); sys.source(config_file,envir=e); cfg <- as.list(e)
this_file <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])
package_root <- dirname(dirname(dirname(dirname(normalizePath(this_file)))))
source(file.path(package_root,"core", "model","lowrank_multivariate_reml.R"))
source(file.path(package_root,"core", "model","liability_scale.R"))
source(file.path(package_root,"core", "model","lowrank_multivariate_inference.R"))

root <- cfg$TEMPORAL_BROAD_WINDOW_ROOT
input_file <- file.path(root,"model_inputs",code,"trivariate_full_k00.rds")
outdir <- file.path(root,"model_fits",code,"trivariate_full_k00")
fit_file <- file.path(outdir,"fit.rds")
summary_file <- file.path(outdir,"summary.tsv")
for (f in c(input_file,fit_file,summary_file)) if(!file.exists(f)) stop("Missing required existing temporal object: ",f)

input <- readRDS(input_file)
fit <- readRDS(fit_file)
assert_primary_fullK_trivariate(input,fit)
if (!isTRUE(fit$fit_ok)) stop("Unrestricted trivariate fit is not marked fit_ok for ",code)

ai <- trivariate_ai_vcov_sufficient(input,fit)
delta <- temporal_delta_inference(
  input,fit,ai,
  early_interval=cfg$TEMPORAL_EARLY_INTERVAL,
  late_interval=cfg$TEMPORAL_LATE_INTERVAL,
  liability_model=cfg$PRIMARY_LIABILITY_MODEL
)

null_fit <- tryCatch(
  fit_trivariate_rP1_sufficient(
    input,fit,
    maxit=if(!is.null(cfg$TEMPORAL_INFERENCE_MAXIT)) as.integer(cfg$TEMPORAL_INFERENCE_MAXIT) else 1200L
  ),
  error=function(err) structure(list(error=conditionMessage(err)),class="rP1_error")
)

if (inherits(null_fit,"rP1_error")) {
  nll_null <- LRT <- p_rP1 <- NA_real_
  null_convergence <- 999L
  null_fit_ok <- FALSE
  null_rP <- NA_real_
  nll_recomputed <- fullK_nll_sufficient(
    fit$Sigma_P,fit$Sigma_E,input$Z,input$Yperp,input$lambda,input$n_perp
  )
  nll_basis_diff <- NA_real_
  nll_saved_diff <- as.numeric(fit$nll)-nll_recomputed
  null_error <- null_fit$error
} else {
  nll_null <- as.numeric(null_fit$nll)
  nll_recomputed <- as.numeric(null_fit$nll_unrestricted_interval_basis)
  LRT <- pmax(0,2*(nll_null-nll_recomputed))
  p_rP1 <- pchisq(LRT,df=2,lower.tail=FALSE)
  null_convergence <- as.integer(null_fit$convergence)
  null_fit_ok <- isTRUE(null_fit$fit_ok)
  null_rP <- as.numeric(null_fit$rP_null)
  nll_basis_diff <- as.numeric(null_fit$nll_basis_difference)
  nll_saved_diff <- as.numeric(null_fit$nll_saved_minus_recomputed)
  null_error <- ""
}

row <- as.data.table(delta$row)
row[,`:=`(
  code=code,
  model_type="trivariate",
  k=0L,
  mode="full",
  nll_unrestricted_saved=as.numeric(fit$nll),
  nll_unrestricted_recomputed=as.numeric(nll_recomputed),
  nll_saved_minus_recomputed=as.numeric(nll_saved_diff),
  nll_basis_difference=as.numeric(nll_basis_diff),
  nll_rP_equal_1=as.numeric(nll_null),
  LRT_rP_equal_1=as.numeric(LRT),
  p_rP_equal_1_chisq2=as.numeric(p_rP1),
  convergence_unrestricted=as.integer(fit$convergence),
  convergence_rP_equal_1=as.integer(null_convergence),
  rP_null_check=as.numeric(null_rP),
  AI_rank=as.integer(ai$rank),
  AI_condition_number=as.numeric(ai$condition_number),
  AI_min_eigenvalue=as.numeric(ai$min_eigenvalue),
  AI_max_eigenvalue=as.numeric(ai$max_eigenvalue),
  AI_tolerance=as.numeric(ai$tolerance),
  delta_inference_ok=is.finite(SE_0to5)&SE_0to5>=0&is.finite(SE_5to10)&SE_5to10>=0&is.finite(SE_delta_H)&SE_delta_H>0&is.finite(p_delta_H),
  rP_inference_ok=is.finite(rP_se)&rP_se>=0,
  rP1_test_ok=isTRUE(null_fit_ok)&is.finite(p_rP1)&is.finite(null_rP)&abs(null_rP-1)<1e-8,
  null_fit_error=as.character(null_error)
)]
row[,inference_complete:=delta_inference_ok&rP_inference_ok&rP1_test_ok]

# Cross-check point estimates against the already-collected unrestricted summary.
old <- fread(summary_file)
point_diffs <- c(
  PDV_0to5=if(nrow(old)&&"PDV_0to5"%in%names(old)) row$PDV_0to5[1]-as.numeric(old$PDV_0to5[1]) else NA_real_,
  PDV_5to10=if(nrow(old)&&"PDV_5to10"%in%names(old)) row$PDV_5to10[1]-as.numeric(old$PDV_5to10[1]) else NA_real_,
  rP=if(nrow(old)&&"r_P_early_late"%in%names(old)) row$r_P_early_late[1]-as.numeric(old$r_P_early_late[1]) else NA_real_
)
row[,point_match_max_abs:=if(any(is.finite(point_diffs)))max(abs(point_diffs[is.finite(point_diffs)]))else NA_real_]
row[,point_match_ok:=is.finite(point_match_max_abs)&point_match_max_abs<1e-8]
row[,inference_complete:=inference_complete&point_match_ok]

front <- c("code","model_type","k","mode","PDV_0to5","SE_0to5","CI_low_0to5","CI_high_0to5",
           "PDV_5to10","SE_5to10","CI_low_5to10","CI_high_5to10","cov_PDV_0to5_5to10",
           "delta_H","SE_delta_H","z_delta_H","p_delta_H","r_P_early_late","rP_se","rP_CI_low","rP_CI_high",
           "LRT_rP_equal_1","p_rP_equal_1_chisq2","inference_complete")
setcolorder(row,c(front[front%in%names(row)],setdiff(names(row),front)))
fwrite(row,file.path(outdir,"temporal_inference.tsv"),sep="\t")

fwrite(row[,.(
  code,rP=r_P_early_late,rP_se,nll_unrestricted=nll_unrestricted_recomputed,
  nll_rP_equal_1,LRT_rP_equal_1,p_rP_equal_1_chisq2,
  convergence_unrestricted,convergence_rP_equal_1,rP_null_check,rP1_test_ok
)],file.path(outdir,"trivariate_rP_equal1_LRT.tsv"),sep="\t")

saveRDS(list(
  code=code,
  input_file=normalizePath(input_file),
  fit_file=normalizePath(fit_file),
  cumulative_AI=ai$AI,
  cumulative_vcov=ai$vcov,
  AI_diagnostics=ai[c("rank","condition_number","min_eigenvalue","max_eigenvalue","tolerance")],
  interval_theta=delta$interval_theta,
  interval_jacobian=delta$interval_jacobian,
  interval_vcov=delta$interval_vcov,
  derived_jacobian=delta$derived_jacobian,
  derived_vcov=delta$derived_vcov,
  constrained_rP1_fit=if(inherits(null_fit,"rP1_error"))NULL else null_fit,
  summary=row
),file.path(outdir,"temporal_inference.rds"),compress=FALSE)

message("Temporal inference ",if(isTRUE(row$inference_complete[1]))"COMPLETE" else "INCOMPLETE",
        " for ",code,
        ": PDV0-5=",format(row$PDV_0to5[1],digits=5)," (SE ",format(row$SE_0to5[1],digits=4),")",
        "; PDV5-10=",format(row$PDV_5to10[1],digits=5)," (SE ",format(row$SE_5to10[1],digits=4),")",
        "; delta P=",format(row$p_delta_H[1],digits=4),
        "; rP=",format(row$r_P_early_late[1],digits=4)," (SE ",format(row$rP_se[1],digits=4),")",
        "; rP=1 P=",format(row$p_rP_equal_1_chisq2[1],digits=4))

if (!isTRUE(row$inference_complete[1])) quit(save="no",status=3L)
