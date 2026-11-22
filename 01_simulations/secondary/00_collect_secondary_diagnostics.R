#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=1L) stop("Usage: Rscript 00_collect_secondary_diagnostics.R config.R")
config_file <- normalizePath(args[1])
e <- new.env(parent=baseenv()); sys.source(config_file,envir=e); cfg <- as.list(e)

src <- file.path(cfg$SIMULATION_PDV_ESTIMATOR_ROOT,"full","summary","pdv_estimator_validation_results.tsv")
if(!file.exists(src)) stop("Missing primary PDV simulation collection: ",src,
                          "\nRun: bash run_pipeline_step_by_step.sh 70_simulations_collect full")
d <- fread(src)
if (!"estimator_recorded" %in% names(d)) d[, estimator_recorded := estimator]
d[estimator=="bivariate_unbounded_lowrank_REML_C0_C10minusC0", estimator := "modelD_bivariate"]
d[estimator=="trivariate_unbounded_lowrank_REML_C0_C5minusC0_C10minusC5", estimator := "modelD_trivariate"]
d <- d[as.logical(fit_ok) & is.finite(estimate)]

# -----------------------------------------------------------------------------
# Secondary 1: why excluding prevalent cases biases PDV.
# Uses the exact same primary simulation replicates; no new simulation is run.
# -----------------------------------------------------------------------------
A <- d[
  family=="pdv_age_linear" & architecture=="kernel_dense" &
  estimator %in% c("univariate_prevalent_excluded","univariate_prevalent_excluded_latent") &
  is.finite(cor_GE_selected) & is.finite(bias)
]
if(!nrow(A)) stop("No prevalent-exclusion mechanism rows found in ",src)
A[, analysis := fcase(
  estimator=="univariate_prevalent_excluded", "Binary disease + liability transformation",
  estimator=="univariate_prevalent_excluded_latent", "Continuous latent liability",
  default=estimator
)]
Adir <- file.path(cfg$SIMULATION_PREVALENT_EXCLUSION_BIAS_ROOT,"summary")
dir.create(Adir,recursive=TRUE,showWarnings=FALSE)
Asum <- A[, {
  n <- .N
  r <- if(n>2L) cor(cor_GE_selected,bias,use="complete.obs") else NA_real_
  p <- if(n>2L && is.finite(r) && abs(r)<1) {
    t <- r*sqrt((n-2)/(1-r^2)); 2*pt(abs(t),df=n-2,lower.tail=FALSE)
  } else NA_real_
  list(
    n=n,
    mean_cor_GE_full=mean(cor_GE_full,na.rm=TRUE),
    se_cor_GE_full=if(n>1)sd(cor_GE_full,na.rm=TRUE)/sqrt(n) else NA_real_,
    mean_cor_GE_selected=mean(cor_GE_selected,na.rm=TRUE),
    se_cor_GE_selected=if(n>1)sd(cor_GE_selected,na.rm=TRUE)/sqrt(n) else NA_real_,
    mean_bias=mean(bias,na.rm=TRUE),
    se_bias=if(n>1)sd(bias,na.rm=TRUE)/sqrt(n) else NA_real_,
    cor_selected_vs_bias=r,
    p_cor_selected_vs_bias=p
  )
},by=analysis]
fwrite(A,file.path(Adir,"selection_induced_dependence.tsv"),sep="\t")
fwrite(Asum,file.path(Adir,"selection_induced_dependence_summary.tsv"),sep="\t")

# -----------------------------------------------------------------------------
# Secondary 2: bivariate and trivariate cumulative PDV target the same 0-10-y
# estimand. Pair by scenario and replicate from the primary validation output.
# -----------------------------------------------------------------------------
bv <- d[family=="pdv_age_linear" & architecture=="kernel_dense" &
          estimand=="PDV_0to10" & estimator=="modelD_bivariate",
        .(scenario_id,replicate_id,true_value,bivariate=estimate)]
tv <- d[family=="pdv_age_linear" & architecture=="kernel_dense" &
          estimand=="PDV_0to10" & estimator=="modelD_trivariate",
        .(scenario_id,replicate_id,trivariate=estimate)]
B <- merge(bv,tv,by=c("scenario_id","replicate_id"),all=FALSE)
B <- B[is.finite(bivariate)&is.finite(trivariate)]
if(!nrow(B)) stop("No paired bivariate/trivariate rows found in ",src)
B[, difference_bivariate_minus_trivariate := bivariate-trivariate]
n <- nrow(B); r <- if(n>2)cor(B$bivariate,B$trivariate) else NA_real_
mean_d <- mean(B$difference_bivariate_minus_trivariate)
se_d <- if(n>1)sd(B$difference_bivariate_minus_trivariate)/sqrt(n) else NA_real_
p_d <- if(is.finite(se_d)&&se_d>0) 2*pt(abs(mean_d/se_d),df=n-1,lower.tail=FALSE) else NA_real_
Bsum <- data.table(
  n_pairs=n,
  pearson_r=r,
  mean_difference_bivariate_minus_trivariate=mean_d,
  se_difference=se_d,
  p_paired_difference=p_d,
  rmse_difference=sqrt(mean(B$difference_bivariate_minus_trivariate^2))
)
Bdir <- file.path(cfg$SIMULATION_BIVARIATE_TRIVARIATE_CONCORDANCE_ROOT,"summary")
dir.create(Bdir,recursive=TRUE,showWarnings=FALSE)
fwrite(B,file.path(Bdir,"bivariate_trivariate_pairs.tsv"),sep="\t")
fwrite(Bsum,file.path(Bdir,"bivariate_trivariate_concordance_summary.tsv"),sep="\t")

cat("Secondary simulation summaries written:\n")
cat("  ",Adir,"\n",sep="")
cat("  ",Bdir,"\n",sep="")
