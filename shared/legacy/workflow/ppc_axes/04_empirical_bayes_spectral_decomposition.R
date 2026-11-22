#!/usr/bin/env Rscript
# ============================================================
# Full-K empirical-Bayes spectral decomposition for one disease
# ============================================================
#
# Exploratory test requested for the PPC analysis.  This script REUSES the
# already fitted full-K bivariate REML.  It does not estimate additional
# variance components.
#
# Outputs under
#   PPC_AXES_OUTROOT/empirical_bayes/<ICD>/
# are intended to answer:
#   - how does the full-K model's posterior realized disease signal allocate
#     across the frozen natural PPC directions?
#   - does PPC1 remain strongly disease-depleted without fitting PPC1 as a
#     separate variance component?
#
# The exact additive natural-PPC allocation uses an Euler decomposition of the
# posterior expected quadratic form, so the per-axis contributions sum exactly
# even after covariate projection makes natural PPCs quasi-orthogonal.

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript ppc_axes/04_empirical_bayes_spectral_decomposition.R config.R ICD")
}

config_file <- normalizePath(args[1])
code <- as.character(args[2])
e <- new.env(parent=baseenv()); sys.source(config_file,envir=e); cfg <- as.list(e)
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])
package_root <- dirname(dirname(dirname(normalizePath(this_file))))
source(file.path(package_root,"core", "model","fullK_empirical_bayes_spectral.R"))

need <- function(f) { if (!file.exists(f)) stop("Missing required file: ",f); f }
input_file <- need(file.path(cfg$PDV_PRIMARY_BIVARIATE_INPUT_ROOT,code,"bivariate_full_k00.rds"))
fit_file <- need(file.path(cfg$PDV_PSD_CONSTRAINED_REFERENCE_ROOT,"model_fits",code,"bivariate_full_k00","fit.rds"))
full_summary_file <- need(file.path(cfg$PDV_PSD_CONSTRAINED_REFERENCE_ROOT,"model_fits",code,"bivariate_full_k00","summary.tsv"))
geom_file <- need(file.path(cfg$INPUT_BUILD_ROOT,"04_analysis_geometry","geometry.rds"))

x <- readRDS(input_file)
fit <- readRDS(fit_file)
full_summary <- fread(full_summary_file)
g <- readRDS(geom_file)

if (!identical(x$metadata$model_type,"bivariate") ||
    !identical(x$metadata$mode,"full") || as.integer(x$metadata$k) != 0L)
  stop("Expected the bivariate full-kernel k=0 input")
if (!isTRUE(fit$fit_ok)) stop("Full-K fit is invalid for ",code)
if (nrow(full_summary) != 1L) stop("Expected one full-K primary summary row")
if (ncol(g$Aall) != g$P) stop("Geometry Aall/protein count mismatch")

contrast <- as.numeric(x$metadata$contrasts$incident_0to10)
eb <- posterior_fullK_spectral_contrast(x,fit,g$Aall,contrast)

scales <- as.data.table(x$metadata$liability_scales)
zscale <- scales[
  as.character(interval)==as.character(cfg$PRIMARY_INTERVAL) &
  as.character(liability_model)==as.character(cfg$PRIMARY_LIABILITY_MODEL)
]
if (nrow(zscale)!=1L || !isTRUE(zscale$scale_valid[1]) ||
    !is.finite(zscale$scale[1]) || zscale$scale[1] <= 0)
  stop("Could not identify the primary liability scale")
scale <- as.numeric(zscale$scale[1])
V_residual <- as.numeric(t(contrast) %*% fit$Sigma_E %*% contrast)
if (!is.finite(V_residual) || V_residual <= 0) stop("Invalid residual contrast variance")

safe_fraction <- function(v,ve) if(is.finite(v) && v>=0 && is.finite(ve) && ve>0) v/(v+ve) else NA_real_
eb_pdv_observed <- safe_fraction(eb$total_second_moment_observed,V_residual)
eb_pdv_liability <- scale * eb_pdv_observed
mean_only_pdv_observed <- safe_fraction(eb$total_mean_score_variance_observed,V_residual)
mean_only_pdv_liability <- scale * mean_only_pdv_observed

P <- ncol(g$Aall)
axis <- data.table(
  code=code,
  PPC_number=seq_len(P),
  PPC=paste0("PPC",seq_len(P)),
  natural_proteome_variance_fraction=as.numeric(g$variance$variance_fraction[seq_len(P)]),
  projected_feature_trace_fraction=as.numeric(eb$feature_trace_fraction),
  posterior_theta_mean=as.numeric(eb$theta_mean),
  posterior_theta_variance=as.numeric(eb$theta_var),
  posterior_mean_contribution_observed=as.numeric(eb$mean_contribution_observed),
  posterior_uncertainty_contribution_observed=as.numeric(eb$uncertainty_contribution_observed),
  posterior_EB_contribution_observed=as.numeric(eb$contribution_observed),
  posterior_self_second_moment_observed=as.numeric(eb$self_second_moment_observed)
)
axis[, posterior_EB_fraction := posterior_EB_contribution_observed / eb$total_second_moment_observed]
axis[, posterior_mean_fraction := posterior_mean_contribution_observed / eb$total_mean_score_variance_observed]
axis[, enrichment_vs_natural_proteome_variance := posterior_EB_fraction/natural_proteome_variance_fraction]
axis[, enrichment_vs_projected_trace := posterior_EB_fraction/projected_feature_trace_fraction]

outdir <- file.path(cfg$PPC_AXES_OUTROOT,"empirical_bayes",code)
dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
fwrite(axis,file.path(outdir,"all_natural_PPC_contributions.tsv"),sep="\t")

# Compact first-10 + remainder summary.  The exact Euler contributions are
# additive by construction, including cross-axis terms split equally through
# the quadratic-form allocation.
J <- min(as.integer(cfg$MAX_PPC),P)
first <- copy(axis[PPC_number<=J])
rest <- data.table(
  code=code,
  PPC_number=NA_integer_,
  PPC=paste0("PPC",J+1,"+"),
  natural_proteome_variance_fraction=sum(axis[PPC_number>J]$natural_proteome_variance_fraction),
  projected_feature_trace_fraction=sum(axis[PPC_number>J]$projected_feature_trace_fraction),
  posterior_theta_mean=NA_real_,
  posterior_theta_variance=NA_real_,
  posterior_mean_contribution_observed=sum(axis[PPC_number>J]$posterior_mean_contribution_observed),
  posterior_uncertainty_contribution_observed=sum(axis[PPC_number>J]$posterior_uncertainty_contribution_observed),
  posterior_EB_contribution_observed=sum(axis[PPC_number>J]$posterior_EB_contribution_observed),
  posterior_self_second_moment_observed=sum(axis[PPC_number>J]$posterior_self_second_moment_observed)
)
rest[, posterior_EB_fraction := posterior_EB_contribution_observed/eb$total_second_moment_observed]
rest[, posterior_mean_fraction := posterior_mean_contribution_observed/eb$total_mean_score_variance_observed]
rest[, enrichment_vs_natural_proteome_variance := posterior_EB_fraction/natural_proteome_variance_fraction]
rest[, enrichment_vs_projected_trace := posterior_EB_fraction/projected_feature_trace_fraction]
compact <- rbindlist(list(first,rest),fill=TRUE)
fwrite(compact,file.path(outdir,"first10_plus_rest.tsv"),sep="\t")

# If the exact two-random PPC fits already exist, write the most useful direct
# comparison for PPC1-PPC10.
cmp <- copy(first)
cmp[, two_random_disease_fraction := NA_real_]
cmp[, two_random_H_PPC := NA_real_]
cmp[, two_random_H_total := NA_real_]
for (j in seq_len(J)) {
  f <- file.path(cfg$PPC_AXES_OUTROOT,"individual",code,sprintf("PPC%02d_vs_rest",j),"summary.tsv")
  if (file.exists(f)) {
    z <- fread(f)
    if (nrow(z)==1L) {
      cmp[PPC_number==j, `:=`(
        two_random_disease_fraction=as.numeric(z$disease_component_fraction[1]),
        two_random_H_PPC=as.numeric(z$H_PPC[1]),
        two_random_H_total=as.numeric(z$H_protein_total[1])
      )]
    }
  }
}
fwrite(cmp,file.path(outdir,"first10_comparison_to_two_random.tsv"),sep="\t")

summary <- data.table(
  code=code,
  model="full_K_single_REML_empirical_Bayes_posterior_spectral_diagnostic",
  interval=cfg$PRIMARY_INTERVAL,
  liability_model=cfg$PRIMARY_LIABILITY_MODEL,
  classic_PDV_liability=as.numeric(full_summary$PDV_liability),
  classic_PDV_observed=as.numeric(full_summary$PDV_observed),
  classic_V_random_observed=as.numeric(full_summary$V_random_observed),
  classic_V_kernel_scale_observed=as.numeric(eb$classic_kernel_scale_observed),
  EB_posterior_mean_score_variance_observed=eb$total_mean_score_variance_observed,
  EB_posterior_uncertainty_observed=eb$total_posterior_uncertainty_observed,
  EB_posterior_second_moment_variance_observed=eb$total_second_moment_observed,
  EB_PDV_observed_diagnostic=eb_pdv_observed,
  EB_PDV_liability_diagnostic=eb_pdv_liability,
  BLUP_mean_only_PDV_observed_diagnostic=mean_only_pdv_observed,
  BLUP_mean_only_PDV_liability_diagnostic=mean_only_pdv_liability,
  EB_total_over_classic_V_random=eb$total_second_moment_observed/as.numeric(full_summary$V_random_observed),
  PPC1_EB_fraction=axis[PPC_number==1,posterior_EB_fraction],
  PPC1_two_random_fraction=cmp[PPC_number==1,two_random_disease_fraction],
  PPC1_natural_proteome_variance_fraction=axis[PPC_number==1,natural_proteome_variance_fraction],
  first10_EB_fraction=sum(axis[PPC_number<=J]$posterior_EB_fraction),
  first10_natural_proteome_variance_fraction=sum(axis[PPC_number<=J]$natural_proteome_variance_fraction),
  projected_trace_sum=sum(axis$projected_feature_trace_fraction),
  EB_fraction_sum=sum(axis$posterior_EB_fraction),
  EB_allocation_error=eb$allocation_error,
  n_incident_0to10=as.integer(x$metadata$n_incident_0to10),
  scale=scale
)
fwrite(summary,file.path(outdir,"summary.tsv"),sep="\t")

saveRDS(list(
  spectral_mu=eb$mu_spectral,
  spectral_variance=eb$var_spectral,
  summary=summary,
  definition=paste(
    "Plug-in empirical-Bayes posterior decomposition conditional on the fitted",
    "single-component full-K REML covariance matrices; not a separate REML variance component."
  )
),file.path(outdir,"posterior_spectral.rds"),compress=FALSE)

writeLines(c(
  paste0("full_input=",normalizePath(input_file)),
  paste0("full_fit=",normalizePath(fit_file)),
  paste0("geometry=",normalizePath(geom_file)),
  "method=posterior second moment under fitted full-K random-effect model",
  "allocation=exact Euler allocation of E[theta' G theta | y] across frozen natural PPC columns",
  "important=exploratory diagnostic; EB_PDV_liability_diagnostic is not yet the manuscript primary PDV estimator",
  paste0("completed=",format(Sys.time(),"%Y-%m-%d %H:%M:%S %Z"))
),file.path(outdir,"provenance.txt"))
writeLines("complete",file.path(outdir,"COMPLETE"))

message("Finished full-K EB spectral diagnostic for ",code)
message("  classic PDV liability = ",signif(summary$classic_PDV_liability,6))
message("  EB diagnostic PDV liability = ",signif(summary$EB_PDV_liability_diagnostic,6))
message("  PPC1 EB fraction = ",signif(summary$PPC1_EB_fraction,6),
        "; two-random fraction = ",signif(summary$PPC1_two_random_fraction,6))
