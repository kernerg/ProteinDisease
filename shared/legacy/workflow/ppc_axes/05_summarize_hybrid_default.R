#!/usr/bin/env Rscript
# ============================================================
# PPC fixed-addback architecture summary for one disease
# ============================================================
#
# PPC ARCHITECTURE MODEL
#   PPC1,...,PPCJ as separate fixed effects
#   + K_(>J) as one random protein component,
# where J = config MAX_PPC (10 in the current package).
#
# The fitted model itself is the existing cumulative fixed-addback fit at k=J.
# This script does NOT refit anything.  It maps the fixed-effect coefficients
# back to the frozen natural PPC axes and writes a coherent decomposition of:
#   * PPC1,...,PPCJ individual bias-corrected contributions;
#   * cumulative PPC1:k additive contributions;
#   * the random PPC>(J) remainder;
#   * total hybrid PDV.
#
# Exact Euler allocation is used for individual/cumulative decomposition so
# cross-axis terms caused by covariate projection are allocated additively and
# the contributions sum exactly to the fixed-PPC total.

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript ppc_axes/05_summarize_hybrid_default.R config.R ICD")
}

config_file <- normalizePath(args[1])
code <- as.character(args[2])
e <- new.env(parent=baseenv()); sys.source(config_file,envir=e); cfg <- as.list(e)
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])
package_root <- dirname(dirname(dirname(normalizePath(this_file))))
source(file.path(package_root,"core", "model","lowrank_multivariate_reml.R"))
source(file.path(package_root,"core", "model","hybrid_fixed_ppc_decomposition.R"))

need <- function(f) { if (!file.exists(f)) stop("Missing required file: ",f); f }
J <- as.integer(cfg$MAX_PPC)
base_file <- need(file.path(cfg$PDV_PRIMARY_BIVARIATE_INPUT_ROOT,code,"bivariate_full_k00.rds"))
full_summary_file <- need(file.path(cfg$PDV_PSD_CONSTRAINED_REFERENCE_ROOT,"model_fits",code,"bivariate_full_k00","summary.tsv"))
geom_file <- need(file.path(cfg$INPUT_BUILD_ROOT,"04_analysis_geometry","geometry.rds"))
hybrid_dir <- file.path(cfg$PPC_AXES_OUTROOT,"cumulative",code,sprintf("k%02d",J),"fixed_addback")
hybrid_fit_file <- need(file.path(hybrid_dir,"fit.rds"))
hybrid_summary_file <- need(file.path(hybrid_dir,"summary.tsv"))

base <- readRDS(base_file)
g <- readRDS(geom_file)
fit <- readRDS(hybrid_fit_file)
full_summary <- fread(full_summary_file)
hybrid_summary <- fread(hybrid_summary_file)

if (!isTRUE(fit$fit_ok)) stop("Hybrid k=",J," fit is invalid for ",code)
if (fit$fixed_rank != J || fit$removed_rank != J)
  stop("Hybrid fit rank contract failed")
if (nrow(full_summary)!=1L || nrow(hybrid_summary)!=1L)
  stop("Expected one-row full and PPC fixed-addback summaries")

contrast <- as.numeric(base$metadata$contrasts$incident_0to10)
A <- g$Aall[,seq_len(J),drop=FALSE]
dec <- hybrid_fixed_ppc_decomposition(
  fit=fit,
  A=A,
  contrast=contrast,
  n_eff=as.numeric(base$metadata$n_eff),
  qr_tolerance=max(cfg$EIGEN_TOLERANCE,sqrt(.Machine$double.eps))
)

# The decomposition must reproduce the fixed-effect contribution already
# reported by the validated liability post-processing exactly up to rounding.
V_fixed_reported <- as.numeric(hybrid_summary$V_fixed_bias_corrected_observed)
tol <- 1e-8 * max(1,abs(V_fixed_reported),abs(dec$corrected_total))
if (!is.finite(V_fixed_reported) || abs(dec$corrected_total-V_fixed_reported) > tol) {
  stop(
    "Natural-PPC decomposition does not reproduce reported fixed variance: ",
    "decomposed=",format(dec$corrected_total,digits=16),
    "; reported=",format(V_fixed_reported,digits=16)
  )
}
if (abs(dec$allocation_error) > tol)
  stop("Hybrid natural-PPC additive allocation does not sum to total")

Vr <- as.numeric(hybrid_summary$V_random_observed)
Vf <- V_fixed_reported
Ve <- as.numeric(hybrid_summary$V_residual_observed)
scale <- as.numeric(hybrid_summary$scale)
den <- Vr + Vf + Ve
Vp <- Vr + Vf
if (!all(is.finite(c(Vr,Vf,Ve,scale,den,Vp))) || den<=0 || Vp<=0)
  stop("Invalid hybrid variance bookkeeping")

liab_component <- function(v) scale * v / den

outdir <- file.path(cfg$PPC_AXES_OUTROOT,"hybrid_default",code)
dir.create(outdir,recursive=TRUE,showWarnings=FALSE)

axis <- data.table(
  code=code,
  PPC_number=seq_len(J),
  PPC=paste0("PPC",seq_len(J)),
  natural_proteome_variance_fraction=as.numeric(g$variance$variance_fraction[seq_len(J)]),
  projected_trace_fraction=as.numeric(diag(dec$natural_covariance)),
  natural_fixed_effect=as.numeric(dec$natural_beta),
  fixed_variance_raw_observed=as.numeric(dec$raw_axis),
  fixed_variance_noise_correction_observed=as.numeric(dec$noise_axis),
  fixed_variance_bias_corrected_observed=as.numeric(dec$corrected_axis)
)
axis[, PDV_liability_contribution := liab_component(fixed_variance_bias_corrected_observed)]
axis[, fraction_of_hybrid_protein_component := fixed_variance_bias_corrected_observed / Vp]
axis[, enrichment_vs_natural_proteome_variance :=
       fraction_of_hybrid_protein_component / natural_proteome_variance_fraction]
axis[, enrichment_vs_projected_trace :=
       fraction_of_hybrid_protein_component / projected_trace_fraction]
fwrite(axis,file.path(outdir,"individual_PPC_contributions.tsv"),sep="\t")

cum <- data.table(
  code=code,
  k=seq_len(J),
  cumulative_natural_proteome_variance_fraction=
    cumsum(as.numeric(g$variance$variance_fraction[seq_len(J)])),
  cumulative_projected_trace_fraction=cumsum(as.numeric(diag(dec$natural_covariance))),
  cumulative_additive_fixed_variance_raw_observed=as.numeric(dec$additive_cumulative_raw),
  cumulative_additive_fixed_variance_noise_correction_observed=as.numeric(dec$additive_cumulative_noise),
  cumulative_additive_fixed_variance_bias_corrected_observed=as.numeric(dec$additive_cumulative_corrected),
  partial_score_variance_raw_observed=as.numeric(dec$partial_score_raw),
  partial_score_variance_noise_correction_observed=as.numeric(dec$partial_score_noise),
  partial_score_variance_bias_corrected_observed=as.numeric(dec$partial_score_corrected)
)
cum[, cumulative_additive_PDV_liability_contribution :=
      liab_component(cumulative_additive_fixed_variance_bias_corrected_observed)]
cum[, cumulative_additive_fraction_of_hybrid_protein_component :=
      cumulative_additive_fixed_variance_bias_corrected_observed / Vp]
cum[, cumulative_additive_enrichment_vs_natural_proteome_variance :=
      cumulative_additive_fraction_of_hybrid_protein_component /
      cumulative_natural_proteome_variance_fraction]
cum[, partial_score_PDV_liability_contribution :=
      liab_component(partial_score_variance_bias_corrected_observed)]
cum[, partial_score_fraction_of_hybrid_protein_component :=
      partial_score_variance_bias_corrected_observed / Vp]
fwrite(cum,file.path(outdir,"cumulative_PPC_contributions.tsv"),sep="\t")

summary <- data.table(
  code=code,
  model=paste0("PPC1-",J,"_fixed_plus_PPC",J+1,"plus_random_remainder"),
  interval=as.character(cfg$PRIMARY_INTERVAL),
  liability_model=as.character(cfg$PRIMARY_LIABILITY_MODEL),
  J_fixed=J,
  classic_full_PDV_liability=as.numeric(full_summary$PDV_liability),
  hybrid_total_PDV_liability=as.numeric(hybrid_summary$PDV_liability),
  hybrid_random_remainder_PDV_liability=liab_component(Vr),
  hybrid_fixed_PPC1_J_PDV_liability=liab_component(Vf),
  hybrid_total_vs_classic_full=as.numeric(hybrid_summary$PDV_liability)/as.numeric(full_summary$PDV_liability),
  hybrid_random_remainder_fraction_of_protein_component=Vr/Vp,
  hybrid_fixed_PPC1_J_fraction_of_protein_component=Vf/Vp,
  V_random_remainder_observed=Vr,
  V_fixed_PPC1_J_raw_observed=as.numeric(hybrid_summary$V_fixed_raw_observed),
  V_fixed_PPC1_J_noise_correction_observed=as.numeric(hybrid_summary$V_fixed_noise_correction_observed),
  V_fixed_PPC1_J_bias_corrected_observed=Vf,
  V_residual_observed=Ve,
  fixed_allocation_sum_observed=sum(axis$fixed_variance_bias_corrected_observed),
  fixed_allocation_error_observed=sum(axis$fixed_variance_bias_corrected_observed)-Vf,
  n_incident_0to10=as.integer(base$metadata$n_incident_0to10),
  scale=scale,
  fit_ok=isTRUE(fit$fit_ok)
)
fwrite(summary,file.path(outdir,"summary.tsv"),sep="\t")

writeLines(c(
  paste0("hybrid_fit=",normalizePath(hybrid_fit_file)),
  paste0("hybrid_summary=",normalizePath(hybrid_summary_file)),
  paste0("J_fixed=",J),
  "primary_model=PPC1:J fixed effects + exact PPC>(J) random remainder kernel",
  "individual_allocation=exact Euler allocation of bias-corrected fixed-score quadratic form in frozen natural PPC coordinates",
  "cumulative_additive=cumulative sum of additive natural-PPC contributions from the single J-fixed fit",
  "partial_score_QC=literal variance of PPC1:k partial fixed score conditional on all J fixed PPCs",
  "no_clipping=finite-sample bias-corrected contributions may be negative",
  paste0("completed=",format(Sys.time(),"%Y-%m-%d %H:%M:%S %Z"))
),file.path(outdir,"provenance.txt"))
writeLines("complete",file.path(outdir,"COMPLETE"))

message("Finished PPC fixed-addback summary for ",code)
message("  classic full-K PDV = ",signif(summary$classic_full_PDV_liability,6))
message("  hybrid total PDV = ",signif(summary$hybrid_total_PDV_liability,6))
message("  PPC1 hybrid fraction = ",signif(axis[PPC_number==1,fraction_of_hybrid_protein_component],6))
message("  PPC1-",J," fixed fraction = ",signif(summary$hybrid_fixed_PPC1_J_fraction_of_protein_component,6))
