#!/usr/bin/env Rscript
# ============================================================
# CANONICAL PSD REFERENCE FITTER: prepared low-rank REML input
# ============================================================
#
# This script contains no protein/PPC/phenotype preparation. It loads a generic
# model-ready RDS, fits the common low-rank REML likelihood, then dispatches to
# bivariate or temporal post-processing based on metadata$model_type.

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2L)
  stop("Usage: Rscript model/run_psd_lowrank_reml.R config.R /path/model_input.rds")

config_file <- normalizePath(args[1])
input_file <- normalizePath(args[2])
e <- new.env(parent=baseenv()); sys.source(config_file, envir=e); cfg <- as.list(e)

this_file <- sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
here <- cfg$PACKAGE_ROOT
source(file.path(here, "core", "model", "lowrank_multivariate_reml.R"))
source(file.path(here, "core", "model", "liability_scale.R"))

x <- readRDS(input_file)
validate_multivariate_input(x)
meta <- x$metadata
if (is.null(meta$model_type)) stop("Model input is missing metadata$model_type")
if (is.null(meta$liability_scales)) stop("Model input is missing metadata$liability_scales")

fit <- fit_multivariate_lowrank_reml(x, maxit=cfg$MULTIVARIATE_MAXIT)

analysis_root <- meta$analysis_root
if (is.null(analysis_root) || !nzchar(analysis_root)) {
  analysis_root <- if (meta$k == 0L && meta$mode == "full") {
    if (identical(meta$model_type, "bivariate")) cfg$PDV_PRIMARY_ROOT else cfg$TEMPORAL_BROAD_WINDOW_ROOT
  } else {
    cfg$PPC_PRIMARY_ROOT
  }
}
outdir <- file.path(
  analysis_root, "model_fits", meta$code,
  sprintf("%s_%s_k%02d", meta$model_type, meta$mode, meta$k)
)
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
saveRDS(fit, file.path(outdir,"fit.rds"))
fwrite(as.data.table(fit$optimizer_starts), file.path(outdir,"optimizer_starts.tsv"), sep="\t")

# Always save the fitted covariance matrices in a simple long table.
trait_names <- meta$traits
covtab <- rbindlist(lapply(seq_along(trait_names), function(i) {
  rbindlist(lapply(seq_along(trait_names), function(j) data.table(
    trait1=trait_names[i], trait2=trait_names[j],
    Sigma_P_kernel_scale=fit$Sigma_P[i,j],
    Sigma_E=fit$Sigma_E[i,j]
  )))
}))
fwrite(covtab, file.path(outdir,"covariance_matrices.tsv"), sep="\t")

if (identical(meta$model_type, "bivariate")) {
  contrast <- meta$contrasts$incident_0to10
  tab <- summarize_liability_scale(
    fit, meta, meta$liability_scales,
    contrast=contrast,
    interval=meta$primary_interval,
    primary_liability_model=meta$primary_liability_model
  )
  tab <- as.data.table(tab)
  primary <- tab[is_primary == TRUE]
  if (nrow(primary) != 1L) stop("Expected exactly one primary bivariate liability row")

  front <- c("code","model_type","k","mode","interval","liability_model",
             "fit_ok","convergence","nll","PDV_liability","pi2","PDV_observed",
             "V_random_observed","V_fixed_bias_corrected_observed","V_residual_observed",
             "scale","scale_valid")
  front <- front[front %in% names(primary)]
  setcolorder(primary, c(front, setdiff(names(primary), front)))
  fwrite(primary, file.path(outdir,"summary.tsv"), sep="\t")
  fwrite(tab, file.path(outdir,"liability_summary.tsv"), sep="\t")
  obs <- as.data.table(c(list(code=meta$code, model_type=meta$model_type, k=meta$k, mode=meta$mode),
                         observed_contrast_components(fit, meta, contrast)))
  fwrite(obs, file.path(outdir,"observed_components.tsv"), sep="\t")
  message("Primary 0-10 y PDV (pi2): ", format(primary$PDV_liability, digits=6))

} else if (identical(meta$model_type, "trivariate")) {
  tt <- summarize_temporal_trivariate(
    fit, meta, meta$liability_scales,
    early_interval=cfg$TEMPORAL_EARLY_INTERVAL,
    late_interval=cfg$TEMPORAL_LATE_INTERVAL,
    primary_liability_model=cfg$PRIMARY_LIABILITY_MODEL
  )
  early <- as.data.table(tt$early)
  late <- as.data.table(tt$late)
  temporal <- as.data.table(tt$temporal)
  early[, window := "early_0to5"]
  late[, window := "late_5to10"]
  liability_windows <- rbindlist(list(early, late), fill=TRUE)
  primary_windows <- liability_windows[is_primary == TRUE]
  if (nrow(primary_windows) != 2L)
    stop("Expected one primary liability row for each temporal window")

  # One compact row for downstream Fig. 5 collection.
  e <- primary_windows[window == "early_0to5"]
  l <- primary_windows[window == "late_5to10"]
  summary <- data.table(
    code=meta$code,
    model_type="trivariate",
    k=meta$k,
    mode=meta$mode,
    fit_ok=fit$fit_ok,
    convergence=fit$convergence,
    nll=fit$nll,
    PDV_0to5=e$PDV_liability,
    PDV_5to10=l$PDV_liability,
    pi2_0to5=e$pi2,
    pi2_5to10=l$pi2,
    PDV_observed_0to5=e$PDV_observed,
    PDV_observed_5to10=l$PDV_observed,
    r_P_early_late=temporal$r_P_early_late,
    protein_covariance_early_late_observed=temporal$protein_covariance_early_late_observed
  )
  fwrite(summary, file.path(outdir,"summary.tsv"), sep="\t")
  fwrite(liability_windows, file.path(outdir,"liability_summary.tsv"), sep="\t")
  fwrite(temporal, file.path(outdir,"temporal_components.tsv"), sep="\t")
  message("Temporal PDV 0-5 y: ", format(summary$PDV_0to5, digits=6),
          "; 5-10 y: ", format(summary$PDV_5to10, digits=6),
          "; r_P: ", format(summary$r_P_early_late, digits=6))
} else {
  stop("Unknown model_type: ", meta$model_type)
}

writeLines(c(
  paste0("model_input=", input_file),
  paste0("model_script=", normalizePath(file.path(here,"core","model","lowrank_multivariate_reml.R"))),
  paste0("liability_script=", normalizePath(file.path(here,"core","model","liability_scale.R"))),
  paste0("model_type=", meta$model_type),
  paste0("completed=", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"))
), file.path(outdir,"provenance.txt"))
message("Wrote fit: ", outdir)
