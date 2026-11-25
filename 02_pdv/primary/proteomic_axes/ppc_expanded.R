# 1. Use the same input and calibration functions as primary PDV.
source(file.path(Sys.getenv("CANONICAL_PAPER_ROOT"), "workflow/secondary/medication_adjustment/common.R"))
core_root <- Sys.getenv("CANONICAL_PAPER_ROOT")
original_inputs <- inputs
original_calibration <- calibrate
for (name in c("kernel_trace.R", "liability_scale.R", "hybrid_fixed_ppc_decomposition.R")) {
  source(file.path(core_root, "core", "model", name))
}
source("design.R")
stopifnot(identical(inputs, original_inputs), identical(calibrate, original_calibration))
config_env <- new.env(parent = baseenv())
sys.source(file.path(core_root, "config.R"), config_env)
config <- as.list(config_env)
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
mode <- args[1]
code <- args[2]
a <- inputs()
members <- fread("selected_pooled_class_members.tsv", data.table = FALSE)
stopifnot(code %in% a$codes)
replicate_id <- as.integer(Sys.getenv("PPC_REPLICATE", unset = "0"))
stopifnot(replicate_id %in% 0:50)
keep <- which(replicate_id == 0L | a$group != replicate_id)
root <- "02_pdv/primary/proteomic_axes"
dir.create(file.path(root, "results"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(root, "fits"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(root, "pilots"), recursive = TRUE, showWarnings = FALSE)
dest <- file.path(root, "results", sprintf("%s_%02d.tsv", code, replicate_id))
if (file.exists(dest) && mode != "pilot") quit(save = "no")

# These are the same frozen natural-PPC feature columns used by the canonical fit.  Their
# original ordinary-covariate projection is harmless because the expanded design contains that
# entire original covariate span.
geometry_dir <- dirname(a$d$files$analysis_geometry)
natural <- readRDS(file.path(geometry_dir, "natural_feature_matrix.rds"))
stopifnot(identical(as.character(natural$eid), as.character(a$eid)))
# 2. Freeze the natural PPC directions; re-estimate their disease components.
fixed_scores <- natural$F[, 1:10, drop = FALSE]
rm(natural)
gc()

# 3. Fit ten PPCs as fixed effects and the remaining proteome as random.  The bias-corrected
# axis contributions and random remainder share a total.
fit_ppcs <- function(g, raw, scores, factor) {
  stopifnot(nrow(raw) == nrow(scores), ncol(scores) == 10L, is.finite(factor), factor > 0)
  Y <- raw[, c(1, 3), drop = FALSE]
  colnames(Y) <- c("C0", "C10")
  A <- crossprod(g$U, qr.resid(g$qrC, scores))
  stopifnot(qr(A)$rank == 10L)
  Q <- qr.Q(qr(A))
  traces <- kernel_trace_components(g$lambda, A, Q, g$ne, "fixed_addback")
  input <- input_y(g, Y)
  input$A_removed <- A
  input$Q_fixed <- Q
  input$metadata$traits <- colnames(Y)
  input$metadata$n_eff <- g$ne
  input$metadata$k <- 10L
  input$metadata$mode <- "fixed_addback"
  input$metadata$kernel_trace_remainder <- traces$remainder
  fit <- fit_multivariate_lowrank_reml(input, maxit = config$PPC_AXES_ADDBACK_MAXIT)
  stopifnot(isTRUE(fit$fit_ok))
  contrast <- c(-1, 1)
  observed <- observed_contrast_components(fit, input$metadata, contrast)
  decomposition <- hybrid_fixed_ppc_decomposition(fit, A, contrast, g$ne)
  total <- observed$V_random_observed + decomposition$corrected_total
  stopifnot(is.finite(total), total > 0, abs(sum(decomposition$corrected_axis) - decomposition$corrected_total) <
    1e-08)
  component <- c(decomposition$corrected_axis, cumsum(decomposition$corrected_axis)[c(1, 5, 10)],
    total)
  result <- data.table(code = code, replicate = replicate_id, liability_model = "all_fixed_effects",
    metric = c(paste0("PPC", 1:10), paste0("cumulative_PPC1_", c(1, 5, 10)), "hybrid_total"),
    raw_variance = component, PDV = factor * component, fraction_of_protein = component/total,
    liability_factor = factor, n_incident = sum(raw[, 3] - raw[, 1]), N = nrow(raw), fit_ok = TRUE)
  list(result = result, fit = fit, decomposition = decomposition, traces = traces)
}

if (mode == "pilot") {
  stopifnot(replicate_id == 0L)
  old <- readRDS(file.path(geometry_dir, "spectral_basis.rds"))
  stopifnot(identical(as.character(old$eid), as.character(a$eid)))
  old_geometry <- list(U = old$U, lambda = old$lambda, qrC = qr(a$C), ne = old$n_eff, n_perp = old$n_perp)
  old_factor <- calibrate(a, 0L, code, rep(TRUE, length(a$eid)))$factor
  control <- fit_ppcs(old_geometry, a$Y[[code]], fixed_scores, old_factor)
  reference <- fread(file.path(config$PPC_AXES_OUTROOT, "hybrid_default", code, "summary.tsv"))
  # Compare original observed components before applying the current calibration.  The saved
  # reference liability column predates the calibration update.
  reference_recalibrated <- (reference$V_random_remainder_observed + reference$V_fixed_PPC1_J_bias_corrected_observed) *
    old_factor
  delta <- control$result[metric == "hybrid_total", PDV] - reference_recalibrated
  fwrite(data.table(code = code, original_reference = reference_recalibrated, archived_liability_reference = reference$hybrid_total_PDV_liability,
    reproduced = control$result[metric == "hybrid_total", PDV], difference = delta, original_factor = old_factor,
    reference_random = reference$V_random_remainder_observed, reproduced_random = control$result[metric ==
      "hybrid_total", raw_variance] - control$decomposition$corrected_total, reference_fixed = reference$V_fixed_PPC1_J_bias_corrected_observed,
    reproduced_fixed = control$decomposition$corrected_total), file.path(root, "pilots", paste0(code,
    "_original_control.tsv")), sep = "\t")
  saveRDS(control, file.path(root, "pilots", paste0(code, "_original_control.rds")), compress = FALSE)
  stopifnot(length(delta) == 1L, is.finite(delta), abs(delta) < 1e-05, abs(control$result[metric ==
    "hybrid_total", raw_variance] - control$decomposition$corrected_total - reference$V_random_remainder_observed) <
    1e-08, abs(control$decomposition$corrected_total - reference$V_fixed_PPC1_J_bias_corrected_observed) <
    1e-08)
  rm(old, old_geometry, control)
  gc()
}

expanded <- expanded_design(a, members, code, fit_rows = keep)
C <- expanded$C[keep, , drop = FALSE]
raw <- a$Y[[code]][keep, , drop = FALSE]
point_scale <- fread(file.path("02_pdv/primary/disease_fits", sprintf("%s_%02d.tsv", code, replicate_id)))
stopifnot(nrow(point_scale) == 1L, point_scale$n_incident == sum(raw[, 3] - raw[, 1]))
X <- readRDS(a$d$files$canonical_X)
F <- X[a$d$canonical_row_index[keep], , drop = FALSE]/sqrt(a$d$full_kernel_denominator)
rm(X)
gc()
g <- geometry(F, C)
rm(F)
gc()
answer <- fit_ppcs(g, raw, fixed_scores[keep, , drop = FALSE], point_scale$full_factor)
fwrite(answer$result, paste0(dest, ".tmp"), sep = "\t")
stopifnot(file.rename(paste0(dest, ".tmp"), dest))
saveRDS(list(fit = answer$fit, decomposition = answer$decomposition, traces = answer$traces, code = code,
  replicate = replicate_id, covariates = colnames(C), liability_factor = point_scale$full_factor,
  axis_definition = "frozen unresidualized natural protein PCs", estimator = "canonical fixed-PPC plus PSD random-remainder hybrid"),
  file.path(root, "fits", sprintf("%s_%02d.rds", code, replicate_id)), compress = FALSE)
cat("Completed PPC decomposition:", code, "replicate", replicate_id, "\n")
