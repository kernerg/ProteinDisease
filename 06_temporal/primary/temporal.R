# Fit the early, late and baseline disease coordinates jointly. Report interval-specific PDV
# and the cross-interval correlation using the temporal calibration workflow.

source(file.path(Sys.getenv("PD_EXPANDED_CODE_ROOT", unset = Sys.getenv("PD_EXPANDED_CODE_ROOT")),
  "shared/legacy_helpers/temporal_core.R"))
source(file.path(Sys.getenv("PD_EXPANDED_CODE_ROOT", unset = Sys.getenv("PD_EXPANDED_CODE_ROOT")),
  "shared/legacy_helpers/liability_scale_temporal.R"))
source(file.path(Sys.getenv("PD_EXPANDED_CODE_ROOT", unset = Sys.getenv("PD_EXPANDED_CODE_ROOT")),
  "shared/legacy_helpers/rp_mapping.R"))
temporal_threshold_calibration <- calibrate
source(file.path(Sys.getenv("CANONICAL_PAPER_ROOT"), "workflow/secondary/medication_adjustment/common.R"))
source("design.R")
source("calibration.R")
calibrate <- temporal_threshold_calibration
stopifnot(identical(names(formals(calibrate)), c("probs", "R", "Q")))
a <- inputs()
m <- fread("selected_pooled_class_members.tsv", data.table = FALSE)
X <- readRDS(a$d$files$canonical_X)
F <- X[a$d$canonical_row_index, , drop = FALSE]/sqrt(a$d$full_kernel_denominator)
rm(X)
gc()
codes <- readLines("fold_jobs/codes.txt")
stopifnot(length(codes) == 125L, setequal(codes, a$codes))
dir.create("06_temporal/primary/interval_components", showWarnings = FALSE)
run <- function(cd, b) {
  dest <- file.path("06_temporal/primary/interval_components", sprintf("%s_%02d.tsv", cd, b))
  if (file.exists(dest))
    return(invisible(NULL))
  keep <- which(b == 0L | a$group != b)
  d <- expanded_design(a, m, cd, fit_rows = keep)
  C <- d$C[keep, , drop = FALSE]
  raw <- a$Y[[cd]][keep, , drop = FALSE]
  colnames(raw) <- c("C0", "C5", "C10")
  dt <- as.data.table(raw)
  dt[, AGE := C[, "AGE"]]
  af <- fit_age_linear_temporal_model(raw[, 1], raw[, 2], raw[, 3], C[, "AGE"])
  cal <- fit_age_quadratic_threshold(raw, C, d$age_center, af)
  sc <- as.data.table(interval_factors(raw, cal$b))
  sc[, `:=`(sample_fraction = p, scale = factor * p * (1 - p), liability_model = "all_fixed_effects",
    scale_valid = TRUE)]
  sc[, interval := c("prevalent", "0-5 years", "5-10 years", "0-10 years")]
  g <- geometry(F[keep, , drop = FALSE], C)
  inp <- input_y(g, raw)
  inp$metadata$traits <- colnames(raw)
  fit <- fit_trivariate_unbounded_lowrank_reml(inp, maxit = 4000L)
  stopifnot(isTRUE(fit$fit$fit_ok), identical(colnames(fit$input_interval$Z), c("D0_5", "D5_10",
    "C0")))
  kt <- sum(g$lambda)/g$ne
  h <- diag(fit$fit$Sigma_P) * kt * sc$factor[c(2, 3, 1)]
  # Sum early and late protein variances, including their covariance, before converting the
  # full incident contrast with its own liability factor.
  full_interval_PDV <- sum(fit$fit$Sigma_P[1:2, 1:2]) * kt * sc$factor[4]
  stopifnot(all(is.finite(h)), is.finite(full_interval_PDV))
  cor <- tryCatch({
    if (any(h[1:2] < 1e-04 | h[1:2] >= 1))
      stop("Unbounded interval PDV outside correction eligibility")
    CALIBRATION <<- make_calibration(dt, C, "all_fixed_effects")
    z <- final_one_step(fit$input_interval, fit$psd_fit, dt, sc, kt, "all_fixed_effects", "three_component",
      0)
    if (!isTRUE(z$passed))
      stop("Quadrature check failed")
    list(r = z$corrected_one_step, status = "passed")
  }, error = function(e) list(r = NA_real_, status = conditionMessage(e)))
  fwrite(data.table(code = cd, replicate = b, n_incident = sum(raw[, 3] - raw[, 1]), early = h[1],
    late = h[2], full_interval_PDV = full_interval_PDV, rP = cor$r, rP_status = cor$status),
    paste0(dest, ".tmp"), sep = "\t")
  stopifnot(file.rename(paste0(dest, ".tmp"), dest))
}
args <- commandArgs(TRUE)
if (args[1] == "pilot") {
  run(c("E11", "N18", "I10")[as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))], 0L)
} else {
  first <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID")) * 10L
  for (j in seq.int(first, min(first + 9L, 6374L))) run(codes[j%%125L + 1L], j%/%125L)
}
