#!/usr/bin/env Rscript
# Production algorithm retained; only code/input/output locations are changed.  Run in a
# compute allocation after tools/configure.sh and package initialization.
source(file.path(Sys.getenv("PD_EXPANDED_CODE_ROOT"), "shared/section_paths.R"))
pd_require_compute()
pd_work_directory("04_prediction/secondary/recalibrated_hybrid")
# Learn the clinical + BLUP+FE combination using honest inner-held-out scores.  Original outer
# protein fits, participants and K choices remain unchanged.
suppressPackageStartupMessages(library(data.table))
stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
base <- pd_results
result_root <- pd_result_file("04_prediction/secondary/recalibrated_hybrid")
czroot <- pd_result_file("04_prediction/secondary/refitted_CZ_panels")
codes <- fread(file.path(czroot, "tasks.tsv"))$code
id <- as.integer(commandArgs(TRUE)[1])
stopifnot(id %in% seq_along(codes))
code <- codes[id]
output_file <- file.path(result_root, "fits", paste0(code, ".rds"))
if (file.exists(output_file)) quit(save = "no", status = 0)
PACKAGE_ROOT <- pd_code_file("shared/legacy")
source(file.path(PACKAGE_ROOT, "config.R"))
source(pd_code_file("shared/design.R"))
a <- readRDS(pd_result_file("shared/intermediates/analysis_bundle.rds"))
members <- fread(pd_members_file(), data.table = FALSE)
o <- readRDS(file.path(pd_results, "04_prediction/primary/crossfit/model_inputs", code, "baseline_incident_C0_C10.rds"))
C <- o$C
y <- o$D0_10
fold <- as.integer(o$fold)
N <- length(y)
stopifnot(identical(as.character(o$eid), as.character(a$eid)), identical(fold, as.integer(a$fold)),
  all(y == a$Y[[code]][, 3] - a$Y[[code]][, 1]), isTRUE(all.equal(unname(C), unname(expanded_design(a,
    members, code)$C), tolerance = 1e-12)))
X0 <- readRDS(o$canonical_X)
X <- X0[o$canonical_row_index, , drop = FALSE]
rm(X0)
gc()
d <- list(Y_cumulative = o$Y_cumulative, full_kernel_denominator = o$kernel_denominator, eid = o$eid)
SHARED_FULL_PROTEOME_FOLD_SPECTRA_ROOT <- file.path(pd_results, "shared/protein_spectra", code)
existing <- file.path(pd_results, "04_prediction/secondary/external_scores/fits", code)
# Existing calibration scores for the five PRS diseases used the identical input design and
# extra CV level. Read those instead of refitting them.
reuse <- all(file.exists(file.path(existing, paste0("calibration_outer_", 1:5, ".rds"))))
out <- if (reuse) existing else file.path(result_root, "inner_scores", code)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
# This established helper excludes both outer-test and inner-validation outcomes from training
# and selects K within an additional CV level.
source(pd_code_file("04_prediction/secondary/external_scores/inner_scores.R"))
# Diagnostic only: expose dimensions if the likelihood stops being scalar.
fb <- paste(deparse(body(fit_multivariate_lowrank_reml)), collapse = "\n")
fb <- sub("if (!is.finite(value))", "if(length(value)!=1L) stop(paste(\"NLL_DIMENSIONS\", \"value\",length(value),\"perp\",length(perp),\"logdet\",length(op$logdet),\"quad\",length(quad),\"n_eff\",length(n_eff),\"m\",length(m),\"pfix\",length(pfix),\"Vy\",paste(dim(Vy),collapse=\"x\"),\"y\",length(y))); if (!is.finite(value))",
  fb, fixed = TRUE)
body(fit_multivariate_lowrank_reml) <- parse(text = fb)[[1]]

p <- fread(file.path(pd_results, "04_prediction/primary/crossfit/fits", code, "crossfit_predictions.tsv.gz"),
  colClasses = list(character = "eid"))
pi <- match(as.character(o$eid), p$eid)
stopifnot(!anyNA(pi), identical(fold, as.integer(p$fold[pi])), all(p$D0_10[pi] == y))
H <- p$score_hybrid[pi]
bcols <- grepl("^(AGE|AGE2|BMI)$|^SEX|^SMOKING_STATUS|^ALCOHOL_DRINKER_STATUS|^target_", colnames(C)) |
  vapply(seq_len(ncol(C)), function(j) all(C[, j] == 1), logical(1))
B <- C[, bcols, drop = FALSE]
stopifnot(!any(grepl("BLOOD_PC", colnames(B))))
ols <- function(A, v) {
  b <- qr.coef(qr(A), v)
  b[is.na(b)] <- 0
  b
}
pred <- rep(NA_real_, N)
training <- list()
choices <- list()
for (f in sort(unique(fold))) {
  train <- which(fold != f)
  test <- which(fold == f)
  inner <- inner_for_outer(f)
  score <- inner$scores[, "HYBRID"]
  stopifnot(all(is.finite(score[train])), all(is.na(score[test])))
  stopifnot(all(!vapply(strsplit(inner$choices$training_folds, ";", fixed = TRUE), function(fs) as.character(f) %in%
    fs, logical(1))))
  beta <- ols(cbind(B[train, , drop = FALSE], protein_score = score[train]), y[train])
  pred[test] <- drop(cbind(B[test, , drop = FALSE], protein_score = H[test]) %*% beta)
  training[[as.character(f)]] <- data.table(code = code, fold = f, term = names(beta), beta = as.numeric(beta),
    reused_inner_scores = reuse)
  choices[[as.character(f)]] <- inner$choices
}
stopifnot(all(is.finite(pred)))
dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
saveRDS(list(code = code, eid = o$eid, fold = fold, y = y, pred = pred, training = training, inner_choices = choices,
  reused_inner_scores = reuse), paste0(output_file, ".tmp"), compress = FALSE)
stopifnot(file.rename(paste0(output_file, ".tmp"), output_file))
fwrite(rbindlist(training), file.path(result_root, "fits", paste0(code, "_combination_coefficients.tsv")),
  sep = "\t")
message("PASS honest BLUP+FE recalibration: ", code, "; existing inner scores reused=", reuse)
