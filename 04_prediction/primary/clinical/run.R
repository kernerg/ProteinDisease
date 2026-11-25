# Fit clinical-only, clinical plus BLUP+FE and clinical plus the published sparse score. The
# comparison shares a clinical design and held-out fold map.

suppressPackageStartupMessages(library(data.table))
stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
source("design.R")
source(file.path(Sys.getenv("PD_EXPANDED_CODE_ROOT"), "shared/marginal_interval_prediction.R"))
e <- new.env(parent = baseenv())
sys.source(file.path(Sys.getenv("CANONICAL_PAPER_ROOT"), "config.R"), e)
cfg <- as.list(e)
a <- readRDS(Sys.getenv("PD_ANALYSIS_BUNDLE"))
members <- fread("selected_pooled_class_members.tsv", data.table = FALSE)
reference <- fread(file.path(Sys.getenv("PD_SOURCE_ROOT"), "published_scores/cz_matched_diseases.tsv"))
codes <- sort(reference$code)
stopifnot(length(codes) == 26L, !anyDuplicated(codes), all(codes %in% a$codes), file.exists("02_pdv/primary/VALIDATED"))
out <- "04_prediction/primary/clinical_comparison"
dir.create(file.path(out, "fits"), recursive = TRUE, showWarnings = FALSE)
score_root <- "04_prediction/secondary/published_sparse_scores/model_level"
files <- list.files(score_root, pattern = "^score_[0-9]+[.]rds$", full.names = TRUE)
stopifnot(length(files) >= 26L)
scores <- lapply(files, readRDS)
X0 <- readRDS(a$d$files$canonical_X)
X <- X0[a$d$canonical_row_index, , drop = FALSE]
rm(X0)
gc()
ids <- as.character(a$eid)
fold <- as.integer(a$fold)
ols <- function(A, y) {
  q <- qr(A)
  beta <- qr.coef(q, y)
  beta[is.na(beta)] <- 0
  list(beta = beta, rank = q$rank)
}
metric <- function(y, pred) drop(cor(y, pred))^2
points <- list()
checks <- list()
jackknife <- list()
methods <- c("baseline", "baseline_HYBRID", "baseline_sparse")
for (code in codes) {
  message("Expanded clinical comparison: ", code)
  dest <- file.path(out, "fits", code)
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  design <- expanded_design(a, members, code)
  C <- design$C
  y <- a$Y[[code]][, 3] - a$Y[[code]][, 1]
  bcols <- grepl("^(AGE|AGE2|BMI)$|^SEX|^SMOKING_STATUS|^ALCOHOL_DRINKER_STATUS|^target_", colnames(C)) |
    vapply(seq_len(ncol(C)), function(j) all(C[, j] == 1), logical(1))
  B <- C[, bcols, drop = FALSE]
  stopifnot(all(c("AGE", "AGE2", "BMI") %in% colnames(B)), !any(grepl("BLOOD_PC", colnames(B))))
  fdir <- file.path("04_prediction/primary/crossfit/fits", code)
  coefficients <- readRDS(file.path(fdir, "fold_coefficients.rds"))
  saved <- fread(file.path(fdir, "crossfit_predictions.tsv.gz"), colClasses = list(character = "eid"))
  j <- match(ids, saved$eid)
  stopifnot(!anyNA(j), identical(as.integer(saved$fold[j]), fold))
  candidates <- Filter(function(z) identical(as.character(z$code), code), scores)
  stopifnot(length(candidates) > 0L)
  S <- do.call(cbind, lapply(candidates, function(z) {
    k <- match(ids, as.character(z$eid))
    stopifnot(!anyNA(k))
    as.numeric(z$score[k])
  }))
  colnames(S) <- vapply(candidates, function(z) as.character(z$cz_disease), character(1))
  pred <- matrix(NA_real_, length(ids), 3, dimnames = list(NULL, methods))
  training <- list()
  for (f in sort(unique(fold))) {
    tr <- which(fold != f)
    te <- which(fold == f)
    base <- ols(B[tr, , drop = FALSE], y[tr])
    pred[te, "baseline"] <- drop(B[te, , drop = FALSE] %*% base$beta)
    bc <- coefficients[[as.character(f)]]$hybrid
    stopifnot(is.matrix(bc), nrow(bc) == ncol(X), ncol(bc) == 2L)
    if (!is.null(rownames(bc)))
      stopifnot(identical(rownames(bc), colnames(X)))
    protein <- drop(X %*% (bc[, 2] - bc[, 1]))
    error <- max(abs(protein[te] - saved$score_hybrid[j][te]))
    stopifnot(is.finite(error), error < 1e-08)
    # This equals baseline-first addition of the B-residual protein score, with its native
    # observed-outcome coefficient fixed at one.
    beta_hybrid <- ols(B[tr, , drop = FALSE], y[tr] - protein[tr])
    pred[te, "baseline_HYBRID"] <- protein[te] + drop(B[te, , drop = FALSE] %*% beta_hybrid$beta)
    sparse <- lapply(seq_len(ncol(S)), function(k) {
      A <- cbind(B, protein_score = S[, k])
      fit <- ols(A[tr, , drop = FALSE], y[tr])
      list(beta = fit$beta, train_mse = mean((y[tr] - A[tr, , drop = FALSE] %*% fit$beta)^2),
        test = drop(A[te, , drop = FALSE] %*% fit$beta))
    })
    chosen <- which.min(vapply(sparse, function(z) z$train_mse, numeric(1)))
    pred[te, "baseline_sparse"] <- sparse[[chosen]]$test
    training[[as.character(f)]] <- list(baseline = base$beta, hybrid = beta_hybrid$beta, clinical_columns = colnames(B),
      protein_multiplier = 1, sparse = sparse[[chosen]]$beta, sparse_signature = colnames(S)[chosen])
    checks[[paste(code, f)]] <- data.table(code = code, fold = f, max_saved_score_error = error,
      sparse_signature = colnames(S)[chosen], n_train = length(tr), n_test = length(te))
  }
  stopifnot(all(is.finite(pred)))
  # The prediction includes the clinical variables. Use the marginal interval multiplier for
  # the whole score, with the same calibration across the three models for this disease.
  scale <- marginal_interval_prediction_multiplier(sum(a$Y[[code]][, 1]), sum(y), length(y))
  points[[code]] <- data.table(code = code, method = methods, n_incident = sum(y), N = length(y),
    R2_observed = metric(y, pred), R2_liability = metric(y, pred) * scale, scale = scale, liability_scale = "total")
  fwrite(data.table(eid = ids, fold = fold, y = y, as.data.table(pred)), file.path(dest, "crossfit_predictions.tsv.gz"),
    sep = "\t")
  saveRDS(training, file.path(dest, "training_fits.rds"))
  saveRDS(list(y = y, pred = pred, code = code), file.path(dest, "evaluation.rds"), compress = FALSE)
}
P <- rbindlist(points)
fwrite(P, file.path(out, "point_estimates.tsv"), sep = "\t")
fwrite(rbindlist(checks), file.path(out, "validation.tsv"), sep = "\t")
T <- dcast(P, code + n_incident + scale ~ method, value.var = "R2_liability")
T[, `:=`(q = NA_real_, SE = NA_real_, analysis = "expanded_clinical_baseline_first_native_addback")]
fwrite(T, file.path(out, "Fig4c_point_estimates.tsv"), sep = "\t")
fwrite(P[, .(R2 = weighted.mean(R2_liability, n_incident)), by = method], file.path(out, "weighted_point_estimates.tsv"),
  sep = "\t")
writeLines(c("Baseline includes age, centered age squared, sex, BMI, smoking, alcohol and disease-specific selected targeted-medication classes.",
  "Blood-cell PCs remain nuisance adjustments in the fitted protein model and are not added to the clinical baseline.",
  "Uses the completed expanded-design BLUP+FE coefficients and the same outer folds. Held-out score reconstruction is checked to 1e-8.",
  "Baseline-first protein addition retains its native observed-outcome coefficient one. Sparse scaling and signature selection are fitted only in each outer-training fold.",
  "Total observed R2 is pooled held-out squared Pearson correlation without evaluation-time residualization.",
  "All three total scores use the same marginal 0-10-year interval multiplier for each disease.",
  "Clinical and protein coefficients are fixed for the later conditional participant jackknife; liability multipliers and incident-case weights are recomputed within deletions."),
  file.path(out, "PROVENANCE.txt"))
writeLines("All 26 matched diseases, native hybrid and training-selected sparse scores verified",
  file.path(out, "POINTS_COMPLETE"))
print(fread(file.path(out, "weighted_point_estimates.tsv")))
