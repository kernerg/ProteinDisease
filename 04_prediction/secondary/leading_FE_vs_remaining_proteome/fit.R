#!/usr/bin/env Rscript
# Production algorithm retained; only code/input/output locations are changed.  Run in a
# compute allocation after tools/configure.sh and package initialization.
source(file.path(Sys.getenv("PD_EXPANDED_CODE_ROOT"), "shared/section_paths.R"))
pd_require_compute()
pd_work_directory("04_prediction/secondary/leading_FE_vs_remaining_proteome")
# Compare leading proteins alone with the complete BLUP+FE predictor.  All selection and
# fitting excludes the outer test fold.
suppressPackageStartupMessages(library(data.table))
stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
base <- pd_results
source(pd_code_file("shared/design.R"))
source(pd_code_file("04_prediction/primary/hybrid_topK_fixed_remainder_bivariate_unbounded_lowrank_reml_engine.R"))
z <- readRDS(pd_result_file("04_prediction/secondary/refitted_CZ_panels/inputs.rds"))
a <- z$a
task <- as.integer(commandArgs(TRUE)[1])
stopifnot(task %in% seq_along(z$codes))
code <- z$codes[task]
dir.create("fits", showWarnings = FALSE)
dest <- file.path("fits", paste0(code, ".rds"))
if (file.exists(dest)) quit(save = "no", status = 0)
members <- fread(pd_members_file(), data.table = FALSE)
C <- expanded_design(a, members, code)$C
Bcols <- grepl("^(AGE|AGE2|BMI)$|^SEX|^SMOKING_STATUS|^ALCOHOL_DRINKER_STATUS|^target_", colnames(C)) |
  vapply(seq_len(ncol(C)), function(j) all(C[, j] == 1), logical(1))
B <- C[, Bcols, drop = FALSE]
stopifnot(!any(grepl("BLOOD_PC", colnames(B))))
Y <- a$Y[[code]][, c(1, 3), drop = FALSE]
colnames(Y) <- c("C0", "C10")
y <- Y[, 2] - Y[, 1]
fold <- as.integer(a$fold)
X0 <- readRDS(a$d$files$canonical_X)
X <- X0[a$d$canonical_row_index, , drop = FALSE]
rm(X0)
gc()
selected <- fread(file.path(pd_results, "04_prediction/primary/crossfit/fits", code, "selected_k_by_outer_fold.tsv"))
stopifnot(identical(sort(selected$outer_fold), 1:5))
ols <- function(A, v) {
  b <- qr.coef(qr(A), v)
  b[is.na(b)] <- 0
  b
}
# Leading-protein coefficients are freely refitted after removing nuisance covariate effects
# in training data. Clinical effects remain unpenalized.
fit_fe <- function(train, test, protein_names) {
  if (!length(protein_names)) {
    beta <- ols(B[train, , drop = FALSE], y[train])
    return(list(pred = drop(B[test, , drop = FALSE] %*% beta), beta = beta, protein_projection = NULL))
  }
  projection <- ols(C[train, , drop = FALSE], X[train, protein_names, drop = FALSE])
  Xtr <- X[train, protein_names, drop = FALSE] - C[train, , drop = FALSE] %*% projection
  Xte <- X[test, protein_names, drop = FALSE] - C[test, , drop = FALSE] %*% projection
  beta <- ols(cbind(B[train, , drop = FALSE], Xtr), y[train])
  list(pred = drop(cbind(B[test, , drop = FALSE], Xte) %*% beta), beta = beta, protein_projection = projection)
}
# There are only15 distinct training-fold sets. Reuse rankings within this disease rather than
# repeating full-proteome residualization.
ranking_cache <- new.env(parent = emptyenv())
get_ranking <- function(train) {
  key <- paste(sort(unique(fold[train])), collapse = "_")
  if (!exists(key, ranking_cache, inherits = FALSE)) {
    rank <- rank_proteins_training_partial_R2(Y[train, , drop = FALSE], X[train, , drop = FALSE],
      C[train, , drop = FALSE])
    assign(key, rank, ranking_cache)
  }
  get(key, ranking_cache, inherits = FALSE)
}
k_grid <- c(0L, 1L, 2L, 5L, 10L, 20L)
pred <- matrix(NA_real_, length(y), 3, dimnames = list(NULL, c("baseline", "baseline_FE_matched",
  "baseline_FE_tuned")))
training <- list()
audit <- list()
for (f in 1:5) {
  train <- which(fold != f)
  test <- which(fold == f)
  rank <- get_ranking(train)
  saved <- selected[outer_fold == f]
  stopifnot(nrow(saved) == 1L)
  k <- as.integer(saved$selected_k)
  protein_names <- colnames(X)[head(rank, k)]
  if (k > 0) {
    saved_names <- strsplit(saved$selected_proteins, ";", fixed = TRUE)[[1]]
    stopifnot(identical(protein_names, saved_names))
  }
  matched <- fit_fe(train, test, protein_names)
  pred[test, "baseline_FE_matched"] <- matched$pred
  pred[test, "baseline"] <- fit_fe(train, test, character())$pred
  errors <- numeric(length(k_grid))
  for (inner in sort(unique(fold[train]))) {
    itrain <- train[fold[train] != inner]
    ival <- train[fold[train] == inner]
    stopifnot(!any(test %in% c(itrain, ival)), !any(itrain %in% ival))
    irank <- get_ranking(itrain)
    for (j in seq_along(k_grid)) {
      proteins <- colnames(X)[head(irank, k_grid[j])]
      errors[j] <- errors[j] + sum((y[ival] - fit_fe(itrain, ival, proteins)$pred)^2)
    }
  }
  best <- order(errors, k_grid)[1]
  tuned_k <- k_grid[best]
  tuned_names <- colnames(X)[head(rank, tuned_k)]
  tuned <- fit_fe(train, test, tuned_names)
  pred[test, "baseline_FE_tuned"] <- tuned$pred
  training[[as.character(f)]] <- list(matched = list(k = k, proteins = protein_names, fit = matched[names(matched) !=
    "pred"]), tuned = list(k = tuned_k, proteins = tuned_names, fit = tuned[names(tuned) !=
    "pred"]), inner_MSE = data.table(k = k_grid, MSE = errors/length(train)))
  audit[[as.character(f)]] <- data.table(code = code, fold = f, matched_k = k, tuned_k = tuned_k,
    matched_proteins = paste(protein_names, collapse = ";"), tuned_proteins = paste(tuned_names,
      collapse = ";"), n_train = length(train), n_test = length(test))
}
stopifnot(all(is.finite(pred)))
old <- fread(file.path(pd_results, "04_prediction/primary/clinical_comparison/fits", code, "crossfit_predictions.tsv.gz"),
  colClasses = list(character = "eid"))
idx <- match(as.character(a$eid), old$eid)
stopifnot(!anyNA(idx), identical(fold, as.integer(old$fold[idx])), all(y == old$y[idx]), max(abs(pred[,
  "baseline"] - old$baseline[idx])) < 1e-10)
saveRDS(list(code = code, eid = a$eid, fold = fold, y = y, pred = pred, training = training), paste0(dest,
  ".tmp"), compress = FALSE)
stopifnot(file.rename(paste0(dest, ".tmp"), dest))
fwrite(rbindlist(audit), file.path("fits", paste0(code, "_selection.tsv")), sep = "\t")
message("PASS: matched primary leading proteins and clinical baseline reproduced; FE-only training complete: ",
  code)
