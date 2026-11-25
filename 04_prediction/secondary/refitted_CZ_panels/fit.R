#!/usr/bin/env Rscript
# Production algorithm retained; only code/input/output locations are changed.  Run in a
# compute allocation after tools/configure.sh and package initialization.
source(file.path(Sys.getenv("PD_EXPANDED_CODE_ROOT"), "shared/section_paths.R"))
pd_require_compute()
pd_work_directory("04_prediction/secondary/refitted_CZ_panels")
# Refit selected CZ protein weights with nested ridge regression.  Clinical coefficients are
# unpenalized; no outer test outcomes enter fitting.
suppressPackageStartupMessages(library(data.table))
source(pd_code_file("shared/design.R"))
stopifnot(file.exists("INPUTS_COMPLETE"))
z <- readRDS("inputs.rds")
a <- z$a
id <- as.integer(commandArgs(TRUE)[1])
stopifnot(id %in% seq_along(z$codes))
code <- z$codes[id]
dir.create("fits", showWarnings = FALSE)
dest <- file.path("fits", paste0(code, ".rds"))
if (file.exists(dest)) quit(save = "no", status = 0)
members <- fread(pd_members_file(), data.table = FALSE)
C <- expanded_design(a, members, code)$C
bcols <- grepl("^(AGE|AGE2|BMI)$|^SEX|^SMOKING_STATUS|^ALCOHOL_DRINKER_STATUS|^target_", colnames(C)) |
  vapply(seq_len(ncol(C)), function(j) all(C[, j] == 1), logical(1))
B <- C[, bcols, drop = FALSE]
stopifnot(!any(grepl("BLOOD_PC", colnames(B))))
y <- a$Y[[code]][, 3] - a$Y[[code]][, 1]
fold <- as.integer(a$fold)
panels <- Filter(function(p) identical(unique(p$code), code), z$panels)
stopifnot(length(panels) > 0)
lambdas <- c(0, 10^seq(-6, 3, length.out = 37), Inf)
# Compute the complete ridge path from one small eigendecomposition.
path_fit <- function(rows, test, proteins, penalties) {
  qB <- qr(B[rows, , drop = FALSE])
  bb <- qr.coef(qB, y[rows])
  bb[is.na(bb)] <- 0
  qC <- qr(C[rows, , drop = FALSE])
  bx <- qr.coef(qC, z$X[rows, proteins, drop = FALSE])
  bx[is.na(bx)] <- 0
  Xr <- z$X[rows, proteins, drop = FALSE] - C[rows, , drop = FALSE] %*% bx
  Xt <- z$X[test, proteins, drop = FALSE] - C[test, , drop = FALSE] %*% bx
  sdX <- sqrt(colMeans(Xr^2))
  sdX[sdX < 1e-10] <- 1
  Xr <- sweep(Xr, 2, sdX, "/")
  Xt <- sweep(Xt, 2, sdX, "/")
  residual_y <- y[rows] - drop(B[rows, , drop = FALSE] %*% bb)
  ev <- eigen(crossprod(Xr)/length(rows), symmetric = TRUE)
  v <- drop(crossprod(ev$vectors, crossprod(Xr, residual_y)/length(rows)))
  den <- outer(pmax(ev$values, 0), penalties, "+")
  inverse <- 1/den
  inverse[!is.finite(inverse) | den < max(ev$values) * 1e-12] <- 0
  beta <- ev$vectors %*% (inverse * v)
  pred <- Xt %*% beta + drop(B[test, , drop = FALSE] %*% bb)
  list(pred = pred, beta = beta, clinical = bb, protein_covariate_projection = bx, protein_sd = sdX)
}
pred <- rep(NA_real_, length(y))
baseline <- pred
training <- list()
audit <- list()
for (f in sort(unique(fold))) {
  train <- which(fold != f)
  test <- which(fold == f)
  err <- matrix(0, length(panels), length(lambdas))
  for (k in seq_along(panels)) {
    proteins <- panels[[k]]$protein_column
    for (inner in sort(unique(fold[train]))) {
      inner_train <- train[fold[train] != inner]
      inner_test <- train[fold[train] == inner]
      stopifnot(!any(test %in% c(inner_train, inner_test)), !any(inner_train %in% inner_test))
      pp <- path_fit(inner_train, inner_test, proteins, lambdas)$pred
      err[k, ] <- err[k, ] + colSums((pp - y[inner_test])^2)
    }
  }
  # MSE ties favor stronger shrinkage and then fewer proteins.
  choices <- CJ(panel = seq_along(panels), lambda_index = seq_along(lambdas))
  choices[, `:=`(MSE = err[cbind(panel, lambda_index)]/length(train), lambda = lambdas[lambda_index],
    n_proteins = vapply(panel, function(k) nrow(panels[[k]]), integer(1)))]
  setorder(choices, MSE, -lambda, n_proteins, panel)
  best <- choices[1]
  selected <- panels[[best$panel]]
  proteins <- selected$protein_column
  fit <- path_fit(train, test, proteins, best$lambda)
  pred[test] <- fit$pred[, 1]
  baseline[test] <- drop(B[test, , drop = FALSE] %*% fit$clinical)
  training[[as.character(f)]] <- list(cz_disease = unique(selected$cz_disease), proteins = proteins,
    lambda = best$lambda, inner_MSE = best$MSE, coefficients = fit[names(fit) != "pred"], inner_choices = choices)
  audit[[as.character(f)]] <- data.table(code = code, fold = f, n_train = length(train), n_test = length(test),
    panel = unique(selected$cz_disease), n_proteins = length(proteins), lambda = best$lambda,
    inner_MSE = best$MSE)
}
stopifnot(all(is.finite(pred)), all(is.finite(baseline)))
# Require exact clinical-baseline reproduction against the existing comparator.
old <- fread(file.path(pd_result_file("04_prediction/primary/clinical_comparison/fits"), code, "crossfit_predictions.tsv.gz"),
  colClasses = list(character = "eid"))
j <- match(as.character(a$eid), old$eid)
stopifnot(!anyNA(j), identical(fold, as.integer(old$fold[j])))
stopifnot(max(abs(baseline - old$baseline[j])) < 1e-10, all(y == old$y[j]))
saveRDS(list(code = code, eid = a$eid, fold = fold, y = y, pred = pred, baseline = baseline, training = training),
  paste0(dest, ".tmp"), compress = FALSE)
stopifnot(file.rename(paste0(dest, ".tmp"), dest))
fwrite(rbindlist(audit), file.path("fits", paste0(code, "_training.tsv")), sep = "\t")
message("PASS baseline reproduction and nested fits: ", code)
