#!/usr/bin/env Rscript
# Production algorithm retained; only code/input/output locations are changed.  Run in a
# compute allocation after tools/configure.sh and package initialization.
source(file.path(Sys.getenv("PD_EXPANDED_CODE_ROOT"), "shared/section_paths.R"))
pd_require_compute()
pd_work_directory("06_temporal/secondary/interval_prediction/diagnostics")
# Cross-interval evaluation of saved, fully out-of-fold interval predictions.  No predictor,
# calibration or variance-component model is refitted.
suppressPackageStartupMessages(library(data.table))
stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
P <- pd_results
E <- pd_results
reference_root <- file.path(P, "06_temporal/secondary/interval_prediction")
score_root <- pd_result_file("06_temporal/secondary/interval_prediction")
a <- readRDS(pd_result_file("shared/intermediates/analysis_bundle.rds"))
source(pd_code_file("shared/design.R"))
members <- fread(pd_members_file(), data.table = FALSE)
codes <- readLines(file.path(reference_root, "codes.txt"))
stopifnot(length(codes) == 114L, !anyDuplicated(codes))
dir.create("disease_evaluations", showWarnings = FALSE)
metadata <- list()
validation <- list()
for (cd in codes) {
  dest <- file.path("disease_evaluations", paste0(cd, ".tsv"))
  o <- readRDS(file.path(score_root, "summaries", paste0(cd, "_paired_predictions.rds")))
  stopifnot(identical(as.character(o$eid), as.character(a$eid)), identical(as.integer(o$fold),
    as.integer(a$fold)), isTRUE(all.equal(unname(o$C), unname(expanded_design(a, members, cd)$C),
    tolerance = 1e-10)))
  raw <- a$Y[[cd]]
  Y <- cbind(early = raw[, 2] - raw[, 1], late = raw[, 3] - raw[, 2])
  stopifnot(all(Y[, 1] == o$targets$early), all(Y[, 2] == o$targets$late))
  S <- cbind(o$predictions$early, o$predictions$late)
  stopifnot(ncol(S) == 4L, all(is.finite(S)))
  colnames(S) <- c("early_BLUP", "early_hybrid", "late_BLUP", "late_hybrid")
  ref <- fread(file.path(reference_root, "jackknife", paste0(cd, ".tsv")))
  stopifnot(nrow(ref) == 102L, all(ref$weight == ref$weight[match(ref$replicate, ref$replicate)]))
  # Shared residual cross-products permit exact refitting of the evaluation covariate
  # projection after each participant deletion, without repeated QR.
  Q <- qr.Q(qr(o$C))
  q <- ncol(Q)
  M <- cbind(Q, Y, S)
  G <- crossprod(M)
  block <- lapply(1:50, function(b) crossprod(M[a$group == b, , drop = FALSE]))
  rows <- list()
  max_error <- 0
  for (b in 0:50) {
    retained <- which(b == 0L | a$group != b)
    n <- length(retained)
    W <- if (b == 0L)
      G else G - block[[b]]
    A <- W[1:q, 1:q, drop = FALSE]
    B <- W[1:q, -(1:q), drop = FALSE]
    Ainv <- tryCatch(chol2inv(chol(A)), error = function(e) {
      v <- eigen(A, symmetric = TRUE)
      ok <- v$values > max(v$values) * q * .Machine$double.eps
      tcrossprod(sweep(v$vectors[, ok, drop = FALSE], 2, sqrt(v$values[ok]), "/"))
    })
    V <- W[-(1:q), -(1:q), drop = FALSE] - t(B) %*% Ainv %*% B
    reference <- ref[replicate == b & method == "hybrid"]
    stopifnot(nrow(reference) == 1L)
    common_weight <- sum(Y[retained, ])
    stopifnot(common_weight == reference$weight)
    target_scale <- c(reference$scale_early, reference$scale_late)
    pdv <- c(reference$PDV_early, reference$PDV_late)
    for (target in 1:2) for (source in 1:2) for (method_id in 1:2) {
      score_id <- (source - 1) * 2 + method_id
      r <- if (V[2 + score_id, 2 + score_id] <= 1e-20)
        0 else V[target, 2 + score_id]/sqrt(V[target, target] * V[2 + score_id, 2 + score_id])
      liability <- r^2 * target_scale[target]
      if (source == target) {
        rr <- ref[replicate == b & method == c("BLUP", "hybrid")[method_id]]
        old <- if (target == 1)
          rr$R2_early else rr$R2_late
        err <- abs(liability - old)
        max_error <- max(max_error, err)
        stopifnot(err < 1e-08)
      }
      rows[[length(rows) + 1L]] <- data.table(code = cd, replicate = b, method = c("BLUP",
        "hybrid")[method_id], predictor_target = c("early", "late")[source], evaluation_interval = c("early",
        "late")[target], N = n, weight = common_weight, n_cases = sum(Y[retained, target]),
        R2_observed = r^2, partial_r = r, R2_liability = liability, scale = target_scale[target],
        PDV = pdv[target])
    }
  }
  result <- rbindlist(rows)
  fwrite(result, paste0(dest, ".tmp"), sep = "\t")
  stopifnot(file.rename(paste0(dest, ".tmp"), dest))
  validation[[cd]] <- data.table(code = cd, N = length(a$eid), n_early = sum(Y[, 1]), n_late = sum(Y[,
    2]), max_diagonal_replay_error = max_error, passed = TRUE)
  for (window in c("early", "late")) {
    selection <- fread(file.path(score_root, "fits", cd, window, "selected_k_by_outer_fold.tsv"))
    for (f in 1:5) {
      train <- which(a$fold != f)
      target_id <- if (window == "early")
        1L else 2L
      metadata[[paste(cd, window, f)]] <- data.table(code = cd, window = window, fold = f,
        n_train = length(train), n_incident_train = sum(Y[train, target_id]), selected_k = selection[outer_fold ==
          f]$selected_k)
    }
  }
  message("Validated cross-interval evaluation: ", cd)
}
fwrite(rbindlist(validation), "diagonal_replay_validation.tsv", sep = "\t")
fwrite(rbindlist(metadata), "training_case_counts_and_K.tsv", sep = "\t")
writeLines("All114 diseases; every original diagonal R2 reproduced over50 shared deletions.", "EVALUATIONS_COMPLETE")
