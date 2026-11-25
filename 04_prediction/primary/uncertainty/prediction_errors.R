suppressPackageStartupMessages(library(data.table))
stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
root <- "04_prediction/primary/uncertainty"
dir.create(root, showWarnings = FALSE)
a <- readRDS(file.path(Sys.getenv("PD_SOURCE_ROOT"), "intermediate/medications/all_disease/inputs.rds"))
rows <- list()
for (cd in a$codes) {
  d <- readRDS(file.path("04_prediction/primary/crossfit/model_inputs", cd, "baseline_incident_C0_C10.rds"))
  p <- fread(file.path("04_prediction/primary/crossfit/fits", cd, "crossfit_predictions.tsv.gz"),
    colClasses = list(character = "eid"))
  stopifnot(identical(as.character(a$eid), as.character(d$eid)), identical(as.character(d$eid),
    p$eid))
  C <- qr.Q(qr(d$C))
  q <- ncol(C)
  y <- d$D0_10
  S <- as.matrix(p[, .(score_full_unbounded, score_hybrid)])
  M <- cbind(C, y, S)
  G <- crossprod(M)
  for (b in 0:50) {
    ix <- if (b == 0L)
      seq_along(y) else which(a$group != b)
    W <- if (b == 0L)
      G else G - crossprod(M[a$group == b, , drop = FALSE])
    A <- W[1:q, 1:q, drop = FALSE]
    B <- W[1:q, -(1:q), drop = FALSE]
    ee <- eigen(A, symmetric = TRUE)
    ok <- ee$values > max(ee$values) * 1e-12
    inv <- tcrossprod(sweep(ee$vectors[, ok, drop = FALSE], 2, sqrt(ee$values[ok]), "/"))
    V <- W[-(1:q), -(1:q), drop = FALSE] - t(B) %*% inv %*% B
    r <- V[1, 2:3]^2/(V[1, 1] * diag(V)[2:3])
    r[diag(V)[2:3] <= 1e-20] <- 0
    fac <- fread(file.path("02_pdv/primary/disease_fits", sprintf("%s_%02d.tsv", cd, b)))$full_factor *
      V[1, 1]/length(ix)
    if (b == 0L) {
      direct <- drop(cor(qr.resid(qr(d$C), y), qr.resid(qr(d$C), S)))^2
      stopifnot(max(abs(r - direct)) < 1e-09)
      r <- direct
      stopifnot(abs(fac - d$liability_scale) < 1e-09)
    }
    rows[[length(rows) + 1L]] <- data.table(code = cd, replicate = b, method = c("BLUP", "HYBRID"),
      R2 = r * fac, n_incident = sum(y[ix]))
  }
  message("Completed ", cd)
}
R <- rbindlist(rows)
fwrite(R, file.path(root, "replicates.tsv"), sep = "\t")
jk <- function(v) sqrt(49/50 * sum((v - mean(v))^2))
S <- R[, .(estimate = R2[replicate == 0], SE = jk(R2[replicate > 0])), by = .(code, method)]
fwrite(S, file.path(root, "disease_summary.tsv"), sep = "\t")
W <- R[, .(R2 = weighted.mean(R2, n_incident)), by = .(replicate, method)]
fwrite(W[, .(estimate = R2[replicate == 0], SE = jk(R2[replicate > 0])), by = method], file.path(root,
  "weighted_summary.tsv"), sep = "\t")
D <- dcast(R, code + replicate ~ method, value.var = "R2")
D[, delta := HYBRID - BLUP]
T <- D[, .(difference = delta[replicate == 0], SE = jk(delta[replicate > 0])), by = code]
T[, p := 2 * pnorm(-abs(difference/SE))]
T[SE == 0 & difference == 0, p := 1]
T[, FDR := p.adjust(p, "BH")]
fwrite(T, file.path(root, "paired_BLUP_tests.tsv"), sep = "\t")
fwrite(T[, .(increases = sum(difference > 0), decreases = sum(difference < 0), ties = sum(difference ==
  0), significant_increases = sum(difference > 0 & FDR < 0.05), significant_decreases = sum(difference <
  0 & FDR < 0.05))], file.path(root, "counts.tsv"), sep = "\t")
writeLines(c("Conditional shared participant jackknife with 50 groups. Covariate projections, case weights and existing deletion-specific liability multipliers updated; frozen cross-validated models not retrained.",
  "This run estimates R2 uncertainty and paired BLUP tests only. It does not estimate uncertainty of held-out-fold PDV denominators or recovery ratios."),
  file.path(root, "PROVENANCE.txt"))
writeLines("complete", file.path(root, "COMPLETE"))
