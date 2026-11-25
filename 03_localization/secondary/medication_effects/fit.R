#!/usr/bin/env Rscript
# Ordered medication/protein sensitivity; same calibration and full-panel denominator as the
# archived analysis.  All outputs go to the configured results root. Paired SEs use the same50
# deletions.
source(file.path(Sys.getenv("PD_EXPANDED_CODE_ROOT"), "shared/section_paths.R"))

pd_require_compute()

source(pd_code_file("shared/legacy/workflow/secondary/medication_adjustment/common.R"))

args <- commandArgs(TRUE)

b <- as.integer(args[1])

stopifnot(length(b) == 1L, b %in% 0:50)

a <- inputs()

keep <- b == 0 | a$group != b

C <- reducedC(a$C[keep, , drop = FALSE])

qC <- qr(C)

ne0 <- sum(keep) - qC$rank

OD <- file.path(O, "ordered_leading_protein")

dir.create(OD, showWarnings = FALSE)

X <- readRDS(a$d$files$canonical_X)

F <- X[a$d$canonical_row_index[keep], , drop = FALSE]/sqrt(a$d$full_kernel_denominator)

rm(X)

gc()

rows <- list()

for (i in seq_len(nrow(a$targets))) {
  cd <- a$targets$code[i]
  prot <- a$targets$protein[i]
  med <- a$targets$medication[i]
  raw <- a$Y[[cd]][keep, , drop = FALSE]
  Y <- cbind(D0_10 = raw[, 3] - raw[, 1], C0 = raw[, 1])
  sc <- calibrate(a, b, cd, keep)
  x <- a$XP[keep, prot]
  m <- a$target[[med]][keep]
  remaining <- F[, colnames(F) != prot, drop = FALSE]
  stopifnot(ncol(remaining) == ncol(F) - 1)
  for (nm in c("protein_only", "medication_first", "all_medications_first")) {
    dest <- file.path(OD, sprintf("%02d_%s_%s.tsv", b, cd, nm))
    if (file.exists(dest))
      next
    B <- switch(nm, protein_only = C, medication_first = reducedC(cbind(C, medication = m)),
      all_medications_first = reducedC(cbind(C, a$M[keep, , drop = FALSE])))
    qx <- qr(B)
    xr <- drop(qr.resid(qx, x))
    yr <- qr.resid(qx, Y)
    betax <- drop(crossprod(xr, yr)/sum(xr^2))
    D <- reducedC(cbind(B, leading_protein = xr))
    g <- geometry(remaining, D)
    z <- fit_one(g, Y, sc$factor, ne0)
    fixedV <- betax[1]^2 * sum(xr^2)/ne0
    medV <- 0
    if (nm != "protein_only") {
      med_score <- qr.resid(qC, Y - qr.resid(qx, Y))[, 1]
      medV <- sum(med_score^2)/ne0
    }
    r <- data.table(replicate = b, code = cd, protein = prot, medication = med, model = nm,
      N = sum(keep), n_incident = sum(Y[, 1]), leading_protein_observed_variance = fixedV,
      remaining_protein_observed_variance = z$H/sc$factor, medication_observed_variance = medV,
      residual_variance = z$fit$Sigma_E[1, 1], ordinary_phenotype_variance = sum(qr.resid(qC,
        Y)[, 1]^2)/ne0, leading_protein_liability = fixedV * sc$factor, remaining_protein_liability = z$H,
      medication_liability = medV * sc$factor, liability_factor = sc$factor, protein_beta = betax[1],
      fit_ok = z$fit$fit_ok, nll = z$fit$nll, min_total_factor = z$fit$min_total_factor)
    r[, `:=`(calibrated_sum_without_residual, leading_protein_liability + remaining_protein_liability +
      medication_liability)]
    fwrite(r, dest, sep = "\t")
    saveRDS(z$fit, sub("tsv$", "fit.rds", dest))
    rm(g)
    gc()
    message(cd, " ", nm, " complete")
  }
}

