suppressPackageStartupMessages(library(data.table))
source("snp/fixed_effect_engine.R")
args <- commandArgs(TRUE)
id <- as.integer(args[1])
code <- args[2]
stopifnot(id %in% 0:50)
dest <- file.path("05_cross_modality/primary/protein_snp_comparison/results", sprintf("%s_%02d.tsv",
  code, id))
if (file.exists(dest)) quit(save = "no")
g <- readRDS(file.path("05_cross_modality/primary/protein_snp_comparison/geometry", sprintf("%02d.rds",
  id)))
i <- match(code, g$codes)
stopifnot(!is.na(i))
columns <- c(2L * i - 1L, 2L * i)
X <- g$X[, g$selected[[code]], drop = FALSE]
qrX <- qr(X, tol = 1e-08)
Q <- qr.Q(qrX)[, seq_len(qrX$rank), drop = FALSE]
ne <- g$n_eff - ncol(Q)
trace <- (sum(g$lambda) - sum(Q * (g$lambda * Q)))/ne
stopifnot(is.finite(trace), trace > 0)
input <- list(Z = g$Z[, columns, drop = FALSE], lambda = g$lambda, Yperp = matrix(0, 2, 2), n_perp = 0L,
  A_removed = matrix(numeric(0), length(g$lambda), 0), Q_fixed = Q, metadata = list(traits = c("D0_10",
    "C0"), kernel_trace_remainder = trace, n = g$N))
colnames(input$Z) <- c("D0_10", "C0")
reference <- readRDS(file.path(file.path(Sys.getenv("PD_EXPANDED_REFERENCE_ROOT", unset = file.path(Sys.getenv("PD_SOURCE_ROOT"),
  "intermediate/expanded_release/reference_inputs")), "snp_reference"), code, "fit.rds"))
reference$nll <- snp_engine$unbounded_reml_fullK_nll_from_covariances(input, reference$Sigma_P,
  reference$Sigma_E)
stopifnot(is.finite(reference$nll))
fit <- snp_engine$fit_unbounded_reml_fullK(input, reference_fit = reference, target_dims = 1L, maxit = 4000L)
stopifnot(isTRUE(fit$fit_ok))
fit$fixed_rank <- ncol(Q)
fit$n_eff <- ne
sc <- fread(file.path("02_pdv/primary/disease_fits", sprintf("%s_%02d.tsv", code, id)))
stopifnot(nrow(sc) == 1L, sc$n_incident == g$n_incident[i])
z <- data.table(code = code, replicate = id, N = g$N, n_incident = g$n_incident[i], incident = fit$Sigma_P[1,
  1] * trace * sc$full_factor, prevalent = fit$Sigma_P[2, 2] * trace * sc$prevalent_factor, raw_incident = fit$Sigma_P[1,
  1] * trace, kernel_trace = trace, additional_fixed_rank = ncol(Q), full_factor = sc$full_factor,
  prevalent_factor = sc$prevalent_factor, nll = fit$nll, fit_ok = fit$fit_ok)
stopifnot(all(is.finite(z$incident)), all(is.finite(z$prevalent)))
fwrite(z, paste0(dest, ".tmp"), sep = "\t")
stopifnot(file.rename(paste0(dest, ".tmp"), dest))
saveRDS(fit, file.path("05_cross_modality/primary/protein_snp_comparison/fits", sprintf("%s_%02d.rds",
  code, id)), compress = FALSE)
cat("Completed expanded SNP fit", code, id, "\n")
