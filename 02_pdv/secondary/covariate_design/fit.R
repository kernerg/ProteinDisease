#!/usr/bin/env Rscript
# Match the three stated estimands: no adjustment, original non-medication design, and the
# primary age-squared/targeted-medication design.
source(file.path(Sys.getenv("PD_EXPANDED_CODE_ROOT"), "shared/section_paths.R"))
pd_require_compute()
pd_load_primary()
a <- inputs()
target_code <- commandArgs(TRUE)[1]
stopifnot(target_code %in% a$codes)
root <- Sys.getenv("PD_VALIDATION_FIT_DIR", unset = pd_result_file("02_pdv/secondary/covariate_design"))
dir.create(root, recursive = TRUE, showWarnings = FALSE)
dest <- file.path(root, paste0(target_code, ".tsv"))
if (file.exists(dest)) quit(save = "no")
raw <- a$Y[[target_code]]
Y <- cbind(D0_10 = raw[, 3] - raw[, 1], C0 = raw[, 1])
X <- readRDS(a$d$files$canonical_X)
F <- X[a$d$canonical_row_index, , drop = FALSE]/sqrt(a$d$full_kernel_denominator)
rm(X)
gc()
# No adjustment: the marginal baseline/10-year frequencies define the two thresholds. This is
# total liability, not a covariate-aware conditional scale.
p0 <- mean(raw[, 1])
p10 <- mean(raw[, 3])
incident <- mean(Y[, 1])
D <- dnorm(qnorm(1 - p10)) - dnorm(qnorm(1 - p0))
C_none <- matrix(1, nrow(raw), 1, dimnames = list(NULL, "(Intercept)"))
none <- fit_one(geometry(F, C_none), Y, 1/D^2, nrow(raw) - 1L)$H
# Original non-medication sensitivity deliberately retains the historical ordinary covariates
# (without the new age-squared or targeted-medication terms).
scale <- calibrate(a, 0L, target_code, rep(TRUE, length(a$eid)))$factor
g <- geometry(F, a$C)
nonmed <- fit_one(g, Y, scale, g$ne)$H
primary <- fread(pd_result_file("02_pdv/primary/disease_summary.tsv"))[code == target_code, PDV]
stopifnot(length(primary) == 1L)
fwrite(data.table(code = target_code, default_PDV = primary, non_medication_PDV = nonmed, N = nrow(raw),
  n_incident = sum(Y[, 1]), no_covariate_PDV = none), dest, sep = "\t")
