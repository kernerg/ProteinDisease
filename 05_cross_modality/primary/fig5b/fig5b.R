# Fit the Figure 5b models using weighted bivariate method of moments.  The first outcome is
# 0–10-year incidence; the second is baseline disease.  The target-specific design is shared
# by the models for this disease. The additional-medication modality removes indicators used
# to construct the targeted covariates.

# 1. Load the design/calibration and the fast weighted-moments backend.  This worker does not
# optimize a multi-kernel REML likelihood. Its working covariance supplies weights for a small
# system of kernel moment equations.
source(file.path(Sys.getenv("PD_EXPANDED_CODE_ROOT"), "shared/section_paths.R"))
pd_require_compute()
pd_work_directory("")
source(pd_code_file("shared/design.R"))
source(pd_code_file("shared/calibration.R"))
source(file.path(Sys.getenv("CANONICAL_PAPER_ROOT"), "workflow/secondary/medication_adjustment/common.R"))
Sys.setenv(CROSS_MODALITY_TREATMENT_OUTPUT_ROOT = file.path(getwd(), "05_cross_modality/primary/joint_models"))
source(file.path(Sys.getenv("CANONICAL_PAPER_ROOT"), "workflow/cross_modality/fast_weighted_bivariate/treatment/common.R"))
args <- commandArgs(TRUE)
b <- as.integer(args[1])
cd <- args[2]
stopifnot(b %in% 0:50)
a <- inputs()
m <- fread(pd_source_file("intermediate/medications/all_disease/selected_pooled_class_members.tsv"),
  data.table = FALSE)
# 2. Reuse the cohort/deletion geometry, then align disease-specific rows.
x <- readRDS(file.path("05_cross_modality/primary/joint_models/geometry", sprintf("delete_%02d.rds",
  b)))
j <- match(as.character(x$ids), as.character(a$eid))
stopifnot(!anyNA(j), !anyDuplicated(j), cd %in% x$codes)
d <- expanded_design(a, m, cd, j)
C <- d$C[j, , drop = FALSE]
q <- qr(C)
Qc <- qr.Q(q)[, seq_len(q$rank), drop = FALSE]
ne <- length(j) - q$rank
raw <- a$Y[[cd]][j, , drop = FALSE]
Y <- qr.resid(q, cbind(raw[, 3] - raw[, 1], raw[, 1]))
linear <- fit_age_linear_temporal_model(raw[, 1], raw[, 2], raw[, 3], C[, "AGE"])
cal <- fit_age_quadratic_threshold(raw, C, d$age_center, linear)
fac <- subset(interval_factors(raw, cal$b), interval == "full")$factor
# 3. Build fixed-effect spans for additional medications and metabolite PCs.  Targeted
# medications are already in C and are excluded from this extra block.
QT <- orth_span(qr.resid(q, d$extra_medication[j, , drop = FALSE]))
# Recompute metabolite PCs after projecting out the target disease covariates.
FM <- qr.resid(q, x$metabolite_features)
QM <- specF(FM)$U[, 1:27, drop = FALSE]
QMT <- orth_span(project_span(QM, QT))
rm(FM)
gc()
# 4. Project random-component features and normalize their kernel traces.  Disease-history
# features exclude the target disease and related diagnoses.
normalize <- function(F) F/sqrt(sum(F^2)/ne)
FP <- normalize(qr.resid(q, x$FP))
ret <- readLines(file.path(file.path(Sys.getenv("PD_EXPANDED_REFERENCE_ROOT", unset = file.path(Sys.getenv("PD_SOURCE_ROOT"),
  "intermediate/expanded_release/reference_inputs")), "disease_history"), cd, "retained_history_features.txt"))
ix <- match(ret, x$history$names)
stopifnot(!anyNA(ix), !cd %in% ret)
FD <- normalize(qr.resid(q, x$history$F[, ix, drop = FALSE]))
KG <- x$K
x$K <- NULL
A <- KG %*% Qc
KG <- KG - Qc %*% t(A) - A %*% t(Qc) + Qc %*% crossprod(Qc, A) %*% t(Qc)
KG <- KG/(sum(diag(KG))/ne)
rm(A)
gc()
# 5. Collect component estimates with one common disease liability factor.  H_half is the
# stochastic-probe sensitivity, not a standard error.
rows <- list()
add <- function(model, component, v, half = v) {
  rows[[length(rows) + 1L]] <<- data.table(code = cd, model, component, N = length(j), n_incident = sum(raw[,
    3] - raw[, 1]), H = fac * v, H_half = fac * half, liability_factor = fac, deletion = b,
    raw_variance = v, rankT = ncol(QT), rankM_after_T = ncol(QMT), nprobe = if (model == "full")
      2048L else 0L)
}
# Single random component: use its kernel eigenspectrum to solve the weighted moment equations
# without stochastic trace estimation.
single <- function(F, Z, n) {
  sp <- specF(F)
  list(sp = sp, w = learn_single(sp$lambda, crossprod(sp$U, Z), crossprod(Z), n))
}
p <- single(FP, Y, ne)
h <- single(FD, Y, ne)
add("protein", "protein", p$w$estimate$SD[1, 1])
add("icd", "icd", h$w$estimate$SD[1, 1])
for (nm in c("metabolomics", "treatment")) {
  Q <- if (nm == "treatment")
    QT else QM
  Z <- project_span(Y, Q)
  n <- ne - ncol(Q)
  f <- single(project_span(FP, Q), Z, n)
  add(nm, nm, fixed_contribution(Q, Y, sum(Z[, 1]^2)/n, ne))
  add(paste0("protein_", nm), "protein", f$w$estimate$SD[1, 1] * sum(f$sp$lambda)/ne)
  add(paste0("protein_", nm), nm, fixed_contribution(Q, Y, f$w$estimate$SE[1, 1], ne))
}
# 6. Reuse the genotype kernel geometry for SNP-only and protein/SNP moments.
eg <- eigen(KG, symmetric = TRUE)
lg <- eg$values[seq_len(ne)]
UG <- eg$vectors[, seq_len(ne), drop = FALSE]
rm(eg)
stopifnot(min(lg) > 0)
ZG <- crossprod(UG, Y)
B <- crossprod(UG, p$sp$U)
rm(UG)
gc()
o <- list(B = B, lambdaP = p$sp$lambda, lambdaG = lg, Guu = crossprod(B, B * lg), diagG2 = colSums(B^2 *
  lg^2), n_eff = ne)
sg <- fit_history_weight(make_history_weight(lg, ne, 0.01 * diag(2), diag(2)), lg, ZG, crossprod(Y))
add("snp", "snp", sg$SD[1, 1])
# Proteins + SNPs: their kernel eigenspaces give the joint moments directly.
pg <- pg_fit(pg_geometry(o, p$w$SP, p$w$E), ZG, crossprod(p$sp$U, Y))
for (nm in c("protein", "snp")) add("protein_snp", nm, pg$Sigmas[[nm]][1, 1])
# 7. Solve protein/history and full five-modality models. The full model additionally projects
# the medication and metabolite spans and includes SNPs.
for (model in c("protein_icd", "full")) {
  full <- model == "full"
  Q <- if (full)
    cbind(QT, QMT) else matrix(0, length(j), 0)
  Z <- project_span(Y, Q)
  n <- ne - ncol(Q)
  PF <- project_span(FP, Q)
  DF <- project_span(FD, Q)
  pp <- if (full)
    single(PF, Z, n) else p
  dd <- if (full)
    single(DF, Z, n) else h
  g <- list(N = length(j), N_full = x$N_full, keep = x$keep, ne0 = ne, Qall = cbind(Qc, Q), UP = pp$sp$U,
    lambdaP = pp$sp$lambda, FP = PF, FD = DF, centerG = 0, active = c("protein", if (full) "snp",
      "icd"))
  tf <- c(protein = sum(PF^2)/ne, icd = sum(DF^2)/ne)
  if (full) {
    g$KG <- KG
    tf <- c(tf, snp = (sum(diag(KG)) - sum(Q * (KG %*% Q)))/ne)
    g$centerG <- tf[["snp"]] * ne/n
  }
  # Fit the joint moment equations. The single-modality fits determine a working weight.
  # Random probes estimate the kernel traces on the left of the equations. fit_active()
  # computes phenotype quadratic forms on the right and solves the small linear system for the
  # 2-by-2 covariance matrix of each random component, including the residual.
  w <- make_joint_weight(g, pp$w$SP, dd$w$SP, pp$w$E)
  tr <- build_traces(g, w, nprobe = if (full)
    2048L else 1024L, batch = 16L, seed = 202610300L + 100L * match(cd, x$codes))
  f <- fit_active(g, w, tr, Z)
  # Extract the incident-variance entry [1,1] and account for each kernel's trace after
  # projection. add() applies the liability-scale factor.
  for (nm in g$active) add(model, nm, f$main$Sigmas[[nm]][1, 1] * tf[[nm]], f$half$Sigmas[[nm]][1,
    1] * tf[[nm]])
  if (full)
    for (nm in c("treatment", "metabolomics")) {
      Qf <- if (nm == "treatment")
        QT else QMT
      add(model, nm, fixed_contribution(Qf, Y, f$main$Sigmas$residual[1, 1], ne), fixed_contribution(Qf,
        Y, f$half$Sigmas$residual[1, 1], ne))
    }
}
out <- rbindlist(rows)
stopifnot(nrow(out) == 18L, all(is.finite(out$H)), nrow(merge(out, expected_bars(), by = c("model",
  "component"))) == 18L)
dest <- if (b == 0) file.path(ROOT, "results", paste0(cd, ".tsv")) else file.path(JK_ROOT, "results",
  sprintf("%02d_%s.tsv", b, cd))
# Optional isolated replay output preserves validated production estimates.
validation_directory <- Sys.getenv("PD_VALIDATION_FIT_DIR")
if (nzchar(validation_directory)) {
  dir.create(validation_directory, recursive = TRUE, showWarnings = FALSE)
  dest <- file.path(validation_directory, sprintf("%02d_%s.tsv", b, cd))
}
fwrite(out, paste0(dest, ".tmp"), sep = "\t")
stopifnot(file.rename(paste0(dest, ".tmp"), dest))
