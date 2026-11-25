# Quantify single-protein prediction for the stable disease–protein pairs.  Run from
# PD_RUN_ROOT with the shared folds and current PDV and prediction fits.
source(file.path(Sys.getenv("PD_EXPANDED_CODE_ROOT"), "shared/section_paths.R"))
pd_require_compute()
pd_work_directory("")
pd_load_primary()
a <- inputs()
m <- fread(pd_source_file("intermediate/medications/all_disease/selected_pooled_class_members.tsv"),
  data.table = FALSE)
root <- "03_localization/secondary/leading_proteins"
T <- fread(file.path(root, "all_disease_stability.tsv"))[stable_all_five == TRUE]
stopifnot(nrow(T) == 41L)
# Load only the columns required for the selected pairs after aligning participants.
X0 <- readRDS(a$d$files$canonical_X)
X <- X0[a$d$canonical_row_index, unique(T$modal_leading_protein), drop = FALSE]
rm(X0)
gc()
rows <- list()
for (i in seq_len(nrow(T))) {
  cd <- T$code[i]
  protein <- T$modal_leading_protein[i]
  C <- expanded_design(a, m, cd)$C
  y <- a$Y[[cd]][, 3] - a$Y[[cd]][, 1]
  xp <- X[, protein]
  score <- rep(NA_real_, length(y))
  betas <- numeric()
  # Estimate the protein slope in training and score the untouched fold.
  for (f in 1:5) {
    tr <- which(a$fold != f)
    te <- which(a$fold == f)
    A <- cbind(C[tr, , drop = FALSE], protein = xp[tr])
    q <- qr(A)
    stopifnot(q$rank == ncol(A))
    beta <- tail(qr.coef(q, y[tr]), 1)
    betas <- c(betas, beta)
    score[te] <- xp[te] * beta
  }
  # Evaluate the protein contribution conditional on the same covariate design.
  yy <- qr.resid(qr(C), y)
  ss <- qr.resid(qr(C), score)
  R2 <- cor(yy, ss)^2
  mi <- readRDS(file.path("04_prediction/primary/crossfit/model_inputs", cd, "baseline_incident_C0_C10.rds"))
  scale <- mi$liability_scale
  pdv <- fread(file.path("02_pdv/primary/disease_fits", paste0(cd, "_00.tsv")))$PDV
  p <- fread(file.path("04_prediction/primary/crossfit/fits", cd, "summary.tsv"))[method == "hybrid_selected_k"]
  stopifnot(nrow(p) == 1L, all(is.finite(c(R2, scale, pdv, p$R2_liability))))
  rows[[i]] <- data.table(code = cd, leading_protein = protein, N = length(y), n_incident = sum(y),
    leading_protein_R2_percent = 100 * R2 * scale, full_sample_PDV_percent = 100 * pdv, leading_fraction_full_PDV_percent = 100 *
      R2 * scale/pdv, BLUP_FE_R2_percent = 100 * p$R2_liability, liability_multiplier = scale,
    R2_observed = R2, protein_fixed_effect_signs = paste(ifelse(betas > 0, "+", "-"), collapse = ";"))
}
fwrite(rbindlist(rows), file.path(root, "leading_protein_prediction_expanded.tsv"), sep = "\t")
writeLines(c("Consistent top protein in all five expanded-covariate training-fold BLUP rankings; not a causal designation.",
  "Protein-only prediction uses a single fixed protein plus disease-specific expanded covariates fitted within each outer training fold, pooled held-out scores, and covariate-adjusted evaluation.",
  "Leading-protein liability R2 uses the matching updated primary prediction multiplier; its share is divided by expanded full-sample PDV, not held-out-fold PDV.",
  "Conditional descriptive estimates: selection of stable proteins and coefficients are not resampled; no significance claims or selection-adjusted intervals.",
  "Original evidence annotations only carry forward unchanged pairs. Changed/new pairs are reviewed separately. No treatment mediation is identified by persistence or loss of rank."),
  file.path(root, "PROVENANCE.txt"))
