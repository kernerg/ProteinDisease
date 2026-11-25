#!/usr/bin/env Rscript
# Supplementary Table 3: full-sample versus held-out-fold calibrated PDV.
# Point estimates come from the same collectors used in Figures 3a and 4b.
# Paired uncertainty is not obtained by combining two unrelated SEs.
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript compare_pdv.R /path/to/results disease_labels.tsv")
root <- normalizePath(args[1], mustWork = TRUE)
labels <- fread(args[2], colClasses = "character")
full <- fread(file.path(root, "02_pdv/primary/disease_summary.tsv"))
heldout <- fread(file.path(root, "figure-inputs/fig4b.tsv"))
stopifnot(all(c("code", "disease") %in% names(labels)),
          all(c("code", "PDV", "jackknife_se") %in% names(full)),
          all(c("code", "PDV_heldout_0to10") %in% names(heldout)),
          nrow(full) == 125L, nrow(heldout) == 125L,
          !anyDuplicated(labels$code), !anyDuplicated(full$code), !anyDuplicated(heldout$code),
          setequal(full$code, heldout$code), setequal(full$code, labels$code))

# 1. Join by disease code, never by row position or rank in the figure.
comparison <- merge(full[, .(code, full_sample_PDV = PDV, full_sample_SE = jackknife_se)],
                    heldout[, .(code, heldout_fold_PDV = PDV_heldout_0to10)], by = "code")
comparison <- merge(labels[, .(code, disease)], comparison, by = "code")
comparison[, `:=`(difference = heldout_fold_PDV - full_sample_PDV,
                  heldout_fold_SE = NA_real_, difference_SE = NA_real_, p = NA_real_,
                  uncertainty_status = "Current paired uncertainty not yet available")]
stopifnot(all(is.finite(comparison$full_sample_PDV)),
          all(is.finite(comparison$heldout_fold_PDV)),
          all(is.finite(comparison$full_sample_SE)))

# The fold-bootstrap SE is now available from the prediction collector.
# It uses five held-out folds, whereas full-sample SE uses participants.
# Keep these labels explicit and do not combine them into a paired test.
fold_uncertainty <- file.path(root,
  "04_prediction/secondary/fold_recovery_uncertainty/disease_summary.tsv")
if (file.exists(fold_uncertainty)) {
  fold <- fread(fold_uncertainty)
  stopifnot(nrow(fold) == 125L, !anyDuplicated(fold$code),
            setequal(fold$code, comparison$code))
  fold <- fold[match(comparison$code, code)]
  stopifnot(max(abs(fold$fold_PDV - comparison$heldout_fold_PDV)) < 1e-10,
            all(is.finite(fold$fold_PDV_SE)))
  comparison[, heldout_fold_SE := fold$fold_PDV_SE]
  comparison[, uncertainty_status :=
    "Full SE: participant jackknife; fold SE: conditional fold bootstrap; paired test unavailable"]
}

# 2. Record the unweighted across-disease correlation used in the manuscript.
# Disease-level values and SEs remain proportions, not rounded percentages.
summary <- data.table(diseases = nrow(comparison),
                      Pearson_r = cor(comparison$full_sample_PDV, comparison$heldout_fold_PDV))
output <- file.path(root, "tables/supplementary/table3/numerical")
dir.create(output, recursive = TRUE, showWarnings = FALSE)
fwrite(comparison, file.path(output, "pdv_comparison.tsv"), sep = "\t")
fwrite(summary, file.path(output, "comparison_summary.tsv"), sep = "\t")
writeLines(c(
  "Supplementary Table 3. Full-sample and held-out-fold calibrated PDV",
  "PDV estimates, standard errors and differences are proportions.",
  "Difference = held-out-fold PDV minus full-sample PDV.",
  "Full-sample SE is the primary participant-jackknife SE.",
  "Fold-wise SE, when available, is a conditional bootstrap of five held-out folds.",
  "Paired difference uncertainty remains unavailable; no independent-SE approximation is substituted.",
  "No paired test is reported; its absence does not affect the reported disease-level estimates or correlation."
), file.path(output, "README.txt"))
print(summary)
