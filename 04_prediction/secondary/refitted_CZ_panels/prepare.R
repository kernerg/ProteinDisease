#!/usr/bin/env Rscript
# Production algorithm retained; only code/input/output locations are changed.  Run in a
# compute allocation after tools/configure.sh and package initialization.
source(file.path(Sys.getenv("PD_EXPANDED_CODE_ROOT"), "shared/section_paths.R"))
pd_require_compute()
pd_work_directory("04_prediction/secondary/refitted_CZ_panels")
# Prepare the exact matched diseases and fixed published protein panels.  Individual-level
# inputs remain on O2; SourceData is read only.
suppressPackageStartupMessages(library(data.table))
S <- pd_source
R <- pd_results
E <- pd_results
stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
a <- readRDS(pd_result_file("shared/intermediates/analysis_bundle.rds"))
reference <- fread(file.path(R, "04_prediction/primary/clinical_comparison/disease_summary.tsv"))
codes <- sort(unique(reference$code))
stopifnot(length(codes) == 26L, all(codes %in% a$codes))
ref <- file.path(S, "intermediate/reference/carrasco_zanini_2024")
ready <- fread(file.path(ref, "cz_model_readiness.tsv"))
ready <- unique(ready[analysis_status == "READY" & code %in% codes, .(code, cz_disease)])
stopifnot(setequal(ready$code, codes))
w <- fread(file.path(ref, "cz_weights.tsv"))
pm <- fread(file.path(ref, "cz_protein_to_olink.tsv"))
w <- merge(w, pm[, .(protein_id, protein_column, protein_mapping_status)], by = "protein_id")
w <- merge(w, ready, by = "cz_disease", allow.cartesian = TRUE)
stopifnot(all(w$protein_mapping_status == "matched"), !anyNA(w$protein_column))
panels <- split(w, list(w$code, w$cz_disease), drop = TRUE)
stopifnot(all(vapply(panels, function(z) !anyDuplicated(z$protein_column), logical(1))))
X0 <- readRDS(a$d$files$canonical_X)
protein_names <- sort(unique(w$protein_column))
stopifnot(all(protein_names %in% colnames(X0)))
X <- X0[a$d$canonical_row_index, protein_names, drop = FALSE]
rm(X0)
gc()
stopifnot(nrow(X) == length(a$eid), all(is.finite(X)))
saveRDS(list(a = a, codes = codes, panels = panels, X = X), "inputs.rds", compress = FALSE)
fwrite(unique(w[, .(code, cz_disease, protein_id, protein_column)]), "fixed_CZ_panels.tsv", sep = "\t")
fwrite(data.table(task = seq_along(codes), code = codes), "tasks.tsv", sep = "\t")
writeLines(c("Published protein sets fixed; published weights not used for refitted models.", "Five outer folds unchanged. Inner folds use the four remaining original fold labels.",
  "Clinical baseline identical to Fig4c; blood-cell PCs are nuisance adjustments for protein features only.",
  "Protein covariate residualization and standardization fitted within each inner/outer training sample.",
  "Ridge penalty and choice among multiple published panels selected by pooled inner held-out mean squared error.",
  "Observed R2 is squared Pearson correlation of pooled outer held-out total predictions, without evaluation residualization.",
  "Marginal interval transformation yields total liability R2. Conditional50-group jackknife holds fitted predictions fixed."),
  "PROVENANCE.txt")
writeLines("Prepared26 diseases and fixed published panels.", "INPUTS_COMPLETE")
print(ready[, .(panels = .N), by = code])
