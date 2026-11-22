# Identify a unique nonzero leading protein in every training fold.
# Run from PD_RUN_ROOT after the primary localization jobs.
library(data.table)
codes <- readLines("fold_jobs/codes.txt")
stopifnot(length(codes) == 125L, !anyDuplicated(codes))
rows <- rbindlist(lapply(codes, function(code) {
  folds <- rbindlist(lapply(1:5, function(fold) {
    path <- file.path("03_localization/primary/disease_fits", code,
                      sprintf("protein_ranking_fold%d.tsv", fold))
    ranking <- fread(path)
    stopifnot(nrow(ranking) == 2923L, identical(ranking$rank[1:2], 1:2),
              !anyDuplicated(ranking$protein))
    data.table(protein = ranking$protein[1], beta = ranking$beta_D0_10[1],
               distinct = abs(ranking$beta_D0_10[1]) > ranking$abs_beta_D0_10[2])
  }))
  stopifnot(all(is.finite(folds$beta)))
  stable <- all(folds$distinct) && uniqueN(folds$protein) == 1L
  data.table(code = code, stable_all_five = stable,
             modal_leading_protein = if (stable) folds$protein[1] else NA_character_,
             BLUP_direction = if (stable) paste(ifelse(folds$beta > 0, "+", "-"), collapse = ";") else NA_character_)
}))
out <- "03_localization/secondary/leading_proteins"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
fwrite(rows, file.path(out, "all_disease_stability.tsv"), sep = "\t")
