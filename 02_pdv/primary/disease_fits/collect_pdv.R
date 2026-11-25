# Collect the full-sample and participant-deletion fits before computing disease-specific and
# weighted aggregate uncertainty.

library(data.table)
codes <- readLines("fold_jobs/codes.txt")
stopifnot(length(codes) == 125)
expected <- CJ(code = codes, replicate = 0:50)
expected[, path := file.path("02_pdv/primary/disease_fits", sprintf("%s_%02d.tsv", code, replicate))]
missing <- expected[!file.exists(path)]
fwrite(missing, "pdv_missing.tsv", sep = "\t")
if (nrow(missing)) stop(sprintf("%d PDV outputs missing", nrow(missing)))
z <- rbindlist(lapply(expected$path, fread))
stopifnot(nrow(z) == nrow(expected), !anyDuplicated(z[, .(code, replicate)]), nrow(merge(z, expected,
  by = c("code", "replicate"))) == nrow(expected), all(is.finite(z$PDV)), all(is.finite(z$full_factor)),
  all(z$n_incident > 0))
se <- function(v) {
  stopifnot(length(v) == 50)
  sqrt(49/50 * sum((v - mean(v))^2))
}
per <- z[, .(PDV = PDV[replicate == 0], jackknife_se = se(PDV[replicate != 0])), by = code]
weighted <- z[, .(PDV = weighted.mean(PDV, n_incident)), by = replicate]
fwrite(per, "02_pdv/primary/disease_summary.tsv", sep = "\t")
fwrite(weighted, "02_pdv/primary/weighted_deletions.tsv", sep = "\t")
fwrite(weighted[, .(PDV = PDV[replicate == 0], jackknife_se = se(PDV[replicate != 0]))], "02_pdv/primary/weighted_summary.tsv",
  sep = "\t")
writeLines("Verified 125 full-cohort fits and 6250 shared deletions", "02_pdv/primary/VALIDATED")
