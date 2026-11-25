suppressPackageStartupMessages(library(data.table))
codes <- readLines("fold_jobs/codes.txt")
need <- CJ(code = codes, replicate = 0:50)
need[, path := file.path("05_cross_modality/primary/protein_snp_comparison/results", sprintf("%s_%02d.tsv",
  code, replicate))]
fwrite(need[!file.exists(path)], "05_cross_modality/primary/protein_snp_comparison/missing.tsv",
  sep = "\t")
stopifnot(all(file.exists(need$path)))
z <- rbindlist(lapply(need$path, fread))
stopifnot(nrow(z) == 6375L, !anyDuplicated(z[, .(code, replicate)]), all(z$fit_ok), all(is.finite(z$incident)),
  all(is.finite(z$prevalent)))
jk <- function(v) {
  stopifnot(length(v) == 50L)
  sqrt(49/50 * sum((v - mean(v))^2))
}
setorder(z, code, replicate)
z[, difference := incident - prevalent]
s <- z[, .(incident = incident[1], incident_se = jk(incident[-1]), prevalent = prevalent[1], prevalent_se = jk(prevalent[-1]),
  difference = difference[1], difference_se = jk(difference[-1]), n_incident = n_incident[1]),
  by = code]
fwrite(s, "05_cross_modality/primary/protein_snp_comparison/disease_summary.tsv", sep = "\t")
w <- z[, .(incident = weighted.mean(incident, n_incident), prevalent = weighted.mean(prevalent,
  n_incident), difference = weighted.mean(difference, n_incident)), by = replicate]
setorder(w, replicate)
fwrite(w, "05_cross_modality/primary/protein_snp_comparison/weighted_deletions.tsv", sep = "\t")
fwrite(melt(w, id.vars = "replicate")[, .(estimate = value[replicate == 0], jackknife_se = jk(value[replicate !=
  0])), by = variable], "05_cross_modality/primary/protein_snp_comparison/weighted_summary.tsv",
  sep = "\t")
protein <- fread("02_pdv/primary/disease_summary.tsv")
merged <- merge(protein, s, by = "code")
stopifnot(nrow(merged) == 125L)
fwrite(merged, "05_cross_modality/primary/protein_snp_comparison/Fig5a_expanded_values.tsv", sep = "\t")
writeLines("125 matched diseases and 50 shared deletions passed", "05_cross_modality/primary/protein_snp_comparison/VALIDATED")
