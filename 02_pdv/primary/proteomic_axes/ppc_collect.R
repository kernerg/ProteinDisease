suppressPackageStartupMessages(library(data.table))
root <- "02_pdv/primary/proteomic_axes"
codes <- readLines("fold_jobs/codes.txt")
expected <- CJ(code = codes, replicate = 0:50)
expected[, path := file.path(root, "results", sprintf("%s_%02d.tsv", code, replicate))]
missing <- expected[!file.exists(path)]
fwrite(missing, file.path(root, "missing.tsv"), sep = "\t")
stopifnot(nrow(missing) == 0L)
z <- rbindlist(lapply(expected$path, fread))
stopifnot(nrow(z) == 14L * nrow(expected), all(is.finite(z$PDV)), all(z$fit_ok), !anyDuplicated(z[,
  .(code, replicate, metric)]))
# Main fractions are ratios of weighted means on the same 125 diseases.
w <- z[, .(PDV = weighted.mean(PDV, n_incident)), by = .(replicate, liability_model, metric)]
den <- w[metric == "hybrid_total", .(replicate, liability_model, total_PDV = PDV)]
w <- merge(w, den, by = c("replicate", "liability_model"))
w[, fraction := PDV/total_PDV]
setorder(w, replicate, metric)
jk <- function(v) {
  stopifnot(length(v) == 50L, all(is.finite(v)))
  sqrt(49/50 * sum((v - mean(v))^2))
}
s <- w[, .(point_PDV = PDV[replicate == 0], SE_PDV = jk(PDV[replicate != 0]), point_fraction = fraction[replicate ==
  0], SE_fraction = jk(fraction[replicate != 0])), by = .(liability_model, metric)]
per <- z[, .(point_PDV = PDV[replicate == 0], SE_PDV = jk(PDV[replicate != 0]), point_fraction = fraction_of_protein[replicate ==
  0], SE_fraction = jk(fraction_of_protein[replicate != 0])), by = .(code, liability_model, metric)]
fwrite(s, file.path(root, "weighted_SE.tsv"), sep = "\t")
fwrite(w, file.path(root, "weighted_replicate_means.tsv"), sep = "\t")
fwrite(per, file.path(root, "per_disease_SE.tsv"), sep = "\t")
writeLines("125 diseases; original axes; expanded covariates; 50 shared participant deletions",
  file.path(root, "PPC_VALIDATED"))
