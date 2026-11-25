library(data.table)
root <- "05_cross_modality/primary/joint_models"
codes <- readLines("fold_jobs/codes.txt")
stopifnot(length(codes) == 125L, !anyDuplicated(codes))
expected <- CJ(code = codes, deletion = 0:50)
expected[, path := ifelse(deletion == 0, file.path(root, "results", paste0(code, ".tsv")), file.path(root,
  "participant_jackknife", "results", sprintf("%02d_%s.tsv", deletion, code)))]
missing <- expected[!file.exists(path)]
fwrite(missing, file.path(root, "missing.tsv"), sep = "\t")
stopifnot(!nrow(missing))
z <- rbindlist(lapply(expected$path, fread))
stopifnot(nrow(z) == 18L * nrow(expected), !anyDuplicated(z[, .(code, deletion, model, component)]),
  all(is.finite(z$H)), all(z[model == "full", nprobe] == 2048L), all(z[, uniqueN(n_incident),
    by = .(code, deletion)]$V1 == 1L))
w <- z[, .(mean = weighted.mean(H, n_incident), half = weighted.mean(H_half, n_incident), weight = sum(n_incident)),
  by = .(deletion, model, component)]
stopifnot(all(w[, uniqueN(weight), by = deletion]$V1 == 1L))
# Save disease-level point estimates for numerical tables, independently of the figure's
# weighted summary. Preserve all 18 model/component rows.
fwrite(z[deletion == 0], file.path(root, "point_estimates.tsv"), sep = "\t")
fwrite(w, file.path(root, "weighted_deletions.tsv"), sep = "\t")
source(file.path(Sys.getenv("PD_EXPANDED_CODE_ROOT"), "05_cross_modality/primary/fig5b/summarize.R"))
summarize_joint_models(w, root)
