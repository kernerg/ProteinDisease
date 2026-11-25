suppressPackageStartupMessages(library(data.table))
source("design.R")
a <- readRDS(Sys.getenv("PD_ANALYSIS_BUNDLE"))
members <- fread("selected_pooled_class_members.tsv", data.table = FALSE)
codes <- readLines("fold_jobs/codes.txt")
stopifnot(length(codes) == 125L, setequal(codes, a$codes), file.exists("02_pdv/primary/VALIDATED"))
extras <- list()
selected <- list()
Y <- matrix(NA_real_, length(a$eid), 250)
for (i in seq_along(codes)) {
  cd <- codes[i]
  design <- expanded_design(a, members, cd)$C
  extra_names <- setdiff(colnames(design), colnames(a$C))
  keys <- ifelse(extra_names == "AGE2", "shared::AGE2", paste(cd, extra_names, sep = "::"))
  for (j in seq_along(keys)) extras[[keys[j]]] <- design[, extra_names[j]]
  selected[[cd]] <- keys
  raw <- a$Y[[cd]]
  columns <- c(2L * i - 1L, 2L * i)
  Y[, columns] <- cbind(raw[, 3] - raw[, 1], raw[, 1])
}
Xextra <- do.call(cbind, extras)
stopifnot(all(is.finite(Xextra)), all(is.finite(Y)))
dir.create("05_cross_modality/primary/protein_snp_comparison/geometry", recursive = TRUE, showWarnings = FALSE)
dir.create("05_cross_modality/primary/protein_snp_comparison/results", recursive = TRUE, showWarnings = FALSE)
dir.create("05_cross_modality/primary/protein_snp_comparison/fits", recursive = TRUE, showWarnings = FALSE)
saveRDS(list(eid = as.character(a$eid), group = a$group, C = a$C, Y = Y, extra = Xextra, selected = selected,
  codes = codes), "05_cross_modality/primary/protein_snp_comparison/inputs.rds", compress = FALSE)
writeLines("same cohort, cumulative contrast, covariate classes and shared groups as expanded PDV",
  "05_cross_modality/primary/protein_snp_comparison/PREPARED")
