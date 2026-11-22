#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript workflow/collection/91_check_all.R config.R")
e <- new.env(parent = baseenv()); sys.source(normalizePath(args[1]), envir = e); cfg <- as.list(e)

sections <- c("Simulation", "PDV", "Localization", "Prediction", "Cross-modality", "Temporal")
roles <- c("primary", "secondary")
roots <- list(
  Simulation=list(primary=cfg$SIMULATION_PRIMARY_COLLECTION_ROOT,secondary=cfg$SIMULATION_SECONDARY_COLLECTION_ROOT),
  PDV=list(primary=cfg$PDV_PRIMARY_COLLECTION_ROOT,secondary=cfg$PDV_SECONDARY_COLLECTION_ROOT),
  Localization=list(primary=cfg$LOCALIZATION_PRIMARY_COLLECTION_ROOT,secondary=cfg$LOCALIZATION_SECONDARY_COLLECTION_ROOT),
  Prediction=list(primary=cfg$PREDICTION_PRIMARY_COLLECTION_ROOT,secondary=cfg$PREDICTION_SECONDARY_COLLECTION_ROOT),
  `Cross-modality`=list(primary=cfg$CROSS_MODALITY_PRIMARY_COLLECTION_ROOT,secondary=cfg$CROSS_MODALITY_SECONDARY_COLLECTION_ROOT),
  Temporal=list(primary=cfg$TEMPORAL_PRIMARY_COLLECTION_ROOT,secondary=cfg$TEMPORAL_SECONDARY_COLLECTION_ROOT)
)

rows <- list()
for (ss in sections) for (rr in roles) {
  root <- roots[[ss]][[rr]]
  f <- file.path(root, "manuscript_numbers.tsv")
  Z <- if (file.exists(f) && file.info(f)$size > 0) tryCatch(fread(f), error=function(e)data.table()) else data.table()
  unresolved <- if (nrow(Z) && "status" %in% names(Z)) sum(Z$status != "available", na.rm=TRUE) else 0L
  rows[[length(rows)+1L]] <- data.table(
    paper_section=ss, role=rr, summary_exists=file.exists(f), n_metrics=nrow(Z),
    n_unresolved=unresolved, summary_file=f
  )
}
X <- rbindlist(rows)

fullf <- file.path(cfg$FULL_COLLECTION_ROOT, "manuscript_numbers.tsv")
statusf <- file.path(cfg$FULL_COLLECTION_ROOT, "section_status.tsv")
full_ok <- file.exists(fullf) && file.info(fullf)$size > 0
status_ok <- file.exists(statusf) && file.info(statusf)$size > 0

# A primary section must contain at least one registered metric. Secondary roles
# must have their collection files even if no manuscript-facing metric is yet registered.
X[, ok := summary_exists & (role == "secondary" | n_metrics > 0L)]
dir.create(cfg$FULL_COLLECTION_ROOT, recursive=TRUE, showWarnings=FALSE)
fwrite(X, file.path(cfg$FULL_COLLECTION_ROOT, "collection_check.tsv"), sep="\t")
print(X)

if (!full_ok || !status_ok) stop("full_collect is missing manuscript_numbers.tsv or section_status.tsv")
if (any(!X$ok)) {
  bad <- X[!ok, paste0(paper_section,"/",role)]
  stop("Missing/incomplete section collections: ", paste(bad, collapse=", "))
}
message("All section collection folders exist; all primary sections contain registered manuscript-facing metrics.")
if (any(X$n_unresolved > 0L)) message("Some metrics are UNRESOLVED; inspect full_collect/manuscript_numbers_unresolved.tsv before manuscript finalization.")
