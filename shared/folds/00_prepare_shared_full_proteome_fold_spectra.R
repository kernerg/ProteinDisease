#!/usr/bin/env Rscript
# ============================================================
# SHARED FULL-PROTEOME FOLD SPECTRAL GEOMETRY
# ============================================================
# Phenotype-independent reusable intermediate.
#
# Canonical inputs:
#   * canonical residualized/normalized protein matrix
#   * canonical ordinary fixed-effect design
#   * shared five-fold map
#
# Canonical destination:
#   ProteinDisease_Paper_SourceData/intermediate/protein_space/
#   07_shared_fold_spectral_geometry/full_proteome_5fold_seed20260817
#
# The object is shared across diseases and may also be reused by prediction
# whenever the random protein component is the full proteome (for example k=0).
# Existing compatible spectra are validated and reused; they are not rebuilt.

suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE)
if (length(a) != 1L) stop("Usage: Rscript ... config.R")
config <- normalizePath(a[1])
e <- new.env(parent=baseenv()); sys.source(config,e); cfg <- as.list(e)
this <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])
root <- Sys.getenv("CANONICAL_PAPER_ROOT")
source(file.path(root,"core", "input","baseline_incident_C0_C10_data.R")); source(file.path(dirname(normalizePath(this)),"expanded_loader.R"))
source(file.path(root,"core", "model","lowrank_multivariate_reml.R"))
source(file.path(root,"core", "model","unbounded_lowrank_reml.R"))
source(file.path(root,"core", "model","bivariate_unbounded_lowrank_reml_feature_blup.R"))

if (is.null(cfg$LOCALIZATION_SHARED_FULL_PROTEOME_FOLD_SPECTRA_ROOT))
  stop("config missing LOCALIZATION_SHARED_FULL_PROTEOME_FOLD_SPECTRA_ROOT")
outdir <- cfg$LOCALIZATION_SHARED_FULL_PROTEOME_FOLD_SPECTRA_ROOT
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)

# Any disease code is sufficient because X/C/folds are disease-independent.
codes <- Sys.getenv("EXPANDED_DISEASE")
codes <- trimws(codes)
codes <- codes[nzchar(codes) & grepl("^[A-Z][0-9][0-9]$",codes)]
if (!length(codes)) stop("No disease code available")
d <- load_baseline_incident_C0_C10_data(cfg,codes[1],load_proteome=TRUE)
X <- d$X; C <- d$C; fold <- as.integer(d$fold); P <- ncol(X)
folds <- sort(unique(fold))
if (length(folds) != as.integer(cfg$LOCALIZATION_N_FOLDS))
  stop("Shared fold map has ",length(folds)," folds; expected ",cfg$LOCALIZATION_N_FOLDS)

spec_file <- function(label) file.path(outdir,paste0(label,".rds"))
expected <- list(full_sample=seq_len(nrow(X)))
for (f in folds) {
  expected[[paste0("training80_fold",f)]] <- which(fold != f)
  expected[[paste0("heldout20_fold",f)]] <- which(fold == f)
}

validate_one <- function(label, idx) {
  f <- spec_file(label)
  if (!file.exists(f)) return(FALSE)
  sp <- tryCatch(readRDS(f), error=function(err) NULL)
  if (is.null(sp)) return(FALSE)
  req <- c("Xr","V","s","lambda","rank","denominator","idx","eid","fixed_rank","n_eff")
  if (!all(req %in% names(sp))) return(FALSE)
  if (!identical(as.integer(sp$idx),as.integer(idx))) return(FALSE)
  if (!identical(as.character(sp$eid),as.character(d$eid[idx]))) return(FALSE)
  if (!isTRUE(all.equal(as.numeric(sp$denominator),as.numeric(P),tolerance=0))) return(FALSE)
  if (!identical(as.integer(sp$fixed_rank),as.integer(qr(C[idx,,drop=FALSE])$rank))) return(FALSE)
  if (!identical(as.integer(sp$n_eff),as.integer(length(idx)-sp$fixed_rank))) return(FALSE)
  if (length(sp$lambda) != as.integer(sp$rank) || ncol(sp$V) != as.integer(sp$rank)) return(FALSE)
  TRUE
}

write_manifest <- function() {
  manifest <- list(
    object_type="shared_full_proteome_fold_spectral_geometry",
    format_version=1L,
    source_data_root=cfg$SOURCE_DATA_ROOT,
    output_root=outdir,
    fold_map=d$files$shared_fold_map,
    fold_seed=as.integer(cfg$LOCALIZATION_FOLD_SEED),
    n_folds=length(folds),
    folds=folds,
    N=nrow(X),
    P=P,
    fixed_effect_names=colnames(C),
    protein_names=colnames(X),
    kernel_denominator="P",
    spectrum_definition="bivariate_unbounded_feature_spectrum after residualization on canonical ordinary fixed effects",
    reusable_for="phenotype-independent full-proteome fold geometry; localization and prediction k=0 when participant/fold definitions match"
  )
  saveRDS(manifest,file.path(outdir,"manifest.rds"))
  writeLines(c(
    paste0("object_type=",manifest$object_type),
    paste0("N=",manifest$N),
    paste0("P=",manifest$P),
    paste0("n_folds=",manifest$n_folds),
    paste0("fold_seed=",manifest$fold_seed),
    paste0("fold_map=",manifest$fold_map),
    "kernel_denominator=P",
    "fixed_effects=canonical ordinary fixed-effect design",
    "reuse=localization and any full-proteome prediction random component with identical rows/folds"
  ),file.path(outdir,"provenance.txt"))
  invisible(manifest)
}

ok <- vapply(names(expected),function(z)validate_one(z,expected[[z]]),logical(1))
if (all(ok)) {
  write_manifest()
  message("Reusing compatible shared full-proteome fold spectral geometry: ",outdir)
  quit(save="no",status=0)
}
if (any(ok)) {
  message("Some shared spectral objects are missing/incompatible; rebuilding only those objects: ",
          paste(names(ok)[!ok],collapse=", "))
}

save_spec <- function(label,idx) {
  qrC <- qr(C[idx,,drop=FALSE])
  sp <- bivariate_unbounded_feature_spectrum(X[idx,,drop=FALSE],qrC,denominator=P)
  sp$idx <- as.integer(idx)
  sp$eid <- as.character(d$eid[idx])
  sp$fixed_rank <- as.integer(qrC$rank)
  sp$n_eff <- as.integer(length(idx)-qrC$rank)
  saveRDS(sp,spec_file(label),compress=FALSE)
  message("Saved ",label," rank=",sp$rank," -> ",spec_file(label))
}

for (label in names(expected)) if (!ok[[label]]) save_spec(label,expected[[label]])

write_manifest()
message("Shared full-proteome fold spectral geometry ready: ",outdir)
