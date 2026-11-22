#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(optparse)
})

BASE <- file.path(Sys.getenv("PD_AUXILIARY_RESULTS_ROOT"), "backup/reml/GCTA")

opt <- parse_args(OptionParser(option_list = list(
  make_option("--out_root", type = "character", default = file.path(BASE, "proteomic_localization_5fold_generalized")),
  make_option("--cluster_linkage", type = "character", default = "average"),
  make_option("--cluster_corr_threshold", type = "double", default = 0.1),
  make_option("--output", type = "character", default = "")
)))

threshold_tag <- function(x) gsub("\\.", "p", formatC(x, format = "f", digits = 3))
if (!(opt$cluster_linkage %in% c("average", "complete"))) stop("--cluster_linkage must be average or complete")
cluster_tag <- paste0("cluster_enet_", opt$cluster_linkage, "_absr", threshold_tag(opt$cluster_corr_threshold))

read_summaries <- function(run_tag) {
  root <- file.path(opt$out_root, run_tag)
  if (!dir.exists(root)) return(data.table())
  ff <- list.files(root, pattern = "^localization_summary\\.tsv$", recursive = TRUE, full.names = TRUE)
  if (!length(ff)) return(data.table())
  rbindlist(lapply(ff, function(f) {
    z <- tryCatch(fread(f), error = function(e) NULL)
    if (is.null(z)) return(NULL)
    z[, source_file := f]
    z
  }), fill = TRUE)
}

B <- read_summaries("global_blup")
G <- read_summaries("global_enet")
C <- read_summaries(cluster_tag)
if (!nrow(B) || !nrow(G) || !nrow(C)) {
  stop("Need completed summaries for global_blup, global_enet, and ", cluster_tag)
}

keep <- c("code", "P25", "P50", "P75", "P90", "P50_fraction_total")
subset_keep <- function(z, suffix) {
  miss <- setdiff(keep, names(z))
  if (length(miss)) stop("Missing columns in ", suffix, ": ", paste(miss, collapse = ", "))
  z <- z[, ..keep]
  setnames(z, setdiff(names(z), "code"), paste0(setdiff(names(z), "code"), "_", suffix))
  z
}
B <- subset_keep(B, "global_blup")
G <- subset_keep(G, "global_enet")
C <- subset_keep(C, "cluster_enet")

X <- Reduce(function(x, y) merge(x, y, by = "code", all = FALSE), list(B, G, C))
X[, `:=`(
  delta_P50_global_enet_minus_blup = P50_global_enet - P50_global_blup,
  delta_P50_cluster_enet_minus_blup = P50_cluster_enet - P50_global_blup,
  delta_P50_cluster_minus_global_enet = P50_cluster_enet - P50_global_enet,
  ratio_P50_global_enet_over_blup = P50_global_enet / P50_global_blup,
  ratio_P50_cluster_enet_over_blup = P50_cluster_enet / P50_global_blup,
  ratio_P50_cluster_over_global_enet = P50_cluster_enet / P50_global_enet
)]
setorder(X, delta_P50_cluster_minus_global_enet)

if (!nzchar(opt$output)) {
  opt$output <- file.path(opt$out_root, paste0("comparison_global_blup_global_enet_", cluster_tag, ".tsv"))
}
fwrite(X, opt$output, sep = "\t")
cat("Wrote ", nrow(X), " diseases completed by all three methods to ", opt$output, "\n", sep = "")
