#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=1L) stop("Usage: Rscript 00_preflight_source_data.R input_config.R")
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])))
source(file.path(here, "helpers.R"))
cfg <- read_input_config(args[1]); check_compute_node(cfg)

required <- c(
  raw_olink=cfg$raw_olink,
  white_british_ids=cfg$white_british_ids,
  genotype_sample=cfg$genotype_sample,
  relatedness=cfg$relatedness,
  covariates=cfg$covariates,
  death=cfg$death
)

cat("============================================================\n")
cat("SOURCE-DATA PREFLIGHT — PROTEIN SPACE\n")
cat("============================================================\n")
cat("Source root:       ", cfg$source_data_root, "\n", sep="")
cat("Intermediate root: ", cfg$intermediate_data_root, "\n\n", sep="")

for (nm in names(required)) {
  f <- need_file(required[[nm]])
  cat(sprintf("%-20s %s  [%s]\n", nm, f, format(file.info(f)$size, big.mark=",")))
}

olink_header <- names(fread(cfg$raw_olink, nrows=0L))
if (!identical(olink_header[1], "eid")) stopf("Raw Olink first column must be eid")
proteins <- setdiff(olink_header, "eid")
if (length(proteins) != cfg$expected_canonical_p)
  stopf("Raw Olink protein count mismatch: ", length(proteins), " vs ", cfg$expected_canonical_p)
if (anyDuplicated(proteins)) stopf("Duplicated raw Olink protein names")

cov_header <- names(fread(cfg$covariates, nrows=0L))
need_cov <- c(
  "eid", cfg$quantitative_covariates, cfg$categorical_covariates,
  cfg$baseline_date_column
)
miss_cov <- setdiff(need_cov, cov_header)
if (length(miss_cov)) stopf("Covariate file missing: ", paste(miss_cov, collapse=", "))

rel_header <- names(fread(cfg$relatedness, nrows=0L))
miss_rel <- setdiff(c("ID1","ID2","Kinship"), rel_header)
if (length(miss_rel)) stopf("Relatedness file missing: ", paste(miss_rel, collapse=", "))

death_header <- names(fread(cfg$death, nrows=0L))
miss_death <- setdiff(c("eid","date_of_death"), death_header)
if (length(miss_death)) stopf("Death file missing: ", paste(miss_death, collapse=", "))

# Fast ID counts for the three source populations defining the canonical basis.
olink_ids <- fread(cfg$raw_olink, select="eid", colClasses="character")$eid
wb <- read_one_column_ids(cfg$white_british_ids, "White-British IDs")
geno <- read_genotype_sample_ids(cfg$genotype_sample)

if (length(olink_ids) != cfg$expected_raw_olink_n)
  stopf("Raw Olink N mismatch: ", length(olink_ids), " vs ", cfg$expected_raw_olink_n)
if (anyNA(olink_ids) || anyDuplicated(olink_ids)) stopf("Raw Olink eids must be unique/non-missing")

canonical <- geno[geno %in% intersect(olink_ids, wb)]
if (length(canonical) != cfg$expected_canonical_n)
  stopf("Canonical source intersection mismatch: ", length(canonical), " vs ", cfg$expected_canonical_n)

cat("\nRaw Olink N:                       ", length(olink_ids), "\n", sep="")
cat("Olink + WB + genotype availability: ", length(canonical), "\n", sep="")
cat("Raw protein columns:                ", length(proteins), "\n", sep="")
cat("\nSource-data preflight PASSED.\n")
