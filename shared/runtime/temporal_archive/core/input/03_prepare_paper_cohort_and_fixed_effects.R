#!/usr/bin/env Rscript
# ============================================================
# Stage 3: rebuild the common paper cohort + fixed-effect space
# ============================================================
#
# Audited historical filter order:
#   1. Olink row + complete standard covariates/baseline date + White British
#   2. relatedness resolution in this BROAD population:
#        for Kinship > 0.0442, remove ID2 when both members are eligible
#   3. individual raw-protein missingness <=10%
#   4. imputed-genotype availability
#   5. alive/observed through 10 years after baseline
#
# This reproduces the exact 31,082-person historical common cohort.  The new
# package stores it in canonical proteomic order rather than preserving an
# accidental historical cache order; all downstream objects align explicitly by eid.

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=1L) stop("Usage: Rscript 03_prepare_paper_cohort_and_fixed_effects.R input_config.R")
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])))
source(file.path(here, "helpers.R"))
cfg <- read_input_config(args[1]); check_compute_node(cfg)

s1 <- file.path(cfg$build_root, "01_canonical_proteome"); require_stage(s1)
s2 <- file.path(cfg$build_root, "02_natural_ppcs"); require_stage(s2)
stage <- file.path(cfg$build_root, "03_paper_cohort"); start_stage(stage)

canonical <- fread(file.path(s1, "samples.tsv"), colClasses="character")
if (!"IID" %in% names(canonical)) stopf("Stage-1 samples.tsv lacks IID")
canonical_ids <- unique_nonmissing(canonical$IID, "Canonical IDs")

raw_qc <- fread(file.path(s1, "raw_olink_participant_qc.tsv.gz"), colClasses=list(character="eid"))
if (!all(c("eid","protein_missing_rate") %in% names(raw_qc))) stopf("Stage-1 raw QC table is malformed")
if (anyDuplicated(raw_qc$eid)) stopf("Duplicated eids in Stage-1 raw QC table")

cov <- fread(need_file(cfg$covariates))
if (!"eid" %in% names(cov)) stopf("Covariate file lacks eid")
cov[, eid := as.character(eid)]
if (anyDuplicated(cov$eid)) cov <- unique(cov, by="eid")

needed_covars <- c(cfg$quantitative_covariates, cfg$categorical_covariates)
required <- c(needed_covars, cfg$baseline_date_column)
miss <- setdiff(c("eid", required), names(cov))
if (length(miss)) stopf("Covariate file missing: ", paste(miss, collapse=", "))

cov[, (cfg$baseline_date_column) := parse_idate_flexible(get(cfg$baseline_date_column))]
pass_cov <- complete.cases(cov[, required, with=FALSE])
cov_complete <- cov[pass_cov]

wb <- read_one_column_ids(cfg$white_british_ids, "White-British IDs")

# Broad population BEFORE relatedness/missingness/genotype filtering.
broad <- merge(
  cov_complete,
  raw_qc[, .(eid, protein_missing_rate)],
  by="eid", all=FALSE, sort=FALSE
)
broad <- broad[eid %in% wb]
if (nrow(broad) != cfg$expected_broad_eligible_n)
  stopf("Broad eligible N mismatch: ", nrow(broad), " vs ", cfg$expected_broad_eligible_n)

rel <- fread(need_file(cfg$relatedness))
miss_rel <- setdiff(c("ID1","ID2","Kinship"), names(rel))
if (length(miss_rel)) stopf("Relatedness file missing: ", paste(miss_rel, collapse=", "))
rel[, `:=`(ID1=as.character(ID1), ID2=as.character(ID2))]
rel <- rel[is.finite(Kinship) & Kinship > cfg$kinship_threshold]

broad_ids <- broad$eid
eligible_pairs <- rel[ID1 %in% broad_ids & ID2 %in% broad_ids]
remove_ids <- unique(as.character(eligible_pairs$ID2))
after_rel <- broad[!(eid %in% remove_ids)]
if (nrow(after_rel) != cfg$expected_after_relatedness_n)
  stopf("After-relatedness N mismatch: ", nrow(after_rel), " vs ", cfg$expected_after_relatedness_n)

after_missing <- after_rel[
  is.finite(protein_missing_rate) &
  protein_missing_rate <= cfg$individual_protein_missingness_max
]
if (nrow(after_missing) != cfg$expected_after_missingness_n)
  stopf("After-missingness N mismatch: ", nrow(after_missing), " vs ", cfg$expected_after_missingness_n)

# Stage 1 canonical IDs are exactly Olink + WB + genotype availability and are
# therefore the clean generated representation of genotype availability here.
after_geno <- after_missing[eid %in% canonical_ids]
if (nrow(after_geno) != cfg$expected_after_genotype_n)
  stopf("After-genotype N mismatch: ", nrow(after_geno), " vs ", cfg$expected_after_genotype_n)

death <- fread(need_file(cfg$death))
miss_death <- setdiff(c("eid","date_of_death"), names(death))
if (length(miss_death)) stopf("Death file missing: ", paste(miss_death, collapse=", "))
death[, eid := as.character(eid)]
death[, death_date := parse_idate_flexible(date_of_death)]
death <- death[!is.na(death_date), .(death_date=min(death_date)), by=eid]

after_geno <- merge(after_geno, death, by="eid", all.x=TRUE, sort=FALSE)
after_geno[, days_to_death := as.numeric(death_date - get(cfg$baseline_date_column))]
followup_days <- cfg$complete_followup_years * cfg$days_per_year
paper0 <- after_geno[is.na(days_to_death) | days_to_death >= followup_days]
if (nrow(paper0) != cfg$expected_paper_n)
  stopf("Final paper N mismatch: ", nrow(paper0), " vs ", cfg$expected_paper_n)

# Canonical order is explicit and source-derived.  Scientific results are
# invariant to simultaneous row permutation; downstream code joins phenotypes by eid.
paper_ids <- canonical_ids[canonical_ids %in% paper0$eid]
j <- match_all(paper_ids, paper0$eid, "Final paper cohort")
paper_dt <- paper0[j]
if (!identical(as.character(paper_dt$eid), as.character(paper_ids))) stopf("Paper ordering failure")

row_index <- match_all(paper_ids, canonical_ids, "Canonical cohort")

# Exact ordinary fixed-effect design from the package-wide canonical definition.
source(file.path(cfg$package_root, "core", "definitions", "fixed_effects.R"), local=TRUE)
if (!identical(needed_covars, CANONICAL_FIXED_EFFECT_COVARIATES))
  stopf("input_config.R fixed effects have diverged from canonical/fixed_effects.R")
C <- canonical_fixed_effect_design(paper_dt)
qrC <- qr(C)

pca <- readRDS(file.path(s2, "PCA_normalized_unresidualized.rds"))
if (nrow(pca$scores) != length(canonical_ids)) stopf("Stage-2 PCA/canonical N mismatch")

view <- list(
  eid=as.character(paper_ids),
  row_index=as.integer(row_index),
  age=as.numeric(paper_dt$AGE),
  qrC=qrC,
  rankC=as.integer(qrC$rank),
  N=as.integer(length(paper_ids)),
  canonical_P=ncol(pca$scores),
  fixed_effect_columns=colnames(C),
  fixed_effect_covariates=needed_covars,
  definition=paste(
    "Common paper cohort rebuilt from source data; relatedness resolved before",
    "protein-missingness/genotype/follow-up filters; fixed effects are AGE, BMI,",
    "BLOOD_PC1-5, SEX, SMOKING_STATUS and ALCOHOL_DRINKER_STATUS."
  )
)

saveRDS(view, file.path(stage, "paper_cohort_fixed_effects.rds"), compress=FALSE)
fwrite(
  data.table(IID=paper_ids, canonical_row=row_index, paper_row=seq_along(paper_ids)),
  file.path(stage, "paper_samples.tsv"), sep="\t"
)

fwrite(
  data.table(column_index=seq_len(ncol(C)), column=colnames(C)),
  file.path(stage, "fixed_effect_design_columns.tsv"), sep="\t"
)

fwrite(
  cbind(data.table(eid=paper_dt$eid), as.data.table(C)),
  file.path(stage, "fixed_effect_design.tsv.gz"), sep="\t"
)

source_fields <- c(
  "eid", "protein_missing_rate",
  needed_covars, cfg$baseline_date_column,
  "death_date", "days_to_death"
)
fwrite(
  paper_dt[, ..source_fields],
  file.path(stage, "paper_cohort_source_fields.tsv.gz"), sep="\t"
)

attrition <- data.table(
  stage=c(
    "raw_olink",
    "olink_complete_covariates_date_white_british",
    "after_relatedness_ID2_rule",
    "after_individual_protein_missingness_le_10pct",
    "after_imputed_genotype_availability",
    "after_complete_10y_observation"
  ),
  N=c(
    nrow(raw_qc),
    nrow(broad),
    nrow(after_rel),
    nrow(after_missing),
    nrow(after_geno),
    nrow(paper_dt)
  )
)
fwrite(attrition, file.path(stage, "cohort_attrition.tsv"), sep="\t")

fwrite(
  data.table(
    kinship_threshold=cfg$kinship_threshold,
    n_related_pairs_in_broad_population=nrow(eligible_pairs),
    n_unique_ID2_removed=length(remove_ids),
    protein_missingness_max=cfg$individual_protein_missingness_max,
    complete_followup_years=cfg$complete_followup_years,
    fixed_effect_rank=qrC$rank
  ),
  file.path(stage, "cohort_build_parameters.tsv"), sep="\t"
)

fwrite(
  hash_table(c(cfg$covariates, cfg$white_british_ids, cfg$relatedness, cfg$death)),
  file.path(stage, "source_input_hashes.tsv"), sep="\t"
)

saveRDS(list(
  definition=view$definition,
  N=view$N,
  rankC=view$rankC,
  canonical_P=view$canonical_P,
  paper_cohort=file.path(stage, "paper_cohort_fixed_effects.rds"),
  attrition=file.path(stage, "cohort_attrition.tsv"),
  source_fields=file.path(stage, "paper_cohort_source_fields.tsv.gz")
), file.path(stage, "manifest.rds"))

finish_stage(stage)
message("Stage 3 complete: N=", view$N, "; fixed-effect rank=", view$rankC, "; ", stage)
