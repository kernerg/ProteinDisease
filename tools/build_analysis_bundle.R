#!/usr/bin/env Rscript
# Assemble the study's aligned inputs without changing protein measurements.
#
# The resampling file defines the analysis cohort. The protein matrix and
# other source exports may contain additional participants. We keep their
# source files intact and record the matching protein rows in the bundle.
arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) != 6L) {
  stop(paste('Usage: build_analysis_bundle.R proteins.rds covariates.tsv',
             'medications.tsv phenotypes.tsv resamples.tsv output.rds'))
}
protein_file <- normalizePath(arguments[1], mustWork = TRUE)
covariate_file <- arguments[2]
medication_file <- arguments[3]
phenotype_file <- arguments[4]
resampling_file <- arguments[5]
output_file <- arguments[6]

# 1. Protect previously generated inputs and the read-only source directory.
# Configure/prepare the run directory before calling this builder.
if (!dir.exists(dirname(output_file))) stop('Create the output directory first: ', dirname(output_file))
output_file <- file.path(normalizePath(dirname(output_file)), basename(output_file))
if (file.exists(output_file)) stop('Output already exists; preserve it or choose a new results directory: ', output_file)
source_root <- Sys.getenv('PD_SOURCE_ROOT')
if (nzchar(source_root)) {
  source_root <- normalizePath(source_root, mustWork = TRUE)
  if (startsWith(output_file, paste0(source_root, '/'))) stop('Generated bundles must be outside SourceData')
}

# Keep IDs as text. Source exports must have one row per participant, except
# the explicitly long disease table (one participant-by-disease record).
read_table <- function(path) {
  read.delim(path, colClasses = 'character', check.names = FALSE,
             stringsAsFactors = FALSE)
}
check_participant_key <- function(table, label) {
  if (!'eid' %in% names(table) || anyNA(table$eid) ||
      any(!nzchar(table$eid)) || anyDuplicated(table$eid)) {
    stop(label, ' must have a unique, nonmissing eid column')
  }
}

# 2. Read the frozen cohort and its shared fold/deletion assignments.
allocation <- read_table(resampling_file)
check_participant_key(allocation, 'Resampling input')
if (!all(c('fold', 'group') %in% names(allocation))) stop('Resampling input needs fold and group')

proteins <- readRDS(protein_file)
source_ids <- rownames(proteins)
stopifnot(is.matrix(proteins), is.numeric(proteins), all(is.finite(proteins)),
          length(source_ids) == nrow(proteins), !anyNA(source_ids),
          !anyDuplicated(source_ids), ncol(proteins) == 2923L,
          !is.null(colnames(proteins)), !anyDuplicated(colnames(proteins)))
if (!all(allocation$eid %in% source_ids)) stop('Some analysis participants are absent from the protein matrix')

# Preserve the canonical protein ordering rather than the incidental order of
# a tabular export. No cohort-sized duplicate protein matrix is written.
ids <- source_ids[source_ids %in% allocation$eid]
protein_rows <- match(ids, source_ids)
stopifnot(length(ids) == nrow(allocation), !anyNA(protein_rows))

align_participants <- function(table, label) {
  check_participant_key(table, label)
  positions <- match(ids, table$eid)
  if (anyNA(positions)) stop(label, ' is missing analysis participants')
  table[positions, , drop = FALSE]
}
numeric_matrix <- function(table, columns) {
  result <- as.matrix(table[, columns, drop = FALSE])
  storage.mode(result) <- 'double'
  if (!all(is.finite(result))) stop('A numeric input contains missing or nonnumeric values')
  rownames(result) <- ids
  result
}

# 3. Align the supplied fixed-effect DESIGN and medication indicators.
# Covariates are already encoded by upstream preparation. Do not silently
# change their reference categories, scaling or missing-value handling here.
covariates <- align_participants(read_table(covariate_file), 'Covariate input')
medications <- align_participants(read_table(medication_file), 'Medication input')
C <- numeric_matrix(covariates, setdiff(names(covariates), 'eid'))
M <- numeric_matrix(medications, setdiff(names(medications), 'eid'))
stopifnot('AGE' %in% colnames(C), all(M %in% 0:1))
allocation <- align_participants(allocation, 'Resampling input')
fold <- as.integer(allocation$fold)
group <- as.integer(allocation$group)
stopifnot(!anyNA(fold), !anyNA(group), setequal(fold, 1:5), setequal(group, 1:50))

# 4. Align all three cumulative statuses separately for every frozen disease.
# Extra source participants are allowed. Selected participants must have one
# complete record for each of the125 disease codes supplied by preparation.
phenotypes <- read_table(phenotype_file)
required <- c('eid', 'code', 'C0', 'C5', 'C10')
stopifnot(all(required %in% names(phenotypes)), !anyNA(phenotypes$code))
codes <- sort(unique(phenotypes$code))
stopifnot(length(codes) == 125L, all(grepl('^[A-Z][0-9]{2}$', codes)))
phenotypes <- phenotypes[phenotypes$eid %in% ids, required]
stopifnot(!anyDuplicated(phenotypes[, c('eid', 'code')]))
outcomes <- setNames(lapply(codes, function(code) {
  disease <- align_participants(phenotypes[phenotypes$code == code, ], paste('Phenotype', code))
  y <- numeric_matrix(disease, c('C0', 'C5', 'C10'))
  stopifnot(nrow(y) == length(ids), all(y %in% 0:1),
            all(y[, 1] <= y[, 2]), all(y[, 2] <= y[, 3]))
  y
}), codes)

# 5. Store the source pointer and row map used by the production workers.
# The full-panel kernel denominator remains2923. Selecting participants does
# not restandardize proteins or change the measured panel's normalization.
protein_input <- list(
  files = list(canonical_X = protein_file),
  canonical_row_index = protein_rows,
  full_kernel_denominator = ncol(proteins)
)
bundle <- list(eid = ids, C = C, M = M, Y = outcomes, codes = codes,
               fold = fold, group = group, d = protein_input)
saveRDS(bundle, output_file, compress = FALSE)
message('Saved aligned bundle: ', length(ids), ' participants, ', length(codes), ' diseases')
