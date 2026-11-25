#!/usr/bin/env Rscript
# Reconstruct published CZ scores; no coefficients are fitted in this step.
# Use the original raw-table rank transformation, before selecting our cohort.
source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'), 'shared/section_paths.R'))
pd_require_compute()
suppressPackageStartupMessages(library(data.table))
e <- new.env(parent=baseenv())
sys.source(pd_code_file('shared/legacy/config.R'), e)
cfg <- as.list(e)
a <- readRDS(pd_result_file('shared/intermediates/analysis_bundle.rds'))
reference <- pd_source_file('intermediate/reference/carrasco_zanini_2024')
weights <- fread(file.path(reference, 'cz_weights.tsv'))
mapping <- fread(file.path(reference, 'cz_protein_to_olink.tsv'))
ready <- fread(file.path(reference, 'cz_model_readiness.tsv'))
ready <- ready[analysis_status=='READY' & !is.na(code)]
stopifnot(nrow(ready)==31L, uniqueN(ready$code)==26L)

# Tied raw NPX values receive average ranks. Missing values receive the mean
# of the transformed values, matching the published-score reconstruction.
rank_normal <- function(x) {
  x <- as.numeric(x)
  ok <- is.finite(x)
  z <- rep(NA_real_, length(x))
  n <- sum(ok)
  if (n>1L) z[ok] <- qnorm((frank(x[ok], ties.method='average')-.5)/n)
  m <- mean(z, na.rm=TRUE)
  if (!is.finite(m)) m <- 0
  z[!is.finite(z)] <- m
  z
}
needed <- unique(weights[cz_disease %in% ready$cz_disease, protein_id])
pmap <- mapping[protein_id %in% needed & protein_mapping_status=='matched' & !is.na(protein_column)]
columns <- sort(unique(pmap$protein_column))
protein <- fread(cfg$RAW_OLINK, select=c('eid', columns), colClasses=list(character='eid'))
stopifnot(!anyDuplicated(protein$eid))
for (column in columns) set(protein, j=column, value=rank_normal(protein[[column]]))
rows <- match(as.character(a$eid), protein$eid)
stopifnot(!anyNA(rows))

# Retain model identity when several published scores map to one disease.
# The downstream comparison, not this reconstruction, selects among scores.
output <- pd_result_file('04_prediction/secondary/published_sparse_scores/model_level')
validation <- identical(Sys.getenv('PD_SCORE_VALIDATION_ONLY'), '1')
if (validation) output <- pd_result_file('provenance/canonical_completion_nov25/CZ_score_replay')
dir.create(output, recursive=TRUE, showWarnings=FALSE)
errors <- list()
for (i in seq_len(nrow(ready))) {
  model_name <- ready$cz_disease[i]
  w <- merge(weights[cz_disease==model_name], pmap[,.(protein_id,protein_column)],
             by='protein_id', all.x=TRUE, sort=FALSE)
  stopifnot(!anyNA(w$protein_column), !anyDuplicated(w$protein_column))
  X <- as.matrix(protein[rows, as.character(w$protein_column), with=FALSE])
  storage.mode(X) <- 'double'
  score <- as.numeric(X %*% as.numeric(w$weight))
  object <- list(code=as.character(ready$code[i]), cz_disease=model_name,
                 eid=as.character(a$eid), score=score)
  destination <- file.path(output,paste0('score_',i,'.rds'))
  if (!file.exists(destination)) saveRDS(object, destination)
  if (validation) {
    old <- readRDS(pd_result_file('04_prediction/secondary/published_sparse_scores/model_level', paste0('score_',i,'.rds')))
    stopifnot(identical(as.character(old$eid),object$eid), identical(as.character(old$code),object$code))
    error <- max(abs(old$score-score))
    stopifnot(error<1e-10)
    errors[[i]] <- data.table(model=i, code=object$code, max_error=error)
  }
}
if (validation) fwrite(rbindlist(errors),file.path(output,'replay_validation.tsv'),sep='\t')
message('Reconstructed ',nrow(ready),' published scores from raw SourceData.')
