sys.source(file.path(Sys.getenv('CANONICAL_PAPER_ROOT'),'config.R'),envir=environment())
cache_key <- Sys.getenv('EXPANDED_CACHE_KEY')
stopifnot(nzchar(cache_key))
LOCALIZATION_SHARED_FULL_PROTEOME_FOLD_SPECTRA_ROOT <- file.path('shared/protein_spectra',cache_key)
SHARED_FULL_PROTEOME_FOLD_SPECTRA_ROOT <- LOCALIZATION_SHARED_FULL_PROTEOME_FOLD_SPECTRA_ROOT
LOCALIZATION_BIVARIATE_UNBOUNDED_PRIMARY_ROOT <- '03_localization/primary/disease_fits'
PREDICTION_HYBRID_PRIMARY_ROOT <- '04_prediction/primary/crossfit'
PREDICTION_HYBRID_REMAINDER_FOLD_SPECTRA_ROOT <- '04_prediction/primary/crossfit/remainder_spectra'
