sys.source(file.path(Sys.getenv("CANONICAL_PAPER_ROOT"), "config.R"),envir=environment())
code<-Sys.getenv('TEMPORAL_PREDICTION_DISEASE')
stopifnot(nzchar(code))
SHARED_FULL_PROTEOME_FOLD_SPECTRA_ROOT<-file.path(file.path(Sys.getenv("PD_RUN_ROOT"), "shared/intermediates/fold_spectra"),code)
