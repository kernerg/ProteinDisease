# Use the same fitting engine, with separate caches for the original non-medication design.
sys.source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'),'shared/folds/config_expanded.R'),environment())
PREDICTION_PRIMARY_ROOT <- Sys.getenv('PD_RUN_ROOT')
