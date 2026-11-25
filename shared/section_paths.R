# Resolve this release using only the configured code, SourceData and results roots.
# Source tools/configure.sh before running an analysis. Nothing here fits a model.
pd_code <- Sys.getenv('PD_EXPANDED_CODE_ROOT')
pd_source <- Sys.getenv('PD_SOURCE_ROOT')
pd_results <- Sys.getenv('PD_RUN_ROOT')
if (!all(nzchar(c(pd_code,pd_source,pd_results)))) {
  stop('Set PD_SOURCE_ROOT and PD_RUN_ROOT, then source tools/configure.sh.')
}
pd_source_file <- function(...) file.path(pd_source,...)
pd_result_file <- function(...) file.path(pd_results,...)
pd_code_file <- function(...) file.path(pd_code,...)
pd_work_directory <- function(relative) {
  path <- pd_result_file(relative)
  dir.create(path,recursive=TRUE,showWarnings=FALSE)
  setwd(path)
  invisible(path)
}
pd_load_primary <- function() {
  # Use the production estimator and the shared current covariate/calibration code.
  # All source() calls are tied to this checkout, rather than an old O2 checkout.
  sys.source(pd_code_file('shared/legacy/workflow/secondary/medication_adjustment/common.R'),envir=.GlobalEnv)
  sys.source(pd_code_file('shared/design.R'),envir=.GlobalEnv)
  sys.source(pd_code_file('shared/calibration.R'),envir=.GlobalEnv)
}
pd_members_file <- function() pd_result_file('selected_pooled_class_members.tsv')
pd_require_compute <- function() {
  if (!nzchar(Sys.getenv('SLURM_JOB_ID')) && Sys.getenv('PD_ALLOW_LOCAL_TESTS')!='1')
    stop('Run this data preparation or fitting stage in a SLURM compute allocation.')
}
