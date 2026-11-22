# Choose files produced by the primary analysis. SourceData stays read-only.
source_root <- Sys.getenv('PD_SOURCE_ROOT')
run_root <- Sys.getenv('PD_RUN_ROOT')
code_root <- Sys.getenv('PD_EXPANDED_CODE_ROOT')
settings <- list(
  analysis_bundle=file.path(run_root,'shared/intermediates/analysis_bundle.rds'),
  primary_fit_directory=file.path(run_root,'02_pdv/primary/disease_fits'),
  medication_members=file.path(run_root,'selected_pooled_class_members.tsv'),
  backend_script=file.path(code_root,'shared/legacy/workflow/secondary/medication_adjustment/common.R'),
  design_script=file.path(code_root,'shared/design.R'),
  calibration_script=file.path(code_root,'shared/calibration.R'),
  matched_diseases=file.path(run_root,'04_prediction/primary/clinical_comparison/Fig4c_baseline_augmented_liability.tsv'),
  output_directory=file.path(run_root,'02_pdv/secondary/smoking_alcohol'),
  previous_cpdv=NULL
)
