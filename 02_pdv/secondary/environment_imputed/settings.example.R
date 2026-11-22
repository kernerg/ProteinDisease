# Select the approved source/analysis roots for your installation. This analysis
# writes only beneath PD_RUN_ROOT; no individual data belong in the repository.
run_root<-Sys.getenv('PD_RUN_ROOT')
code_root<-Sys.getenv('PD_EXPANDED_CODE_ROOT')
stopifnot(nzchar(run_root),nzchar(code_root))
settings<-list(
 geometry_cache_directory=file.path(run_root,'02_pdv/secondary/shared_geometry_imputed'),
 geometry_cache_helpers=file.path(code_root,'shared/protein_geometry_cache.R'),
 analysis_bundle=file.path(run_root,'02_pdv/secondary/smoking_alcohol_imputed/imputed_inputs.rds'),
 environment_design=file.path(run_root,'02_pdv/secondary/environment_imputed/environment_design.rds'),
 output_directory=file.path(run_root,'02_pdv/secondary/environment_imputed'),
 comparator_directory=file.path(run_root,'02_pdv/secondary/smoking_alcohol_imputed'),
 shared_helpers=file.path(code_root,'02_pdv/secondary/smoking_alcohol/helpers.R'),
 backend_script=file.path(code_root,'shared/legacy/workflow/secondary/medication_adjustment/common.R'),
 design_script=file.path(code_root,'shared/design.R'),
 calibration_script=file.path(code_root,'shared/calibration.R'),
 medication_members=file.path(run_root,'selected_pooled_class_members.tsv'),
 matched_diseases=file.path(run_root,'04_prediction/primary/clinical_comparison/Fig4c_baseline_augmented_liability.tsv')
)
