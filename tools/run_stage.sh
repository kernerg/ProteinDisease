#!/usr/bin/env bash
# Run one stage from a configured shell. Use an external scheduler for fits.
set -euo pipefail
umask 077
code_root=${PD_EXPANDED_CODE_ROOT:?Source tools/configure.sh from the checkout root}
run_root=${PD_RUN_ROOT:?Set PD_RUN_ROOT}
stage=${1:?Supply a stage}
shift
cd "$run_root"
case "$stage" in
  pdv-fit) script=02_pdv/primary/disease_fits/pdv.R ;;
  pdv-collect) script=02_pdv/primary/disease_fits/collect_pdv.R ;;
  ppc-fit) script=02_pdv/primary/proteomic_axes/ppc_expanded.R ;;
  ppc-proteome-variance) script=02_pdv/primary/proteomic_axes/ppc_proteome_variance.R ;;
  ppc-collect) script=02_pdv/primary/proteomic_axes/ppc_collect.R ;;
  stable-proteins) script=tables/main/find_stable_proteins.R ;;
  quantify-leading-proteins) script=tables/main/quantify_leading_proteins.R ;;
  localization-collect) script=03_localization/primary/collect.R ;;
  fold-recovery-collect) script=04_prediction/secondary/fold_recovery_uncertainty/collect.R ;;
  medication-free-collect) script=04_prediction/secondary/no_targeted_medication/recalibrate.R ;;
  training-size-fit) script=04_prediction/secondary/training_size/fit.R ;;
  training-size-collect) script=04_prediction/secondary/training_size/collect.R ;;
  prediction-uncertainty) script=04_prediction/primary/uncertainty/prediction_errors.R ;;
  clinical-fit) script=04_prediction/primary/clinical/run.R ;;
  clinical-evaluate) script=04_prediction/primary/clinical/uncertainty.R ;;
  clinical-summarize) exec Rscript "$code_root/04_prediction/primary/clinical/collect.R" "$run_root" ;;
  clinical-collect) script=04_prediction/primary/clinical/uncertainty.R ;;
  snp-prepare) script=05_cross_modality/primary/fig5a/prepare.R ;;
  snp-geometry) script=05_cross_modality/primary/fig5a/geometry.R ;;
  snp-fit) script=05_cross_modality/primary/fig5a/fit.R ;;
  snp-collect) script=05_cross_modality/primary/fig5a/collect.R ;;
  joint-geometry) script=05_cross_modality/primary/fig5b/prepare_geometry.R ;;
  joint-fit) script=05_cross_modality/primary/fig5b/fig5b.R ;;
  joint-collect) script=05_cross_modality/primary/fig5b/fig5b_collect.R ;;
  impute-status) script=02_pdv/secondary/smoking_alcohol_imputed/prepare.R ;;
  imputed-cpdv) script=02_pdv/secondary/smoking_alcohol_imputed/thresholds.R ;;
  imputed-pdv) script=02_pdv/secondary/smoking_alcohol_imputed/fit.R ;;
  imputed-collect) script=02_pdv/secondary/smoking_alcohol_imputed/collect.R ;;
  environment-extract) exec python3 "$code_root/02_pdv/secondary/environment/extract_baseline.py" "$@" ;;
  environment-prepare) script=02_pdv/secondary/environment_imputed/prepare.R ;;
  environment-fit) script=02_pdv/secondary/environment_imputed/fit.R ;;
  environment-collect) script=02_pdv/secondary/environment_imputed/collect.R ;;
  environment-check) script=02_pdv/secondary/environment_imputed/check_stability.R ;;
  environment-validate) script=02_pdv/secondary/environment_imputed/validate.R ;;
  protein-geometry-cache) script=shared/build_protein_geometries.R ;;
  temporal-fit) script=06_temporal/primary/temporal.R ;;
  temporal-collect) script=06_temporal/primary/temporal_collect.R ;;
  cz-refit-prepare) script=04_prediction/secondary/refitted_CZ_panels/prepare.R ;;
  cz-refit-fit) script=04_prediction/secondary/refitted_CZ_panels/fit.R ;;
  cz-refit-collect) script=04_prediction/secondary/refitted_CZ_panels/collect.R ;;
  hybrid-recalibrate-fit) script=04_prediction/secondary/recalibrated_hybrid/fit.R ;;
  hybrid-recalibrate-collect) script=04_prediction/secondary/recalibrated_hybrid/collect.R ;;
  fe-only-fit) script=04_prediction/secondary/leading_FE_vs_remaining_proteome/fit.R ;;
  fe-only-collect) script=04_prediction/secondary/leading_FE_vs_remaining_proteome/collect.R ;;
  interval-diagnostics) script=06_temporal/secondary/interval_prediction/diagnostics/evaluate.R ;;
  interval-diagnostics-collect) script=06_temporal/secondary/interval_prediction/diagnostics/collect.R ;;
  moment-validation-fit) script=05_cross_modality/secondary/gaussian_validation/fit.R ;;
  moment-validation-collect) script=05_cross_modality/secondary/gaussian_validation/collect.R ;;
  bpr-weights) script=02_pdv/secondary/biological_proportion/prepare_weights.R ;;
  bpr-fit) script=02_pdv/secondary/biological_proportion/fit.R ;;
  bpr-collect) script=02_pdv/secondary/biological_proportion/collect.R ;;
  *) printf 'Unknown stage: %s\n' "$stage" >&2; exit 2 ;;
esac
exec Rscript "$code_root/$script" "$@"
