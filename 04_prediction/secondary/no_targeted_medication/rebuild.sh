#!/usr/bin/env bash
# Rebuild the archived sensitivity from SourceData, with isolated caches/results.
# Run prepare once, then protein CODE and clinical CODE on compute nodes, then collect.
set -euo pipefail
: "${PD_SOURCE_ROOT:?Configure SourceData first}"
: "${PD_RUN_ROOT:?Configure the overall results root first}"
: "${PD_EXPANDED_CODE_ROOT:?Source tools/configure.sh first}"
test -n "${SLURM_JOB_ID:-}"
main_results=$PD_RUN_ROOT
code_root=$PD_EXPANDED_CODE_ROOT
export PD_RUN_ROOT="$main_results/04_prediction/secondary/no_targeted_medication/rebuilt"
cd "$code_root"
source tools/configure.sh
sensitivity="$code_root/04_prediction/secondary/no_targeted_medication"
case "${1:?Supply prepare, protein CODE, clinical CODE, or collect}" in
prepare)
  Rscript tools/import_prepared_inputs.R "$PD_SOURCE_ROOT" "$PD_SOURCE_ROOT/intermediate/medications/all_disease/inputs.rds" "$PD_SOURCE_ROOT/intermediate/medications/all_disease/selected_pooled_class_members.tsv" "$PD_RUN_ROOT"
  bash tools/prepare_run.sh "$PD_SOURCE_ROOT/intermediate/medications/all_disease/selected_pooled_class_members.tsv"
  cp "$sensitivity/original_design.R" "$PD_RUN_ROOT/design.R"
  Rscript 04_prediction/secondary/published_sparse_scores/reconstruct.R
  ;;
protein)
  export EXPANDED_DISEASE=${2:?Supply disease code}
  export EXPANDED_CACHE_KEY=$EXPANDED_DISEASE
  cd "$PD_RUN_ROOT"
  config="$sensitivity/config_original.R"
  Rscript "$sensitivity/fit_original_pdv.R" "$EXPANDED_DISEASE"
  Rscript fold_jobs/00_prepare_shared_full_proteome_fold_spectra.R "$config"
  Rscript fold_jobs/00_prepare_shared_nested_fold_full_proteome_spectra.R "$config"
  Rscript fold_jobs/01_prepare_baseline_incident_C0_C10_input.R "$config" "$EXPANDED_DISEASE"
  Rscript fold_jobs/02_run_nested_crossfit_hybrid_topK_fixed_remainder_bivariate_unbounded_C0_C10minusC0.R "$config" "$EXPANDED_DISEASE"
  ;;
localization)
  export EXPANDED_DISEASE=${2:?Supply disease code}
  export EXPANDED_CACHE_KEY=$EXPANDED_DISEASE
  cd "$PD_RUN_ROOT"
  Rscript "$sensitivity/fit_original_pdv.R" "$EXPANDED_DISEASE"
  Rscript fold_jobs/00_prepare_shared_full_proteome_fold_spectra.R "$sensitivity/config_original.R"
  Rscript fold_jobs/01_run_P50_bivariate_unbounded_lowrank_reml_C0_C10minusC0.R "$sensitivity/config_original.R" "$EXPANDED_DISEASE"
  ;;
collect-localization)
  cd "$PD_RUN_ROOT"
  Rscript "$sensitivity/collect_original_pdv.R"
  Rscript "$code_root/03_localization/primary/collect.R"
  ;;
clinical)
  export EXPANDED_CACHE_KEY=${2:?Supply disease code}
  cd "$PD_RUN_ROOT"
  Rscript "$sensitivity/fit_clinical.R" "$sensitivity/config_original.R" "$2"
  ;;
collect)
  cd "$PD_RUN_ROOT"
  Rscript "$sensitivity/collect_archived.R"
  Rscript "$sensitivity/recalibrate.R" "$PD_RUN_ROOT/03_baseline_augmented_prediction" "$PD_ANALYSIS_BUNDLE" "$main_results/04_prediction/secondary/no_targeted_medication" "$code_root/shared/marginal_interval_prediction.R"
  ;;
*) echo 'Unknown rebuild stage' >&2; exit 2 ;;
esac
