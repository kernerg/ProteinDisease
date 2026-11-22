#!/bin/bash
set -euo pipefail
umask 077
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
cd "${PD_RUN_ROOT:?Set PD_RUN_ROOT}"
test -s 02_pdv/primary/VALIDATED
export EXPANDED_DISEASE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" fold_jobs/codes.txt)
export EXPANDED_CACHE_KEY=$EXPANDED_DISEASE
test -n "$EXPANDED_DISEASE"
config=fold_jobs/config_expanded.R
case "$1" in
cache)
  Rscript fold_jobs/00_prepare_shared_full_proteome_fold_spectra.R "$config"
  Rscript fold_jobs/00_prepare_shared_nested_fold_full_proteome_spectra.R "$config"
  ;;
localization)
  Rscript fold_jobs/01_run_P50_bivariate_unbounded_lowrank_reml_C0_C10minusC0.R "$config" "$EXPANDED_DISEASE"
  ;;
prediction)
  Rscript fold_jobs/01_prepare_baseline_incident_C0_C10_input.R "$config" "$EXPANDED_DISEASE"
  Rscript fold_jobs/02_run_nested_crossfit_hybrid_topK_fixed_remainder_bivariate_unbounded_C0_C10minusC0.R "$config" "$EXPANDED_DISEASE"
  ;;
esac
