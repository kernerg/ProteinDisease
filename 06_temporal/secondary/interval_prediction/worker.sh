#!/usr/bin/env bash
# Run one interval-prediction stage. Fit and jackknife stages use compute nodes.
# Configure the package first; choose your cluster resources outside this file.
set -euo pipefail
code_root=${PD_EXPANDED_CODE_ROOT:?Configure the package first}
run_root=${PD_RUN_ROOT:?Set PD_RUN_ROOT}
code_directory=06_temporal/secondary/interval_prediction
results_directory=$run_root/$code_directory
stage=${1:?Choose prepare, fit, jackknife or collect}
shift
case "$stage" in
  prepare | collect | jackknife)
    exec bash "$code_root/tools/run_r.sh" "$code_directory/$stage.R" "$@"
    ;;
  fit)
    disease=${1:-}
    if [[ -z "$disease" ]]; then
      task=${SLURM_ARRAY_TASK_ID:?Supply a disease code or SLURM array task ID}
      [[ "$task" =~ ^[1-9][0-9]*$ ]] || { echo 'Invalid task ID' >&2; exit 2; }
      disease=$(sed -n "${task}p" "$results_directory/codes.txt")
    fi
    [[ "$disease" =~ ^[A-Z][0-9]{2}$ ]] || { echo 'Invalid disease code' >&2; exit 2; }
    export TEMPORAL_PREDICTION_DISEASE=$disease
    exec bash "$code_root/tools/run_r.sh" "$code_directory/run.R" \
      "$code_root/$code_directory/config.R" "$disease" "$results_directory"
    ;;
  *) echo 'Choose prepare, fit, jackknife or collect' >&2; exit 2 ;;
esac
