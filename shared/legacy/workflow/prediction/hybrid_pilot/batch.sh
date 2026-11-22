#!/usr/bin/env bash
set -euo pipefail
printf 'Hybrid batch starting: host=%s job=%s package=%s\n' "$(hostname)" "${SLURM_JOB_ID:-unset}" "${1:-unset}"
[[ $# -eq 3 ]] || { echo 'Expected PACKAGE TAG CODE' >&2; exit 2; }
module load gcc/14.2.0
module load R/4.4.2
cd "$1"
exec bash "$1/run_pipeline_step_by_step.sh" 41h_prediction_hybrid_run "$2" "$3"
