#!/usr/bin/env bash
# Run one packaged external-score stage using the configured inputs/results.
# Any SLURM array identifier is passed through unchanged to the R worker.
set -euo pipefail
stage=${1:?Supply an external-score script name without .R}
shift
case "$stage" in *[!a-zA-Z0-9_]*) echo 'Invalid script name' >&2; exit 2 ;; esac
exec bash "${PD_EXPANDED_CODE_ROOT:?Configure the package first}/tools/run_r.sh" \
  "04_prediction/secondary/external_scores/$stage.R" "$@"
