#!/usr/bin/env bash
# Run clinical model fitting or its held-out uncertainty evaluation.
# Fitting runs the 26-disease comparison; uncertainty evaluates saved scores.
set -euo pipefail
stage=${1:?Supply run or uncertainty}
shift
case "$stage" in run | uncertainty) ;; *) echo 'Choose run or uncertainty' >&2; exit 2 ;; esac
exec bash "${PD_EXPANDED_CODE_ROOT:?Configure the package first}/tools/run_r.sh" \
  "04_prediction/primary/clinical/$stage.R" "$@"
