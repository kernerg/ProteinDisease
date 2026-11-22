#!/bin/bash

pdp_find_package_root(){
  local d="${1:-$PWD}"
  d="$(cd "$d" && pwd)"

  while [[ "$d" != "/" ]]; do
    if [[ -f "$d/config.R" && -f "$d/run_pipeline_step_by_step.sh" ]]; then
      printf '%s\n' "$d"
      return 0
    fi

    d="$(dirname "$d")"
  done

  echo "Could not locate ProteinDisease_Paper root" >&2
  return 1
}

set -euo pipefail
HERE="${PROTEINDISEASE_PAPER_PACKAGE_ROOT:-$(pdp_find_package_root "$(dirname "${BASH_SOURCE[0]:-$0}")")}"
CODE="${1:?Usage: bash prediction/run_one_disease.sh CODE k mode}"
K="${2:?Usage: bash prediction/run_one_disease.sh CODE k mode}"
MODE="${3:?Usage: bash prediction/run_one_disease.sh CODE k mode}"
CONFIG="${HERE}/config.R"
Rscript "${HERE}/workflow/prediction/01_prepare_prediction_input.R" "${CONFIG}" "${CODE}" "${K}" "${MODE}"
OUTROOT=$(Rscript "${HERE}/workflow/legacy/R/00_config_value.R" "${CONFIG}" PREDICTION_OUTROOT)
INPUT="${OUTROOT}/model_inputs/${CODE}/$(printf '%s_k%02d.rds' "${MODE}" "${K}")"
Rscript "${HERE}/workflow/prediction/02_run_crossfit_prediction.R" "${CONFIG}" "${INPUT}"
