#!/usr/bin/env bash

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
PACKAGE_ROOT="${PROTEINDISEASE_PAPER_PACKAGE_ROOT:-$(pdp_find_package_root "$(dirname "${BASH_SOURCE[0]:-$0}")")}"
MODALITY="${1:?Usage: bash temporal/model_d/run_broad_window_one_disease.sh protein|snp CODE [config.R]}"
CODE="${2:?Usage: bash temporal/model_d/run_broad_window_one_disease.sh protein|snp CODE [config.R]}"
CONFIG="${3:-${PACKAGE_ROOT}/config.R}"
[[ "${MODALITY}" == protein || "${MODALITY}" == snp ]] || { echo "Invalid modality: ${MODALITY}" >&2; exit 2; }
[[ "${CODE}" =~ ^[A-Z][0-9][0-9]$ ]] || { echo "Invalid ICD code: ${CODE}" >&2; exit 2; }
module load gcc/14.2.0 R/4.4.2
export R_LIBS_USER=/n/groups/price/gaspard/SOFTWARES/R_4.4.2/libs/
Rscript --vanilla "${PACKAGE_ROOT}/workflow/temporal/model_d/01_fit_broad_window_model_d.R" "${CONFIG}" "${MODALITY}" "${CODE}"
Rscript --vanilla "${PACKAGE_ROOT}/workflow/temporal/model_d/02_infer_broad_window_model_d.R" "${CONFIG}" "${MODALITY}" "${CODE}"
