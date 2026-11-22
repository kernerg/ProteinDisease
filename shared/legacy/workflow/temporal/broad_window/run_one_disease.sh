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

# Backfill temporal broad-window inference for one already-fitted disease.
set -euo pipefail
PACKAGE_ROOT="${PROTEINDISEASE_PAPER_PACKAGE_ROOT:-$(pdp_find_package_root "$(dirname "${BASH_SOURCE[0]:-$0}")")}"
CONFIG="${2:-${PACKAGE_ROOT}/config.R}"
CODE="${1:?Usage: bash temporal/broad_window/run_one_disease.sh E11 [config.R]}"

[[ "${CODE}" =~ ^[A-Z][0-9][0-9]$ ]] || { echo "Invalid ICD-10 code: ${CODE}" >&2; exit 2; }

module load gcc/14.2.0 R/4.4.2
export R_LIBS_USER=/n/groups/price/gaspard/SOFTWARES/R_4.4.2/libs/

getcfg(){ Rscript --vanilla "${PACKAGE_ROOT}/workflow/legacy/R/00_config_value.R" "${CONFIG}" "$1"; }
ROOT="$(getcfg TEMPORAL_BROAD_WINDOW_ROOT)"
INPUT="${ROOT}/model_inputs/${CODE}/trivariate_full_k00.rds"
FITDIR="${ROOT}/model_fits/${CODE}/trivariate_full_k00"
FIT="${FITDIR}/fit.rds"

if [[ ! -s "${INPUT}" || ! -s "${FIT}" ]]; then
  echo "SKIP ${CODE}: existing unrestricted full-K temporal input/fit is absent."
  exit 0
fi

OUT="${FITDIR}/temporal_inference.tsv"
if [[ -s "${OUT}" ]] && Rscript --vanilla -e 'suppressPackageStartupMessages(library(data.table));x<-fread(commandArgs(TRUE)[1]);quit(status=if(nrow(x)==1L&&"inference_complete"%in%names(x)&&isTRUE(as.logical(x$inference_complete[1])))0L else 1L)' "${OUT}"; then
  echo "Temporal inference already complete: ${OUT}"
  exit 0
fi

Rscript --vanilla "${PACKAGE_ROOT}/workflow/temporal/broad_window/01_infer_trivariate_fullK.R" \
  "${CONFIG}" "${CODE}"
