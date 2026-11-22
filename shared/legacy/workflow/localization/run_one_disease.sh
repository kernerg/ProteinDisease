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

# ============================================================
# One-disease localization worker.
#
# Shared protein/fold caches are READ ONLY here.
# Build them once with prepare_common.sh before launching an array.
# ============================================================

set -euo pipefail

HERE="${PROTEINDISEASE_PAPER_PACKAGE_ROOT:-$(pdp_find_package_root "$(dirname "${BASH_SOURCE[0]:-$0}")")}"
CONFIG="${HERE}/config.R"

CODE="${1:-E11}"
INPUT_MODE="${2:-historical_exact}"
KREMOVE="${3:-0}"
OUTROOT_OVERRIDE="${4:-}"

get_cfg() {
  Rscript "${HERE}/workflow/legacy/R/00_config_value.R" "${CONFIG}" "$1"
}

OUTROOT="${OUTROOT_OVERRIDE:-$(get_cfg LOCALIZATION_OUTROOT)}"

N_FOLDS="$(get_cfg LOCALIZATION_N_FOLDS)"
FOLD_SEED="$(get_cfg LOCALIZATION_FOLD_SEED)"
BOOTSTRAP_REPS="$(get_cfg LOCALIZATION_BOOTSTRAP_REPS)"
MAXIT="$(get_cfg LOCALIZATION_MAXIT)"
K_VALUES="$(get_cfg LOCALIZATION_K_VALUES)"

HIST_CACHE="$(get_cfg LOCALIZATION_HISTORICAL_CACHE)"
SHARED_FOLD_MAP="$(get_cfg SHARED_FOLD_MAP)"

PHENOTYPE_FUNCTIONS_FILE="$(get_cfg LOCALIZATION_PHENOTYPE_FUNCTIONS_FILE)"
PHECODEX_MAP="$(get_cfg LOCALIZATION_PHECODEX_MAP)"
FIRST_OCCURRENCE_RDS="$(get_cfg LOCALIZATION_FIRST_OCCURRENCE_RDS)"
INTEGRATED_ROOT="$(get_cfg LOCALIZATION_INTEGRATED_SAMPLE_ROOT)"

SCRIPT="${HERE}/workflow/localization/run_proteomic_localization_shared_folds.R"


case "${INPUT_MODE}" in

  historical_exact)

    CACHE="${HIST_CACHE}"
    RUN_ROOT="${OUTROOT}/historical_exact"
    ;;

  standalone)

    COMMON_DIR="${OUTROOT}/_standalone_common/remove_PPC1_to_$(printf '%02d' "${KREMOVE}")"

    CACHE="${COMMON_DIR}/common_localization_cache.rds"
    MATRIX_FILE="${COMMON_DIR}/protein_matrix.rds"

    if [[ "${KREMOVE}" -eq 0 ]]; then
      RUN_ROOT="${OUTROOT}/full_proteome"
    else
      RUN_ROOT="${OUTROOT}/remove_PPC1_to_$(printf '%02d' "${KREMOVE}")"
    fi

    [[ -s "${MATRIX_FILE}" ]] || {
      echo "ERROR: missing shared localization protein matrix:" >&2
      echo "  ${MATRIX_FILE}" >&2
      echo "Run prepare_common.sh before disease jobs." >&2
      exit 2
    }
    ;;

  *)

    echo "INPUT_MODE must be historical_exact or standalone" >&2
    exit 2
    ;;
esac


[[ -s "${CACHE}" ]] || {
  echo "ERROR: missing shared localization cache:" >&2
  echo "  ${CACHE}" >&2
  exit 2
}

[[ -s "${SHARED_FOLD_MAP}" ]] || {
  echo "ERROR: missing shared fold map:" >&2
  echo "  ${SHARED_FOLD_MAP}" >&2
  echo "Run: bash run_pipeline_step_by_step.sh 04_shared_folds" >&2
  exit 2
}


# ------------------------------------------------------------
# Shared fold caches MUST have been prepared and verified.
# ------------------------------------------------------------

CACHE_DIR="${RUN_ROOT}/_common_5fold_cache"

[[ -s "${CACHE_DIR}/COMPLETE" ]] || {
  echo "ERROR: shared localization caches are not verified complete:" >&2
  echo "  ${CACHE_DIR}" >&2
  echo "Refusing to build them from a disease worker." >&2
  exit 2
}

for f in $(seq 1 "${N_FOLDS}"); do

  [[ -s "${CACHE_DIR}/training80_fold${f}_feature_spectral.rds" ]] || {
    echo "ERROR: missing training fold ${f} cache" >&2
    exit 2
  }

  [[ -s "${CACHE_DIR}/heldout20_fold${f}_feature_spectral.rds" ]] || {
    echo "ERROR: missing held-out fold ${f} cache" >&2
    exit 2
  }

done


# ------------------------------------------------------------
# Completed diseases are immutable/reused.
# ------------------------------------------------------------

SUMMARY_FILE="${RUN_ROOT}/${CODE}/localization_summary.tsv"

if [[ -s "${SUMMARY_FILE}" ]]; then
  echo "Localization already complete: ${SUMMARY_FILE}"
  exit 0
fi


mkdir -p "${RUN_ROOT}"

echo "Localization disease : ${CODE}"
echo "Input mode           : ${INPUT_MODE}"
echo "PPCs removed         : ${KREMOVE}"
echo "Cache                : ${CACHE}"
echo "Output root          : ${RUN_ROOT}"


Rscript "${SCRIPT}" \
  --code "${CODE}" \
  --cache_file "${CACHE}" \
  --phenotype_functions_file "${PHENOTYPE_FUNCTIONS_FILE}" \
  --phecodex_map "${PHECODEX_MAP}" \
  --first_occurrence_rds "${FIRST_OCCURRENCE_RDS}" \
  --sample_table "${INTEGRATED_ROOT}/${CODE}/integrated_sample_information.tsv" \
  --out_root "${RUN_ROOT}" \
  --K_values "${K_VALUES}" \
  --n_folds "${N_FOLDS}" \
  --fold_seed "${FOLD_SEED}" \
  --fold_map_file "${SHARED_FOLD_MAP}" \
  --bootstrap_reps "${BOOTSTRAP_REPS}" \
  --maxit "${MAXIT}"
