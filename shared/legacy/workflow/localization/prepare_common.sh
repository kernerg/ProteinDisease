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
CONFIG="${HERE}/config.R"

MODE="${1:-historical_exact}"
KREMOVE="${2:-0}"
OUTROOT_OVERRIDE="${3:-}"

module load gcc/14.2.0 >/dev/null 2>&1 || true
module load R/4.4.2 >/dev/null 2>&1 || true

export R_LIBS_USER="${R_LIBS_USER:-/n/groups/price/gaspard/SOFTWARES/R_4.4.2/libs/}"

get_cfg() {
  Rscript "${HERE}/workflow/legacy/R/00_config_value.R" "${CONFIG}" "$1"
}

OUTROOT="${OUTROOT_OVERRIDE:-$(get_cfg LOCALIZATION_OUTROOT)}"

HIST_CACHE="$(get_cfg LOCALIZATION_HISTORICAL_CACHE)"
SHARED_FOLD_MAP="$(get_cfg SHARED_FOLD_MAP)"

N_FOLDS="$(get_cfg LOCALIZATION_N_FOLDS)"
FOLD_SEED="$(get_cfg LOCALIZATION_FOLD_SEED)"
MAXIT="$(get_cfg LOCALIZATION_MAXIT)"

SCRIPT="${HERE}/workflow/localization/run_proteomic_localization_shared_folds.R"


[[ -s "${SHARED_FOLD_MAP}" ]] || {
  echo "ERROR: shared fold map missing:" >&2
  echo "  ${SHARED_FOLD_MAP}" >&2
  echo "Run: bash run_pipeline_step_by_step.sh 04_shared_folds" >&2
  exit 2
}


case "${MODE}" in

  historical_exact)

    RUN_ROOT="${OUTROOT}/historical_exact"
    ;;

  standalone)

    if [[ "${KREMOVE}" -eq 0 ]]; then
      RUN_ROOT="${OUTROOT}/full_proteome"
    else
      RUN_ROOT="${OUTROOT}/remove_PPC1_to_$(printf '%02d' "${KREMOVE}")"
    fi
    ;;

  *)

    echo "MODE must be historical_exact or standalone" >&2
    exit 2
    ;;
esac


mkdir -p "${RUN_ROOT}"


# ------------------------------------------------------------
# Lock BEFORE constructing either the common protein cache
# or the fold caches.
# ------------------------------------------------------------

exec 9>"${RUN_ROOT}/.prepare_common.lock"

if command -v flock >/dev/null 2>&1; then
  flock 9
fi


# ------------------------------------------------------------
# Construct/reuse the common protein cache ONCE.
# ------------------------------------------------------------

case "${MODE}" in

  historical_exact)

    CACHE="${HIST_CACHE}"
    ;;

  standalone)

    export PROTEINDISEASE_PAPER_LOCALIZATION_OUTROOT="${OUTROOT}"

    CACHE="$(
      Rscript "${HERE}/workflow/localization/00_prepare_standalone_cache.R" \
        "${CONFIG}" "${KREMOVE}" |
        tail -1
    )"
    ;;
esac


[[ -s "${CACHE}" ]] || {
  echo "ERROR: missing common localization cache:" >&2
  echo "  ${CACHE}" >&2
  exit 2
}


CACHE_DIR="${RUN_ROOT}/_common_5fold_cache"
COMPLETE="${CACHE_DIR}/COMPLETE"

mkdir -p "${CACHE_DIR}"


files=()

for f in $(seq 1 "${N_FOLDS}"); do

  files+=(
    "${CACHE_DIR}/training80_fold${f}_feature_spectral.rds"
  )

  files+=(
    "${CACHE_DIR}/heldout20_fold${f}_feature_spectral.rds"
  )

done


all_present=1

for f in "${files[@]}"; do
  [[ -s "${f}" ]] || all_present=0
done


# Only trust caches carrying the post-fix COMPLETE marker.
if [[ -s "${COMPLETE}" && "${all_present}" -eq 1 ]]; then

  echo "Localization fold caches already verified complete:"
  echo "  ${CACHE_DIR}"

  exit 0
fi


# ------------------------------------------------------------
# Pre-fix files may be non-empty but corrupted.
# Rebuild the entire shared fold-cache set coherently.
# ------------------------------------------------------------

rm -f "${COMPLETE}"

echo "Building localization fold caches once (exclusive writer)..."


Rscript "${SCRIPT}" \
  --prepare_cache \
  --overwrite \
  --cache_file "${CACHE}" \
  --out_root "${RUN_ROOT}" \
  --n_folds "${N_FOLDS}" \
  --fold_seed "${FOLD_SEED}" \
  --fold_map_file "${SHARED_FOLD_MAP}" \
  --maxit "${MAXIT}"


# ------------------------------------------------------------
# Verify that every generated RDS can actually be deserialized.
# Only then publish COMPLETE.
# ------------------------------------------------------------

Rscript --vanilla - "${files[@]}" <<'RS'

files <- commandArgs(trailingOnly = TRUE)

for (f in files) {

  if (
    !file.exists(f) ||
    is.na(file.info(f)$size) ||
    file.info(f)$size <= 0
  ) {
    stop("Missing/empty localization cache: ", f)
  }

  x <- tryCatch(
    readRDS(f),
    error = function(e) {
      stop(
        "Unreadable localization cache: ",
        f,
        " :: ",
        conditionMessage(e)
      )
    }
  )

  rm(x)
  gc(FALSE)
}

RS


tmp="${COMPLETE}.tmp.$$"

printf \
  'mode\t%s\nkremove\t%s\nbuilt_at\t%s\n' \
  "${MODE}" \
  "${KREMOVE}" \
  "$(date -Is)" \
  > "${tmp}"

mv -f "${tmp}" "${COMPLETE}"

echo "Localization common caches ready:"
echo "  ${CACHE_DIR}"
