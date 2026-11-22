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

# Submit the 126-disease localization array with scheduler-level logs.
set -euo pipefail
HERE="${PROTEINDISEASE_PAPER_PACKAGE_ROOT:-$(pdp_find_package_root "$(dirname "${BASH_SOURCE[0]:-$0}")")}"
CONFIG="${HERE}/config.R"
MODE="${1:-historical_exact}"
KREMOVE="${2:-0}"

get_cfg() {
  Rscript "${HERE}/workflow/legacy/R/00_config_value.R" "${CONFIG}" "$1"
}
DISEASE_LIST="$(get_cfg DISEASE_LIST)"
OUTROOT="$(get_cfg LOCALIZATION_OUTROOT)"
N="$(awk '$1 ~ /^[A-Z][0-9][0-9]$/ {n++} END{print n+0}' "${DISEASE_LIST}")"
LOGDIR="${OUTROOT}/logs_${MODE}_k$(printf '%02d' "${KREMOVE}")"
mkdir -p "${LOGDIR}"

# The phenotype-independent fold caches are intentionally built on a compute
# node (the smoke test does this).  Do not perform that heavy step on a login
# node during sbatch submission.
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
N_FOLDS="$(get_cfg LOCALIZATION_N_FOLDS)"
[[ -s "${RUN_ROOT}/_common_5fold_cache/COMPLETE" ]] || {
  echo "Missing verified localization COMPLETE marker under ${RUN_ROOT}/_common_5fold_cache" >&2
  exit 2
}
for f in $(seq 1 "${N_FOLDS}"); do
  for kind in training80 heldout20; do
    cache="${RUN_ROOT}/_common_5fold_cache/${kind}_fold${f}_feature_spectral.rds"
    [[ -s "${cache}" ]] || {
      echo "Missing localization common cache: ${cache}" >&2
      echo "Build it first on a compute node with:" >&2
      echo "  bash ${HERE}/workflow/localization/prepare_common.sh ${MODE} ${KREMOVE}" >&2
      echo "or run the end-to-end smoke test." >&2
      exit 2
    }
  done
done

export LOCALIZATION_INPUT_MODE="${MODE}"
export LOCALIZATION_KREMOVE="${KREMOVE}"

sbatch \
  --array=1-"${N}"%20 \
  --output="${LOGDIR}/%A_%a.out" \
  --error="${LOGDIR}/%A_%a.err" \
  --export=ALL,LOCALIZATION_INPUT_MODE="${MODE}",LOCALIZATION_KREMOVE="${KREMOVE}" \
  "${HERE}/workflow/localization/slurm/localization_array.slurm"
