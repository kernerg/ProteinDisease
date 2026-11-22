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

# Primary continuous-time protein temporal model for one disease.
set -euo pipefail
PACKAGE_ROOT="${PROTEINDISEASE_PAPER_PACKAGE_ROOT:-$(pdp_find_package_root "$(dirname "${BASH_SOURCE[0]:-$0}")")}"
CONFIG="${PACKAGE_ROOT}/config.R"
CODE="${1:?Usage: bash temporal/continuous_time/run_one_disease.sh E11}"

if [[ -z "${SLURM_JOB_ID:-}" || "$(hostname)" != compute-* ]]; then
  echo "ERROR: run this command inside an O2 compute allocation." >&2
  exit 2
fi

module load gcc/14.2.0 R/4.4.2
export R_LIBS_USER=/n/groups/price/gaspard/SOFTWARES/R_4.4.2/libs/

getcfg(){ Rscript --vanilla "${PACKAGE_ROOT}/workflow/legacy/R/00_config_value.R" "${CONFIG}" "$1"; }
CACHE="$(getcfg TEMPORAL_COMMON_CACHE)"
OUTROOT="$(getcfg TEMPORAL_CONTINUOUS_TIME_ROOT)"
SAMPLE_ROOT="$(getcfg LEGACY_INTEGRATED_SAMPLE_ROOT)"
BOUNDARIES="$(getcfg TEMPORAL_CONTINUOUS_BOUNDARIES)"
CENTER="$(getcfg TEMPORAL_CONTINUOUS_TIME_CENTER)"
SCALE="$(getcfg TEMPORAL_CONTINUOUS_TIME_SCALE)"
MAXIT="$(getcfg TEMPORAL_CONTINUOUS_MAXIT)"
PHENO_FUN="$(getcfg LOCALIZATION_PHENOTYPE_FUNCTIONS_FILE)"
PHECODEX="$(getcfg LOCALIZATION_PHECODEX_MAP)"
FIRST_OCC="$(getcfg LOCALIZATION_FIRST_OCCURRENCE_RDS)"
SAMPLE_TABLE="${SAMPLE_ROOT}/${CODE}/integrated_sample_information.tsv"

[[ -s "${CACHE}" ]] || { echo "Missing source-rebuilt temporal cache: ${CACHE}" >&2; exit 2; }
[[ -s "${SAMPLE_TABLE}" ]] || { echo "Missing integrated disease record: ${SAMPLE_TABLE}" >&2; exit 2; }

mkdir -p "${OUTROOT}"
Rscript --vanilla "${PACKAGE_ROOT}/workflow/temporal/continuous_time/01_fit_continuous_time_protein.R" \
  --code "${CODE}" \
  --cache_file "${CACHE}" \
  --sample_table "${SAMPLE_TABLE}" \
  --phenotype_functions_file "${PHENO_FUN}" \
  --functions_file "${PACKAGE_ROOT}/workflow/legacy/fresh_build/01_simulation_functions.R" \
  --phecodex_map "${PHECODEX}" \
  --first_occurrence_rds "${FIRST_OCC}" \
  --out_dir "${OUTROOT}" \
  --boundaries "${BOUNDARIES}" \
  --time_center "${CENTER}" \
  --time_scale "${SCALE}" \
  --maxit "${MAXIT}"
