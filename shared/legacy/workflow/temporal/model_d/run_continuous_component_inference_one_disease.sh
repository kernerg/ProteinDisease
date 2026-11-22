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
MODALITY="${1:?Usage: bash temporal/model_d/run_continuous_component_inference_one_disease.sh protein|snp CODE [config.R]}"
CODE="${2:?Usage: bash temporal/model_d/run_continuous_component_inference_one_disease.sh protein|snp CODE [config.R]}"
CONFIG="${3:-${PACKAGE_ROOT}/config.R}"
[[ "${MODALITY}" == protein || "${MODALITY}" == snp ]] || { echo "Invalid modality: ${MODALITY}" >&2; exit 2; }
[[ "${CODE}" =~ ^[A-Z][0-9][0-9]$ ]] || { echo "Invalid ICD code: ${CODE}" >&2; exit 2; }
module load gcc/14.2.0 R/4.4.2
export R_LIBS_USER=/n/groups/price/gaspard/SOFTWARES/R_4.4.2/libs/
getcfg(){ Rscript --vanilla "${PACKAGE_ROOT}/workflow/legacy/R/00_config_value.R" "${CONFIG}" "$1"; }

if [[ "${MODALITY}" == protein ]]; then
  CACHE="$(getcfg TEMPORAL_COMMON_CACHE)"
  OLDROOT="$(getcfg TEMPORAL_CONTINUOUS_TIME_ROOT)"
  REF="${OLDROOT}/${CODE}/continuous_time_protein_model.rds"
else
  CACHE="$(getcfg TEMPORAL_SNP_COMMON_CACHE)"
  REF=""
fi
OUTROOT="$(getcfg TEMPORAL_MODEL_D_CONTINUOUS_TIME_ROOT)/${MODALITY}"
SAMPLE_ROOT="$(getcfg LEGACY_INTEGRATED_SAMPLE_ROOT)"
BOUNDARIES="$(getcfg TEMPORAL_CONTINUOUS_BOUNDARIES)"
CENTER="$(getcfg TEMPORAL_CONTINUOUS_TIME_CENTER)"
SCALE="$(getcfg TEMPORAL_CONTINUOUS_TIME_SCALE)"
MAXIT="$(getcfg TEMPORAL_CONTINUOUS_MAXIT)"
PHENO_FUN="$(getcfg LOCALIZATION_PHENOTYPE_FUNCTIONS_FILE)"
PHECODEX="$(getcfg LOCALIZATION_PHECODEX_MAP)"
FIRST_OCC="$(getcfg LOCALIZATION_FIRST_OCCURRENCE_RDS)"
SAMPLE_TABLE="${SAMPLE_ROOT}/${CODE}/integrated_sample_information.tsv"
OUTDIR="${OUTROOT}/${CODE}"
BASE_MODEL="${OUTDIR}/continuous_time_modelD_model.rds"
BASE_RESULT="${OUTDIR}/continuous_time_modelD_interaction_test.tsv"

[[ -s "${CACHE}" ]] || { echo "Missing ${MODALITY} temporal spectral cache: ${CACHE}" >&2; exit 2; }
[[ -s "${SAMPLE_TABLE}" ]] || { echo "Missing integrated disease record: ${SAMPLE_TABLE}" >&2; exit 2; }

# The one-step r calculation needs only the stable PSD reference.  Component
# inference below still uses the existing unrestricted continuous Model-D fit
# when available, but its absence/failure must not suppress the one-step sidecar.
if [[ -n "${REF}" && -s "${REF}" ]]; then
  export MODEL_D_CONTINUOUS_REFERENCE_RDS="${REF}"
else
  unset MODEL_D_CONTINUOUS_REFERENCE_RDS || true
fi

mkdir -p "${OUTROOT}"
export MODEL_D_MODALITY="${MODALITY}"
Rscript --vanilla "${PACKAGE_ROOT}/workflow/temporal/model_d/06_infer_continuous_component_tests.R" \
  --code "${CODE}" --cache_file "${CACHE}" --sample_table "${SAMPLE_TABLE}" \
  --phenotype_functions_file "${PHENO_FUN}" --functions_file "${PACKAGE_ROOT}/workflow/legacy/fresh_build/01_simulation_functions.R" \
  --phecodex_map "${PHECODEX}" --first_occurrence_rds "${FIRST_OCC}" --out_dir "${OUTROOT}" \
  --boundaries "${BOUNDARIES}" --time_center "${CENTER}" --time_scale "${SCALE}" --maxit "${MAXIT}"
