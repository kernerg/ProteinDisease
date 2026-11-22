#!/usr/bin/env bash
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

CONFIG="${1:?Usage: 02_submit_array.sh config.R [pilot|full]}"
DESIGN="${2:-full}"

PACKAGE_ROOT="$(
  cd "${HERE}/../../.." &&
  pwd
)"

getcfg(){
  Rscript --vanilla \
    "${PACKAGE_ROOT}/tools/read_config_value.R" \
    "${CONFIG}" \
    "$1"
}

ROOT="$(
  getcfg SIMULATION_PDV_AGE_R2_ROOT
)/${DESIGN}"

MANIFEST="${ROOT}/manifests/replicate_manifest.tsv"

[[ -s "${MANIFEST}" ]] || {
  echo "Missing replicate manifest: ${MANIFEST}" >&2
  exit 2
}

N=$(( $(wc -l < "${MANIFEST}") - 1 ))

[[ "${N}" -gt 0 ]] || {
  echo "No replicate tasks in ${MANIFEST}" >&2
  exit 2
}

CONC="$(
  getcfg SIMULATION_PDV_AGE_R2_ARRAY_CONCURRENCY
)"

LOG="$(
  getcfg LOG_ROOT
)/slurm"

mkdir -p "${LOG}"

JOBID=$(
  sbatch --parsable \
    --partition=short \
    --job-name=PD_simAgeR2 \
    --cpus-per-task=1 \
    --mem=16G \
    --time=12:00:00 \
    --array="1-${N}%${CONC}" \
    --chdir="${PACKAGE_ROOT}" \
    --output="${LOG}/%x_%A_%a.out" \
    --error="${LOG}/%x_%A_%a.err" \
    --wrap="export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1; Rscript --vanilla '${HERE}/01_run_one_replicate.R' '${CONFIG}' '${DESIGN}' \"\${SLURM_ARRAY_TASK_ID}\""
)

JOBID="${JOBID%%;*}"

echo "Submitted age-fixed-effect PDV simulation array ${JOBID}: ${N} tasks, throttle ${CONC}"
echo "Manifest: ${MANIFEST}"
