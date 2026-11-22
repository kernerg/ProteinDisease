#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CONFIG="${1:?Usage: 03_submit_array.sh config.R DESIGN [MANIFEST]}"
CONFIG="$(cd "$(dirname "$CONFIG")" && pwd)/$(basename "$CONFIG")"
DESIGN="${2:-pilot}"
PACKAGE_ROOT="$(cd "${HERE}/../../.." && pwd)"
getcfg(){ Rscript --vanilla "${PACKAGE_ROOT}/tools/read_config_value.R" "${CONFIG}" "$1"; }
ROOT="$(getcfg SIMULATION_PDV_RP_ROOT)/${DESIGN}"
MANIFEST="${3:-${ROOT}/manifests/replicate_manifest.tsv}"
[[ -s "${MANIFEST}" ]] || { echo "Missing replicate manifest: ${MANIFEST}" >&2; exit 2; }
N=$(( $(wc -l < "${MANIFEST}") - 1 ))
[[ "${N}" -gt 0 ]] || { echo "No replicate tasks in ${MANIFEST}" >&2; exit 2; }
CONC="$(getcfg SIMULATION_PDV_RP_ARRAY_CONCURRENCY)"
LOG="$(getcfg LOG_ROOT)/slurm"; mkdir -p "${LOG}"
JOBID=$(sbatch --parsable \
  --partition=short --job-name=PD_simPDVrP --cpus-per-task=1 --mem=16G --time=12:00:00 \
  --array="1-${N}%${CONC}" --chdir="${PACKAGE_ROOT}" \
  --output="${LOG}/%x_%A_%a.out" --error="${LOG}/%x_%A_%a.err" \
  --wrap="export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1; Rscript --vanilla '${HERE}/02_run_one_replicate.R' '${CONFIG}' '${DESIGN}' \"\${SLURM_ARRAY_TASK_ID}\" '${MANIFEST}'")
JOBID="${JOBID%%;*}"
echo "Submitted PDV/rP simulation array ${JOBID}: ${N} tasks, throttle ${CONC}"
echo "Manifest: ${MANIFEST}"
