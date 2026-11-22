#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CONFIG="${1:?Usage: 01_submit_geometry.sh config.R DESIGN}"
CONFIG="$(cd "$(dirname "$CONFIG")" && pwd)/$(basename "$CONFIG")"
DESIGN="${2:-pilot}"
PACKAGE_ROOT="$(cd "${HERE}/../../.." && pwd)"
getcfg(){ Rscript --vanilla "${PACKAGE_ROOT}/tools/read_config_value.R" "${CONFIG}" "$1"; }
ROOT="$(getcfg SIMULATION_PDV_RP_ROOT)/${DESIGN}"
MF="${ROOT}/manifests/geometry_manifest.tsv"
[[ -s "${MF}" ]] || { echo "Missing ${MF}. Run 70_simulations_design ${DESIGN} first." >&2; exit 2; }
N=$(( $(wc -l < "${MF}") - 1 ))
[[ "${N}" -gt 0 ]] || { echo "Empty geometry manifest" >&2; exit 2; }
LOG="$(getcfg LOG_ROOT)/slurm"; mkdir -p "${LOG}"
sbatch --parsable \
  --partition=medium --job-name=PD_simGeom --cpus-per-task=1 --mem=96G --time=1-00:00:00 \
  --array="1-${N}" --chdir="${PACKAGE_ROOT}" \
  --output="${LOG}/%x_%A_%a.out" --error="${LOG}/%x_%A_%a.err" \
  --wrap="export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; Rscript --vanilla '${HERE}/01_build_geometry.R' '${CONFIG}' '${DESIGN}' \"\${SLURM_ARRAY_TASK_ID}\""
