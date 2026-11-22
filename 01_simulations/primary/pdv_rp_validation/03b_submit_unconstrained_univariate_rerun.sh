#!/usr/bin/env bash
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CONFIG="${1:?Usage: 03b_submit_unconstrained_univariate_rerun.sh config.R DESIGN}"
DESIGN="${2:-full}"
PACKAGE_ROOT="$(cd "${HERE}/../../.." && pwd)"
getcfg(){ Rscript --vanilla "${PACKAGE_ROOT}/tools/read_config_value.R" "${CONFIG}" "$1"; }
ROOT="$(getcfg SIMULATION_PDV_RP_ROOT)/${DESIGN}"
SRC_MANIFEST="${ROOT}/manifests/replicate_manifest.tsv"
SCENARIO_MANIFEST="${ROOT}/manifests/scenario_manifest.tsv"
RERUN_MANIFEST="${ROOT}/manifests/unconstrained_univariate_rerun_manifest.tsv"

[[ -s "${SRC_MANIFEST}" ]] || { echo "Missing replicate manifest: ${SRC_MANIFEST}" >&2; exit 2; }
[[ -s "${SCENARIO_MANIFEST}" ]] || { echo "Missing scenario manifest: ${SCENARIO_MANIFEST}" >&2; exit 2; }

# Build a compact array manifest containing only PDV scenarios. This does not
# resimulate rP-only scenarios and does not rebuild the shared protein geometry.
Rscript --vanilla - "${SRC_MANIFEST}" "${SCENARIO_MANIFEST}" "${RERUN_MANIFEST}" <<'RS'
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(trailingOnly=TRUE)
r <- fread(a[1]); s <- fread(a[2])
ids <- s[family=="pdv_age_linear",scenario_id]
x <- r[scenario_id %in% ids]
if (!nrow(x)) stop("No pdv_age_linear replicate rows found")
x[,task_id:=seq_len(.N)]
setcolorder(x,c("task_id",setdiff(names(x),"task_id")))
fwrite(x,a[3],sep="\t")
cat("Wrote targeted unconstrained-univariate rerun manifest: ",a[3],"\n",sep="")
cat("PDV replicate tasks: ",nrow(x),"\n",sep="")
RS

N=$(( $(wc -l < "${RERUN_MANIFEST}") - 1 ))
[[ "${N}" -gt 0 ]] || { echo "No rerun tasks in ${RERUN_MANIFEST}" >&2; exit 2; }
CONC="$(getcfg SIMULATION_PDV_RP_ARRAY_CONCURRENCY)"
LOG="$(getcfg LOG_ROOT)/slurm"; mkdir -p "${LOG}"

JOBID=$(sbatch --parsable \
  --partition=short --job-name=PD_simUniUC --cpus-per-task=1 --mem=12G --time=06:00:00 \
  --array="1-${N}%${CONC}" --chdir="${PACKAGE_ROOT}" \
  --output="${LOG}/%x_%A_%a.out" --error="${LOG}/%x_%A_%a.err" \
  --wrap="export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1; Rscript --vanilla '${HERE}/02b_rerun_unconstrained_univariate.R' '${CONFIG}' '${DESIGN}' \"\${SLURM_ARRAY_TASK_ID}\" '${RERUN_MANIFEST}'")
JOBID="${JOBID%%;*}"

echo "Submitted unconstrained-univariate PDV rerun array ${JOBID}: ${N} tasks, throttle ${CONC}"
echo "No geometry, cumulative Model-D, or rP simulations are rerun."
echo "Manifest: ${RERUN_MANIFEST}"
echo "After completion run:"
echo "  bash run_pipeline_step_by_step.sh 70_simulations_collect ${DESIGN}"
echo "  bash run_pipeline_step_by_step.sh 70_simulations_figure ${DESIGN}"
