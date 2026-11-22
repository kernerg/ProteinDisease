#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CONFIG="${1:?Usage: 07_smoke_test.sh config.R}"
PACKAGE_ROOT="$(cd "${HERE}/../../.." && pwd)"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
Rscript --vanilla "${HERE}/00_design_manifest.R" "${CONFIG}" smoke
ROOT=$(Rscript --vanilla "${PACKAGE_ROOT}/tools/read_config_value.R" "${CONFIG}" SIMULATION_RP_ONESTEP_ROOT)
GM="${ROOT}/smoke/manifests/geometry_manifest.tsv";NG=$(( $(wc -l < "${GM}") - 1 ))
for i in $(seq 1 "${NG}"); do Rscript --vanilla "${HERE}/01_build_geometry.R" "${CONFIG}" smoke "${i}"; done
RM="${ROOT}/smoke/manifests/replicate_manifest.tsv";NR=$(( $(wc -l < "${RM}") - 1 ))
for i in $(seq 1 "${NR}"); do Rscript --vanilla "${HERE}/02_run_one_replicate.R" "${CONFIG}" smoke "${i}" "${RM}"; done
Rscript --vanilla "${HERE}/04_collect_results.R" "${CONFIG}" smoke
Rscript --vanilla "${HERE}/05_plot_results.R" "${CONFIG}" smoke
echo 'One-step rP simulation smoke test completed.'
