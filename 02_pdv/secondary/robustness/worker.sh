#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}
export OMP_NUM_THREADS=$OPENBLAS_NUM_THREADS
cd "${PD_RUN_ROOT:?Set PD_RUN_ROOT}"
exec Rscript "${PD_EXPANDED_CODE_ROOT:?Source tools/configure.sh first}/02_pdv/secondary/robustness/$1.R" "${@:2}"
