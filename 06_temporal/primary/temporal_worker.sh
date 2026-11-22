#!/bin/bash
set -euo pipefail
umask 077
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
if [[ $1 == collect ]]; then exec Rscript temporal_collect.R; fi
exec Rscript temporal.R "$1"
