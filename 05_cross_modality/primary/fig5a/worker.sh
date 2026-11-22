#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export OMP_NUM_THREADS=$OPENBLAS_NUM_THREADS
test -f "$LD_PRELOAD"
case "$1" in
prepare) exec Rscript snp/prepare.R ;;
check) exec Rscript snp/check.R ;;
geometry) exec Rscript snp/geometry.R "$SLURM_ARRAY_TASK_ID" ;;
pilot)
  codes=(E11 N18 I10)
  exec Rscript snp/fit.R 0 "${codes[SLURM_ARRAY_TASK_ID-1]}"
  ;;
validate) exec Rscript snp/validate.R ;;
collect) exec Rscript snp/collect.R ;;
full)
  task=$((SLURM_ARRAY_TASK_ID+$2))
  code=$(sed -n "$((task%125+1))p" fold_jobs/codes.txt)
  exec Rscript snp/fit.R "$((task/125))" "$code"
  ;;
esac
