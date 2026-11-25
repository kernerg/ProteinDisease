#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}
export OMP_NUM_THREADS=$OPENBLAS_NUM_THREADS
cd "${PD_RUN_ROOT:?Set PD_RUN_ROOT}"
mkdir -p 02_pdv/secondary/robustness/task_failures
failures="02_pdv/secondary/robustness/task_failures/${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.tsv"
first=$((125+10*SLURM_ARRAY_TASK_ID))
last=$((first+9))
for ((j=first;j<=last && j<6375;j++)); do
  if SLURM_ARRAY_TASK_ID=0 Rscript "${PD_EXPANDED_CODE_ROOT}/02_pdv/secondary/robustness/fit.R" full "$j"; then
    :
  else
    status=$?
    printf '%s\t%s\n' "$j" "$status" >> "$failures"
  fi
done
