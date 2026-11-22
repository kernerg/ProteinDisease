#!/bin/bash
set -euo pipefail
umask 077
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8} OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
if [[ $1 == collect ]]; then exec Rscript fig5b_collect.R; fi
if [[ $1 == manifest ]]; then
  read -r b cdisease < <(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" "$2")
  if [[ $b == 0 ]]; then
    result="05_cross_modality/primary/joint_models/results/$cdisease.tsv"
  else
    printf -v result "05_cross_modality/primary/joint_models/participant_jackknife/results/%02d_%s.tsv" "$b" "$cdisease"
  fi
  if [[ -s $result ]]; then exit 0; fi
elif [[ $1 == pilot ]]; then
  codes=(E11 N18 I10)
  b=0
  cdisease=${codes[SLURM_ARRAY_TASK_ID-1]}
else
  task=$((SLURM_ARRAY_TASK_ID+$2))
  b=$((task/125))
  cdisease=$(sed -n "$((task%125+1))p" fold_jobs/codes.txt)
fi
test -n "$cdisease"
exec Rscript fig5b.R "$b" "$cdisease"
