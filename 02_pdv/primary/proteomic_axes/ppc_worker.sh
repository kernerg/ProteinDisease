#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
cd "${PD_RUN_ROOT:?Set PD_RUN_ROOT}"
test -s 02_pdv/primary/VALIDATED
if [[ $1 == pilot ]]; then
  codes=(E11 N18 I10)
  code=${codes[SLURM_ARRAY_TASK_ID-1]}
  export PPC_REPLICATE=0
else
  task=$((SLURM_ARRAY_TASK_ID+$2))
  export PPC_REPLICATE=$((task/125))
  code=$(sed -n "$((task%125+1))p" fold_jobs/codes.txt)
fi
exec Rscript "${PD_EXPANDED_CODE_ROOT:?Source tools/configure.sh first}/02_pdv/primary/proteomic_axes/ppc_expanded.R" "$1" "$code"
