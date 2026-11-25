#!/usr/bin/env bash
#SBATCH --job-name=ppc_lab_match
#SBATCH --time=00:45:00
#SBATCH --mem=24G
#SBATCH --cpus-per-task=4
set -euo pipefail
: "${PD_EXPANDED_CODE_ROOT:?Source tools/configure.sh first}"
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}
export OMP_NUM_THREADS=$OPENBLAS_NUM_THREADS
exec Rscript "$PD_EXPANDED_CODE_ROOT/02_pdv/secondary/laboratory_context/matched_analysis.R" "$PD_EXPANDED_CODE_ROOT/02_pdv/secondary/laboratory_context/matched_config.R"
