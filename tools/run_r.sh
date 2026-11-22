#!/usr/bin/env bash
# Run a packaged R analysis in the analyst's chosen results directory.
# Install/load R and its dependencies before calling this script. Cluster
# modules, library locations and scheduler resource requests are site choices.
set -euo pipefail
code_root=${PD_EXPANDED_CODE_ROOT:?Source tools/configure.sh from the package root}
run_root=${PD_RUN_ROOT:?Set PD_RUN_ROOT}
script=${1:?Supply the script path relative to the package root}
shift
case "$script" in
  /* | ../* | */../*) echo "Supply a script inside the package" >&2; exit 2 ;;
esac
test -f "$code_root/$script" || { echo "Packaged script not found: $script" >&2; exit 2; }
command -v Rscript >/dev/null || { echo "Install or load R before running this stage" >&2; exit 2; }
export OPENBLAS_NUM_THREADS=${OPENBLAS_NUM_THREADS:-${SLURM_CPUS_PER_TASK:-1}}
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-$OPENBLAS_NUM_THREADS}
cd "$run_root"
exec Rscript "$code_root/$script" "$@"
