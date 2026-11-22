#!/usr/bin/env bash
# Build Figure 3 from the collected PDV and PPC tables in this run.
set -euo pipefail
cd "${PD_EXPANDED_CODE_ROOT:?Source tools/configure.sh first}"
run_root=${PD_RUN_ROOT:?Set PD_RUN_ROOT}
output_dir=${1:-"$run_root/figures/main"}
input_dir="$run_root/figures/inputs/figure03"
Rscript figures/main/prepare_inputs.R 3 "$run_root" "$input_dir"
Rscript figures/main/fig03.R "$input_dir" "$output_dir"
