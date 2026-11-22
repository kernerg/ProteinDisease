#!/usr/bin/env bash
# Re-render Figure 4 from its collected localization and prediction results.
# This stage uses no individual-level data and fits no models.
set -euo pipefail
code_root=${PD_EXPANDED_CODE_ROOT:?Configure the package first}
run_root=${PD_RUN_ROOT:?Set PD_RUN_ROOT}
cd "$code_root"
Rscript figures/main/prepare_inputs.R 4 "$run_root" "$run_root/figure-inputs"
Rscript figures/main/fig04.R "$run_root/figure-inputs" "$run_root/figures/main"
