#!/usr/bin/env bash
# Run the two archived stages for the baseline-only medication sensitivity.
set -euo pipefail
code_root=${PD_EXPANDED_CODE_ROOT:?Source tools/configure.sh first}
run_root=${PD_RUN_ROOT:?Set PD_RUN_ROOT}
cd "$run_root"
Rscript "$code_root/04_prediction/secondary/clinical_nonmed_baseline/clinical_nonmed.R"
Rscript "$code_root/04_prediction/secondary/clinical_nonmed_baseline/clinical_nonmed_uncertainty.R"
