#!/usr/bin/env bash
# Collect small figure inputs after their section-specific analyses finish.
set -euo pipefail
: "${PD_EXPANDED_CODE_ROOT:?Source tools/configure.sh first}"
cd "$PD_EXPANDED_CODE_ROOT"
Rscript 01_simulations/secondary/diagnostics/collect_release.R
Rscript tools/collect_pdv_figure_inputs.R
Rscript tools/collect_other_figure_inputs.R
Rscript figures/supplementary/final/check_inputs.R "$PD_RUN_ROOT/figures/supplementary/figure_data"
