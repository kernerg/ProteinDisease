#!/usr/bin/env bash
# Build one preparation stage using the existing scientific implementation.
# SourceData is read-only. Run data-bearing stages on compute nodes.
set -euo pipefail
code_root=${PD_EXPANDED_CODE_ROOT:?Configure the package first}
stage=${1:?Choose check, proteins, axes, cohort or geometry}
config=${2:-$code_root/00_prepare/input_config.R}
case "$stage" in
  check) script=00_preflight_source_data.R ;;
  proteins) script=01_prepare_canonical_proteome.R ;;
  axes) script=02_build_natural_ppcs.R ;;
  cohort) script=03_prepare_paper_cohort_and_fixed_effects.R ;;
  geometry) script=04_build_analysis_spectral_geometry.R ;;
  *) echo 'Choose check, proteins, axes, cohort or geometry' >&2; exit 2 ;;
esac
exec bash "$code_root/tools/run_r.sh" "shared/legacy/core/input/$script" "$config"
