#!/usr/bin/env bash
# Human-readable wrapper for source -> durable protein/PPC input construction.
# Run data-bearing stages on an O2 compute node.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CFG="${HERE}/input_config.R"

case "${1:-}" in
  all)
    Rscript --vanilla "${HERE}/00_preflight_source_data.R" "${CFG}"
    Rscript --vanilla "${HERE}/01_prepare_canonical_proteome.R" "${CFG}"
    Rscript --vanilla "${HERE}/02_build_natural_ppcs.R" "${CFG}"
    Rscript --vanilla "${HERE}/03_prepare_paper_cohort_and_fixed_effects.R" "${CFG}"
    Rscript --vanilla "${HERE}/04_build_analysis_spectral_geometry.R" "${CFG}"
    ;;
  preflight) Rscript --vanilla "${HERE}/00_preflight_source_data.R" "${CFG}" ;;
  proteins)  Rscript --vanilla "${HERE}/01_prepare_canonical_proteome.R" "${CFG}" ;;
  ppcs)      Rscript --vanilla "${HERE}/02_build_natural_ppcs.R" "${CFG}" ;;
  cohort)    Rscript --vanilla "${HERE}/03_prepare_paper_cohort_and_fixed_effects.R" "${CFG}" ;;
  geometry)  Rscript --vanilla "${HERE}/04_build_analysis_spectral_geometry.R" "${CFG}" ;;
  folds)     Rscript --vanilla "${HERE}/06_build_shared_fold_map.R" "${HERE}/../config.R" ;;
  residualize)
    K="${2:?Usage: bash run_inputs.sh residualize K [scope]}"
    SCOPE="${3:-canonical}"
    Rscript --vanilla "${HERE}/05_export_ppc_residualized_proteome.R" "${CFG}" "${K}" "${SCOPE}"
    ;;
  *)
    echo "Usage: bash run_inputs.sh {all|preflight|proteins|ppcs|cohort|geometry|folds|residualize K [scope]}" >&2
    exit 2
    ;;
esac
