#!/usr/bin/env bash
# ============================================================
# Compute-node worker used by the optional automatic SLURM launcher
# ============================================================
# This file contains no scheduling logic.  It only defines what should happen
# once a job has already landed on an O2 compute node.

set -euo pipefail

if [[ -z "${SLURM_JOB_ID:-}" || "$(hostname)" != compute-* ]]; then
  echo "ERROR: fresh_build/worker.sh must run inside an O2 compute job." >&2
  exit 2
fi

module load gcc/14.2.0 R/4.4.2
export R_LIBS_USER=/n/groups/price/gaspard/SOFTWARES/R_4.4.2/libs/
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"

# SLURM copies this worker script into /var/spool/slurmd before execution,
# so $0 must NOT be used to infer the package location.
#
# run_fresh.sh passes the real package root explicitly via PROTEINDISEASE_PAPER_PACKAGE_ROOT
# and also submits with --chdir=${PACKAGE_ROOT}.  The fallbacks make the
# worker usable with an equivalent manual sbatch submission.
PACKAGE_ROOT="${PROTEINDISEASE_PAPER_PACKAGE_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}"

# Fail clearly if the package root was not propagated/resolved correctly.
[[ -f "${PACKAGE_ROOT}/config.R" ]] || {
  echo "ERROR: PACKAGE_ROOT is incorrect: ${PACKAGE_ROOT}" >&2
  exit 2
}

RUN_STATE="${PROTEINDISEASE_PAPER_RUN_STATE:-${PACKAGE_ROOT}/run_state}"
export TMPDIR="${RUN_STATE}/tmp/${SLURM_JOB_ID}"
mkdir -p "${TMPDIR}"

get_config_value() {
  Rscript --vanilla \
    "${PACKAGE_ROOT}/workflow/legacy/R/00_config_value.R" \
    "${PACKAGE_ROOT}/config.R" \
    "$1"
}

# ------------------------------------------------------------
# Complete analysis for one disease
# ------------------------------------------------------------
run_one_disease() {
  local code="$1"

  echo "============================================================"
  echo "Disease: ${code}"
  echo "============================================================"

  echo "[1/5] Reconstruct cumulative disease traits + liability scales"
  local trait_root trait_file
  trait_root="$(get_config_value DISEASE_TRAIT_ROOT)"
  trait_file="${trait_root}/${code}.rds"
  if [[ -f "${trait_file}" ]]; then
    echo "  Reusing existing immutable trait object: ${trait_file}"
  else
    Rscript --vanilla \
      "${PACKAGE_ROOT}/workflow/legacy/fresh_build/prepare_traits.R" \
      "${PACKAGE_ROOT}" \
      "${code}"
  fi

  echo "[2/5] Fit primary full-K PDV/temporal models + PPC-axis architecture models"
  bash "${PACKAGE_ROOT}/workflow/legacy/human_pipeline/04_run_pdv_models.sh" "${code}"

  echo "[3/5] Run cumulative cross-fitted protein prediction grid (21 models)"
  bash "${PACKAGE_ROOT}/workflow/legacy/human_pipeline/06_run_prediction.sh" "${code}"

  echo "[4/5] Run localization at k=0 full proteome and k=1 PPC1-residualized"
  bash "${PACKAGE_ROOT}/workflow/legacy/human_pipeline/05_run_localization.sh" "${code}"

  echo "[5/5] Validate all finalized outputs"
  Rscript --vanilla \
    "${PACKAGE_ROOT}/workflow/legacy/fresh_build/check_results.R" \
    "${PACKAGE_ROOT}" \
    "${code}"
}

# ------------------------------------------------------------
# Optional reorganized-Fig.-2 PPC-axis analysis for one disease
# ------------------------------------------------------------
run_ppc_axes() {
  local code="$1"
  echo "============================================================"
  echo "PPC-axis analysis: ${code}"
  echo "============================================================"
  bash "${PACKAGE_ROOT}/workflow/legacy/human_pipeline/04b_run_ppc_axis_models.sh" "${code}"
  echo
  echo "============================================================"
  echo "Cumulative prediction grid: ${code}"
  echo "============================================================"
  bash "${PACKAGE_ROOT}/workflow/legacy/human_pipeline/06_run_prediction.sh" "${code}"
}

# ------------------------------------------------------------
# Worker modes
# ------------------------------------------------------------
case "${1:-}" in

  build)
    echo "============================================================"
    echo "Build shared inputs"
    echo "============================================================"

    # Ensure the disease list used when jobs were submitted has not changed.
    cmp \
      "$(get_config_value DISEASE_LIST)" \
      "${PACKAGE_ROOT}/run_state/diseases_original.txt"

    bash "${PACKAGE_ROOT}/workflow/legacy/internal/run_complete_proteomics_pipeline_legacy.sh" verify

    Rscript --vanilla \
      "${PACKAGE_ROOT}/workflow/legacy/fresh_build/preflight_sources.R" \
      "${PACKAGE_ROOT}"

    bash "${PACKAGE_ROOT}/quality/tests/run_tests.sh"

    # Build only the shared objects needed by the analyses.  Explicit large
    # PPC-residualized protein matrices are optional and are not required here.
    bash "${PACKAGE_ROOT}/workflow/legacy/human_pipeline/01_build_shared_protein_inputs.sh"

    # Localization uses two finalized representations. Build both shared caches once.
    bash "${PACKAGE_ROOT}/workflow/localization/prepare_common.sh" standalone 0
    bash "${PACKAGE_ROOT}/workflow/localization/prepare_common.sh" standalone 1

    bash "${PACKAGE_ROOT}/workflow/legacy/internal/run_complete_proteomics_pipeline_legacy.sh" verify
    ;;

  smoke)
    run_one_disease E11
    ;;

  array)
    code=$(sed -n "${SLURM_ARRAY_TASK_ID}p" \
      "${RUN_STATE}/diseases_remaining.txt")

    [[ "${code}" =~ ^[A-Z][0-9][0-9]$ ]] || {
      echo "Invalid/missing ICD code for array task ${SLURM_ARRAY_TASK_ID}" >&2
      exit 2
    }

    run_one_disease "${code}"
    ;;

  ppc_axes_smoke)
    run_ppc_axes E11
    ;;

  ppc_axes_array)
    code=$(sed -n "${SLURM_ARRAY_TASK_ID}p" \
      "${RUN_STATE}/ppc_axes_diseases_remaining.txt")
    [[ "${code}" =~ ^[A-Z][0-9][0-9]$ ]] || {
      echo "Invalid/missing PPC-axis ICD code for array task ${SLURM_ARRAY_TASK_ID}" >&2
      exit 2
    }
    run_ppc_axes "${code}"
    ;;

  ppc_axes_collect)
    Rscript --vanilla \
      "${PACKAGE_ROOT}/workflow/ppc_axes/03_collect_ppc_axes.R" \
      "${PACKAGE_ROOT}/config.R"
    Rscript --vanilla \
      "${PACKAGE_ROOT}/workflow/prediction/03_collect_prediction.R" \
      "${PACKAGE_ROOT}/config.R"
    ;;

  collect)
    bash "${PACKAGE_ROOT}/workflow/legacy/internal/run_complete_proteomics_pipeline_legacy.sh" collect
    Rscript --vanilla \
      "${PACKAGE_ROOT}/workflow/legacy/fresh_build/check_collection.R" \
      "${PACKAGE_ROOT}"
    ;;

  *)
    echo "Usage: fresh_build/worker.sh {build|smoke|array|ppc_axes_smoke|ppc_axes_array|ppc_axes_collect|collect}" >&2
    exit 2
    ;;
esac
