#!/usr/bin/env bash
# Source this file from the repository root in an authorized data environment.
: "${PD_SOURCE_ROOT:?Set PD_SOURCE_ROOT to the authorized input directory}"
: "${PD_RUN_ROOT:?Set PD_RUN_ROOT to a private output directory}"
# Resolve symlinks so all workers use the same absolute root paths.
if [ ! -d "$PD_SOURCE_ROOT" ]; then
  printf 'SourceData directory does not exist: %s\n' "$PD_SOURCE_ROOT" >&2
  return 2
fi
mkdir -p "$PD_RUN_ROOT" || return
PD_SOURCE_ROOT="$(cd "$PD_SOURCE_ROOT" && pwd -P)" || return
PD_RUN_ROOT="$(cd "$PD_RUN_ROOT" && pwd -P)" || return
case "$PD_RUN_ROOT/" in
  "$PD_SOURCE_ROOT/"*) printf 'Choose a results directory outside SourceData.\n' >&2; return 2 ;;
esac
case "$PD_SOURCE_ROOT/" in
  "$PD_RUN_ROOT/"*) printf 'Choose a results directory that does not contain SourceData.\n' >&2; return 2 ;;
esac
export PD_SOURCE_ROOT PD_RUN_ROOT
export PD_EXPANDED_CODE_ROOT="$(pwd -P)"
export CANONICAL_PAPER_ROOT="$PD_EXPANDED_CODE_ROOT/shared/legacy"
export PROTEINDISEASE_PAPER_PACKAGE_ROOT="$CANONICAL_PAPER_ROOT"
export PD_ARCHIVED_CODE_ROOT="$PD_EXPANDED_CODE_ROOT/shared/runtime/temporal_archive"
export PROTEINDISEASE_PAPER_RESULTS_ROOT="$PD_RUN_ROOT"
export PD_ANALYSIS_BUNDLE="$PD_RUN_ROOT/shared/intermediates/analysis_bundle.rds"
export PD_EXPANDED_REFERENCE_ROOT="$PD_SOURCE_ROOT/intermediate/expanded_release/reference_inputs"
export PD_UKB_ROOT="$PD_SOURCE_ROOT"
export PD_AUXILIARY_ROOT="$PD_SOURCE_ROOT"
export PD_AUXILIARY_RESULTS_ROOT="$PD_RUN_ROOT"
export CROSS_MODALITY_FAST_CODE_ROOT="$CANONICAL_PAPER_ROOT/workflow/cross_modality/fast_weighted_bivariate"
