#!/usr/bin/env bash
# Stage the expected working-directory layout without copying participant data.
set -euo pipefail
umask 077
code_root=${PD_EXPANDED_CODE_ROOT:?Source tools/configure.sh from the checkout root}
run_root=${PD_RUN_ROOT:?Set PD_RUN_ROOT}
members=${1:?Supply the selected medication class membership TSV}
members=$(cd "$(dirname "$members")" && printf '%s/%s' "$(pwd -P)" "$(basename "$members")")
case "$members" in
  "$PD_SOURCE_ROOT/"* | "$run_root/"*) ;;
  *) echo "Medication membership must be under the source or results root" >&2; exit 2 ;;
esac
test -s "$members"
mkdir -p "$run_root/shared/intermediates"   "$run_root/02_pdv/primary" "$run_root/02_pdv/secondary"   "$run_root/03_localization/primary" "$run_root/04_prediction/primary"   "$run_root/04_prediction/secondary" "$run_root/05_cross_modality/primary"   "$run_root/06_temporal/primary" "$run_root/06_temporal/secondary"
mkdir -p "$run_root/fold_jobs" "$run_root/snp"
for file in design.R calibration.R; do
  cp "$code_root/shared/$file" "$run_root/$file"
done
cp "$members" "$run_root/selected_pooled_class_members.tsv"
cp "$code_root/shared/legacy/workflow/legacy/fresh_build/diseases.txt" "$run_root/fold_jobs/codes.txt"
cp "$code_root/shared/folds/"*.R "$run_root/fold_jobs/"
cp "$code_root/03_localization/primary/"01_run*.R "$code_root/03_localization/primary/localization_curve.R" "$run_root/fold_jobs/"
cp "$code_root/04_prediction/primary/"02_run*.R "$code_root/04_prediction/primary/"*engine.R "$run_root/fold_jobs/"
cp "$code_root/05_cross_modality/primary/fig5a/fixed_effect_engine.R" "$run_root/snp/"
