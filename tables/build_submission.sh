#!/usr/bin/env bash
# Assemble all four workbooks. Existing models and completed cohort summaries are reused.
# Run after the paper's analysis collectors have completed, in a compute allocation.
set -euo pipefail
: "${PD_EXPANDED_CODE_ROOT:?Source tools/configure.sh first}"
: "${PD_RUN_ROOT:?Configure the results root first}"
test -n "${SLURM_JOB_ID:-}"
label=${1:-submission}
case "$label" in *[!A-Za-z0-9_-]*|'') echo 'Use a simple release label.' >&2; exit 2 ;; esac
code=$PD_EXPANDED_CODE_ROOT
results=$PD_RUN_ROOT
cd "$results"
Rscript "$code/tables/main/find_stable_proteins.R"
Rscript "$code/tables/main/quantify_leading_proteins.R"
Rscript "$code/tables/main/build_table01.R" \
 "$results/03_localization/secondary/leading_proteins/all_disease_stability.tsv" \
 "$results/03_localization/secondary/leading_proteins/leading_protein_prediction_expanded.tsv" \
 "$code/tables/main/leading_protein_annotations.csv" "$results/tables/main/Table1.csv"
# Build the full twelve-sheet cohort workbook if it has not already been generated.
cohort="$results/tables/supplementary/cohort_details"
if [ ! -s "$cohort/worksheets.json" ]; then
  cd "$code"
  python3 tables/supplementary/cohort_details/pool_classes.py
  Rscript tables/supplementary/cohort_details/medication_tests.R
  Rscript tables/supplementary/cohort_details/covariate_tests.R
  Rscript tables/supplementary/cohort_details/diagnosis_age.R
  python3 tables/supplementary/cohort_details/prepare_worksheets.py
fi
cd "$code"
Rscript tables/supplementary/compare_pdv.R "$results" tables/disease_labels.tsv
numerical="$results/tables/supplementary/table2/numerical_$label"
python3 tables/supplementary/collect_results.py "$results" "$numerical" --submission
python3 tables/build_submission_tables.py "$results" "$results/tables/$label" --table2-numerical "$numerical"
