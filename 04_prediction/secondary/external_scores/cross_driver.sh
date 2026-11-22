#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4} OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}
cd "${PD_RUN_ROOT:?Set PD_RUN_ROOT}"
r=${PD_EXPANDED_CODE_ROOT:?Set PD_EXPANDED_CODE_ROOT}/04_prediction/secondary
out=${PD_RUN_ROOT}/04_prediction/secondary/cross_ancestry
old=${PD_CROSS_ANCESTRY_INPUT_ROOT:?Set the authorized prepared eligibility input directory}
mkdir -p "$out"
if [[ "$1" == driver ]]; then
 [[ -e "$out/eligibility" ]] || ln -s "$old/eligibility" "$out/eligibility"
 if [[ ! -e "$out/baseline_medication_fields.tsv.complete" ]]; then
  Rscript -e 'suppressPackageStartupMessages(library(data.table));a<-commandArgs(TRUE);d<-readRDS(file.path(a[1],"eligibility/eligible_data.rds"));fwrite(data.table(eid=d$participants$eid,baseline_date=as.character(d$participants$BASELINE_PROTEIN_DATE)),file.path(a[1],"participant_dates.tsv"),sep="\t")' "$out"
  python3 "$r/external_scores/extract_medications.py" "${PD_UKB_PHENOTYPES:?Set the authorized phenotype export}" "$out/baseline_medication_fields.tsv"
 fi
 if [[ ! -e "$out/scores/COMPLETE" ]]; then Rscript "$r/cross_ancestry/02_transport_scores.R" "$out"; fi
 if [[ ! -e "$out/evaluation/COMPLETE" ]]; then Rscript "$r/cross_ancestry/03_prepare_evaluation.R" "$out"; fi
elif [[ "$1" == bootstrap ]]; then
 Rscript "$r/cross_ancestry/04_resample_group.R" "$out" "$SLURM_ARRAY_TASK_ID" 1000 500
else
 Rscript "$r/cross_ancestry/05_collect.R" "$out"
 Rscript "$r/cross_ancestry/06_figure.R" "$out/tables" "$out/figures"
fi
