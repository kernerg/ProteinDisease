#!/bin/bash
set -euo pipefail
test -s 05_cross_modality/primary/protein_snp_comparison/PILOT_VALIDATED
offset=$1
last=999
if [[ $offset == 6000 ]]; then last=374; fi
job=$(sbatch --parsable -J snp_expanded_fit -p short -t 04:00:00 -c 4 --mem=6G --array=0-"$last" snp/worker.sh full "$offset")
job=${job%%;*}
printf '%s\t%s\n' "$offset" "$job" >> 05_cross_modality/primary/protein_snp_comparison/fit_jobs.tsv
if (( offset < 6000 )); then
  next=$((offset+1000))
  sbatch --parsable -J snp_next_batch -p short -t 00:05:00 --mem=1G --dependency=afterany:"$job" snp/submit_batch.sh "$next" >> 05_cross_modality/primary/protein_snp_comparison/continuation_jobs.txt
else
  deps=$(cut -f2 05_cross_modality/primary/protein_snp_comparison/fit_jobs.tsv | paste -sd:)
  sbatch --parsable -J snp_expanded_collect -p short -t 00:20:00 --mem=4G --dependency=afterany:"$deps" snp/worker.sh collect > 05_cross_modality/primary/protein_snp_comparison/collect_job.txt
fi
