#!/bin/bash
set -euo pipefail
for c in E11 N18 I10; do test -s "05_cross_modality/primary/joint_models/results/$c.tsv"; done
for offset in 3000 4000 5000 6000; do
  last=999
  if [[ $offset == 6000 ]]; then last=374; fi
  id=$(sbatch --parsable -p short -t 04:00:00 -c 8 --mem=55G --array=0-"$last"%2 fig5b_worker.sh full "$offset" </dev/null)
  printf '%s\n' "${id%%;*}" >> fig5b_jobs.txt
done
deps=$(paste -sd: fig5b_jobs.txt)
sbatch --parsable -p short -t 00:30:00 --mem=8G --dependency=afterany:"$deps" fig5b_worker.sh collect </dev/null > fig5b_collect_job.txt
