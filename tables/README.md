# Main and supplementary tables

Tables read the same numerical results as the figures. They do not fit models
or substitute older estimates when a current result is missing. All generated
files stay under the analyst's results directory.

## Table 1: consistently leading proteins

Run the `stable-proteins` and `quantify-leading-proteins` stages, then use
`main/build_table01.R` to join those results to the reviewed annotations.
Annotations are matched to the exact disease–protein pair.

## Supplementary Table 1: study data

After preparing the aligned analysis bundle, run:

```sh
Rscript tables/supplementary/describe_cohort.R "$PD_RUN_ROOT" /path/to/disease_labels.tsv
```

The disease-label file has `code` and `disease` columns. This produces counts
for all 125 diseases and baseline covariate distributions among early and late
incident cases. It distinguishes unique people from disease-event totals.
Participant-exclusion, input-dictionary and medication-screening sheets still
need their upstream outputs added; this is not yet the whole workbook.

## Supplementary Table 2: numerical analysis results

```sh
python3 tables/supplementary/collect_results.py "$PD_RUN_ROOT" \
  "$PD_RUN_ROOT/tables/supplementary/table2/numerical"
```

`results_sources.tsv` lists each worksheet, its input and its producer.
The collector checks all entries and stops if results are missing or invalid.
For an explicitly incomplete review export, add `--allow-incomplete`.
Every export has an index recording available and missing analyses. Use a
new output directory for each export so an old worksheet cannot linger.

## Supplementary Table 3: full-sample versus fold-wise PDV

Prepare the Figure 4 inputs, then run:

```sh
Rscript tables/supplementary/compare_pdv.R "$PD_RUN_ROOT" /path/to/disease_labels.tsv
```

The current point estimates and full-sample SEs are available. Current
fold-wise and paired-difference uncertainty remain missing and are labeled
accordingly; the earlier design's uncertainty is not substituted.

These steps produce plain numerical TSVs for workbook assembly. Spreadsheet
formatting/export and several upstream mappings remain to be completed.

## Environmental sensitivity numerical sheets

The worksheet plan now includes imputed baseline CPDV, environmental liability
shares, the four matched PDV designs, imputation counts, numerical stability,
separation flags and validation results. Producers are under
`02_pdv/secondary/smoking_alcohol_imputed/` and
`02_pdv/secondary/environment_imputed/`. These are point-estimate analyses.
The disease-comparison table retains all125 diagnoses; the mean tables also
include a matched without-separation sensitivity. Flagged CPDV results must not
be presented as fully identified estimates or silently substituted into the
primary manuscript. The source map records this limitation for every sheet.
