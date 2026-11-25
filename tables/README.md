# Tables

All four submission workbooks are generated from numerical results, not an
older Excel workbook. They use plain cells and put the table number and title
in the first row. Individual participant records are not exported.

After the analysis collectors finish, configure SourceData/results as in the
main README and run, in a compute allocation:

```sh
bash tables/build_submission.sh submission
```

Use a new release label when rebuilding (for example `submission_v2`); previous
numerical exports and workbooks are preserved. Outputs are under
`results/tables/submission/`, with checksums in `table_export_receipt.json`.
Missing or malformed numerical sources stop submission export.

- **Table 1:** five-fold leader stability, current single-protein prediction,
  full-proteome prediction and PDV, joined to reviewed pair-specific evidence.
- **Supplementary Table 1:** twelve cohort, disease, medication and covariate
  worksheets. Producers in `supplementary/cohort_details/` regenerate the
  summaries and screens from the prepared cohort, outcomes, raw telomere field
  and private clinical/formulation reference review supplied in SourceData.
  The clinical review itself is an author-curated input, not inferred by code.
- **Supplementary Table 2:** every current submission worksheet is listed in
  `supplementary/submission_table2_sheets.txt`. The broader source registry
  also retains additional diagnostic sheets. Column units, liability scales
  and uncertainty follow the corresponding analysis collector. BPR point
  estimates are included without invented SEs.
- **Supplementary Table 3:** full-sample and held-out-fold PDV, their respective
  participant-jackknife/fold-bootstrap SEs, and their unweighted correlation.
  No paired difference test is reported; its uncertainty is not obtained by
  adding unrelated SEs.

For a diagnostic inventory only, run `supplementary/collect_results.py` with
`--allow-incomplete` in a new output directory. That option creates a review
collection and must not be used to label incomplete workbooks as final.
