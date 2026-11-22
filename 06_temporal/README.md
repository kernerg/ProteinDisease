# Temporal analyses

Estimate early/late proteomic disease components and their cross-interval
correlation, then compare interval-specific prediction.

## Primary analyses

`primary/temporal.R` fits baseline, early and late statuses jointly and applies
the selection-based correlation correction. `primary/temporal_collect.R`
collects the point estimates and shared participant deletions. Use the
configured stage runner on compute nodes:

```sh
bash tools/run_stage.sh temporal-fit full
# After all disease/deletion tasks finish:
bash tools/run_stage.sh temporal-collect
```

The fit worker uses `SLURM_ARRAY_TASK_ID` to select its chunk. Follow its header
and the submission wrapper when constructing the array.

## Secondary analyses

- `secondary/interval_prediction/`: separately trained early and late scores,
  evaluated against their corresponding held-out outcomes.
- `secondary/estimator_agreement/`: full-interval bivariate/trivariate comparison.
  The recovery worker uses the exact production geometry. One-disease replay
  passed; the remaining point recoveries still need completion.

The prediction comparison uses full-sample interval PDV. It does not substitute
the fold-wise denominator used for localization/prediction recovery elsewhere.

## Figure

```sh
Rscript 06_temporal/plot.R "$PD_RUN_ROOT"
```

The main correlation figure displays its stated significance subset; aggregate
summaries must retain their defined disease set and weights.
