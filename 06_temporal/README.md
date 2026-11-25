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
- `secondary/interval_prediction/diagnostics/`: cross-interval prediction and paired diagnostics.
- `secondary/estimator_agreement/`: full-interval bivariate/trivariate comparison.
  The recovery worker uses the exact production geometry. Verification coverage is recorded in
  [the verification record](../docs/REPRODUCTION_STATUS.md).

The prediction comparison uses full-sample interval PDV. It does not substitute
the fold-wise denominator used for localization/prediction recovery elsewhere.

