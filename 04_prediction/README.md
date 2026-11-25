# Prediction

Evaluate protein scores in held-out participants and compare them with
published sparse scores, clinical predictors and external polygenic scores.

## Primary analyses

1. `shared/folds/` prepares the same five outer folds used for localization.
2. `primary/02_run_nested_crossfit_hybrid_topK_fixed_remainder_bivariate_unbounded_C0_C10minusC0.R`
   selects the fixed-protein count by inner validation and predicts the outer fold.
3. `primary/uncertainty/` estimates conditional prediction uncertainty and
   paired BLUP+FE–BLUP differences.
4. `primary/clinical/` fits the clinical baseline, combines it with protein
   scores, evaluates shared deletions and collects clinical-inclusive results.

For a prepared SLURM array task:

```sh
bash shared/folds/run.sh prediction
# After all disease tasks finish:
bash tools/run_stage.sh prediction-uncertainty
```

The clinical comparison also needs the published CZ weights and disease mapping
specified in SourceData. Its clinical baseline excludes the blood-cell PCs
used in primary PDV adjustment.

## Secondary analyses

- `external_scores/`: external PRS and combined protein/clinical scores.
- `cross_ancestry/`: transport of frozen predictors to other populations.
- `no_targeted_medication/`: archived sensitivity; its baseline also omits age².
- `training_size/`: smaller training sets with the same held-out participants.
- `refitted_CZ_panels/`: refit the same CZ proteins within training folds.
- `recalibrated_hybrid/`: training-only recalibration of BLUP+FE.
- `leading_FE_vs_remaining_proteome/`: selected-protein prediction without the random proteomic tail.
- `auc/`: observed-scale discrimination.
- `fold_recovery_uncertainty/`: recovery relative to fold-wise PDV.

Clinical-inclusive prediction uses total liability. Adjusted protein-only
prediction uses residual liability. Do not interpret a total prediction R² as
recovery of protein-only PDV. See [prediction scales](../docs/PREDICTION_SCALES.md).

