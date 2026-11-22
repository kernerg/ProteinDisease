# Localization across proteins

Estimate how many ranked proteins recover half of the full proteomic disease
component (P50). Rankings use training participants; component estimates use
the untouched outer fold.

## Primary analyses

1. `shared/folds/` builds disease inputs and reusable full-proteome spectra.
2. `primary/01_run_P50_bivariate_unbounded_lowrank_reml_C0_C10minusC0.R`
   ranks proteins and fits successive panels within the five outer folds.
3. `primary/collect.R` collects interpolated isotonic P50 estimates and
   conditional shared-fold bootstrap uncertainty.

The shared array runner chooses the disease using `SLURM_ARRAY_TASK_ID`:

```sh
bash shared/folds/run.sh cache
bash shared/folds/run.sh localization
# After the disease tasks finish:
bash tools/run_stage.sh localization-collect
```

Run these on compute nodes after preparing the Results working directory.
The cache and fit commands must use matching participants and covariates.

## Secondary analyses

- `secondary/alternative_ranking/`: global elastic-net versus BLUP ranking,
  with training-only tuning and the same held-out evaluation.
- `secondary/medication_sensitivity/`: earlier/current ranking transitions.

Nonpositive training variance makes the specified elastic-net penalty
undefined. Invalid primary-reference fits and other exclusions are recorded;
comparisons use the same eligible diseases and weights for both methods.

## Figure and table

```sh
Rscript 03_localization/plot.R "$PD_RUN_ROOT"
```

Figure 4 combines localization and prediction, so the prediction inputs must
also be ready. [Table 1](../tables/) summarizes consistently leading proteins.
