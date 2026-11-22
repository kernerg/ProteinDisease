# Smoking and alcohol sensitivity after imputing missing covariates

This analysis keeps the 31,082 primary participants. Missing or unreported
smoking status (85 participants) and alcohol status (25 participants; 107 unique
participants) had been represented by categorical reference groups. For some
diseases those groups had no cases, allowing effectively unbounded fitted
liabilities and unstable covariate variance estimates.

## Imputation

`prepare.R` uses each variable's modal observed category, calculated once across
the cohort without any disease outcomes: never-smoker (0) and current drinker
(2). Observed responses remain unchanged. Two dummy columns encode each
three-level variable; there is no missing-response category. SourceData and
previous results remain unchanged. The new private bundle and imputation flags
are saved under this run's output directory.

## Order of execution

1. `prepare.R source_bundle.rds output_directory` writes the frozen imputed bundle.
2. `thresholds.R settings.R` fits full-covariate and clinical-only threshold
   models for all125 diseases. It saves thresholds, CPDV, smoking/alcohol shares
   and a zero-case-category audit. Clinical-only excludes blood-cell PCs.
3. `fit.R settings.R ICD10` fits four protein models: full imputed covariates,
   omit smoking, omit alcohol, omit both. Each uses its own matched protein and
   phenotype projection and liability calibration. Protein standardization,
   kernel denominator, outcome definitions and targeted medication classes
   remain those of the production analysis. These are point estimates only.
4. `collect.R settings.R` validates500 fits and reports case-weighted means
   for all125 diseases and the26 CZ-matched diseases.

CPDV uses the fitted covariate-index variance at baseline divided by one plus
that variance. `protein_total_liability_share` additionally expresses each
model's conditional PDV relative to its fitted model's total baseline liability
variance. This is a model-based rescaling, not proof that independently fitted
models identify the same latent liability. Review threshold stability before
interpreting this column or changes between models. No causal attribution is
claimed. Correlated covariate-group shares are not additive.

Imputation removes the missing-status separation problem but cannot guarantee
absence of separation for sex-specific diseases or rare medication categories.
Inspect `zero_case_categories.tsv` and the separate environment-replay diagnostic
before promoting CPDV numbers to the manuscript. Current main-paper results are
not overwritten by these sensitivity outputs.
