# Joint covariate and residual-protein decomposition

This point-estimate diagnostic reuses125 completed bivariate Gaussian REML fits
with the imputed primary covariates. It does not change their covariance estimates
or fit a new latent-threshold mixed model. For this projected protein kernel,
GLS fixed-effect estimates equal OLS. The script recovers their observed variance,
subtracts the finite-sample residual-noise contribution, and converts clinical
and protein components using the SAME marginal interval total-liability factor.
It compares the resulting ratio with the separately calibrated residual PDV and
compares its clinical component with threshold-model CPDV. These comparisons
assess agreement between different estimators/approximations. They do not prove
or refute a variance identity inside a common latent model.

Run on a compute node:

```bash
Rscript collect.R imputed_settings.R output_directory marginal_interval_prediction.R
```

The settings file is the same as the completed smoking/alcohol-imputed sensitivity
and supplies the saved-fit directory, covariate bundle, medication-class mapping,
backend and matched26 disease list. No individual data leave the compute system.
Only aggregate disease_components.tsv and weighted_summary.tsv may be shared.
No standard errors are estimated. Retain flagged threshold-separation diagnoses
and inspect the without-separation summary before interpreting aggregate CPDV.
The ratio of weighted means is separately labeled from weighted means of
ordinary disease-level estimands; they should not be compared as an exactidentity.
