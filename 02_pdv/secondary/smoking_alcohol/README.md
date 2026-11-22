# Smoking and alcohol contributions

This analysis separates two questions using the existing covariates.

1. **Disease variance:** how much of the fitted covariate-associated liability
   is uniquely associated with smoking, alcohol or both, after projecting out
   the other covariates? The denominator is the same full-model total liability
   variance for every group. This extends the earlier CPDV calculation.
2. **PDV sensitivity:** how does conditional PDV change when smoking, alcohol
   or both are omitted from adjustment? Both proteins and phenotypes use the
   reduced design and its corresponding liability calibration. The original
   default PDV is reused.

Neither quantity establishes a causal effect. Shared information means the
individual exposure contributions cannot simply be added. Group-score variance
is also retained as a clearly labeled, nonadditive descriptive quantity.

Copy `settings.example.R` to an analyst configuration and supply existing
primary outputs. Run the threshold stage on a compute node, then one PDV job
per disease, then collect:

```sh
Rscript covariate_contributions.R settings.R
Rscript fit_pdv.R settings.R E11
Rscript collect.R settings.R
```

The full run fits all 125 diseases for each omission, keeping the same cohort,
age squared, other covariates and frozen targeted-medication classes. Cached
threshold distances contain participant-level information and stay under the
private results root. Outputs include disease-level tables and weighted means
for all 125 and the 26 CZ-matched diseases. These are point estimates; no
jackknife or significance claim is implied.
