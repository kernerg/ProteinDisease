# Bivariate–trivariate agreement for 0–10-year PDV

The original temporal result files omitted full-interval PDV. `fit.R` reuses
saved full-sample spectra and refits the same trivariate covariance model,
without recomputing the selection-corrected correlation or jackknife fits.
It requires agreement with the existing early and late estimates before
saving the full-interval variance, including the early–late covariance.

Run `fit.R RESULTS ANALYSIS_BUNDLE CODE` on a compute node, then
`collect.R RESULTS` after all 125 disease fits pass. The bundle is the same
aligned cumulative-outcome input used for primary PDV. Results are written
under `06_temporal/secondary/estimator_agreement`. The input checks and
agreement errors are retained in the exported point table.
