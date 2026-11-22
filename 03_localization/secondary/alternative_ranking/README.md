# Alternative protein ranking

This sensitivity changes the ranking, keeping the current covariates, outer
folds, held-out variance estimator, full-panel calibration, isotonic curve and
P50 definition. It does not retune the original BLUP analysis.

`fit.R RESULTS CODE` reads the primary prediction input and protein spectra.
For each outer fold it obtains the original REML-fixed ridge penalty and
selects the elastic-net mixing parameter by five inner folds. Covariate
projections are estimated within inner training sets. Selected proteins are
then evaluated by REML in the untouched outer fold. Completed outer-fold
outputs are reused after an interruption. Nonpositive training variance or
failed fits stop the analysis rather than being silently repaired.

`collect.R RESULTS` compares both methods on the common completed disease set.
It reports interpolated P50 and trapezoidal area under the recovery curve.
Its shared fold bootstrap uses frozen rankings, fitted held-out components
and the positive full-proteome calibration, as in primary localization.
A partial collection is labeled partial; only all 125 diseases write COMPLETE.

Inputs come from `04_prediction/primary/crossfit/model_inputs`,
`shared/protein_spectra`, and `03_localization/primary/disease_fits`.
Generated files stay in `03_localization/secondary/alternative_ranking`.
The source protein matrix is referenced by the prepared prediction input.
