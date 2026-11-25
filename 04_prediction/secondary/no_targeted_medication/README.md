# Earlier non-medication prediction sensitivity

This is the archived design: **neither targeted medication terms nor age
squared** are included. Blood-cell PCs remain nuisance covariates in the
protein fits. Total predictions use age, sex, BMI, smoking and alcohol.
The earlier clinical comparison estimates an outer-training coefficient for
the protein score. These choices differ from the current primary comparison
and must remain visible when interpreting this sensitivity.

`rebuild.sh` supplies the complete SourceData route. After configuring the
main results directory, run these stages in compute allocations:

1. `bash rebuild.sh prepare`: import the prepared SourceData, isolate this
   design's working files, and reconstruct the published sparse scores.
2. `bash rebuild.sh protein CODE`: estimate the original PDV denominator,
   build the separate ordinary-covariate spectra, and train BLUP/BLUP+FE using
   the shared nested fitting engine.
3. `bash rebuild.sh clinical CODE`: run the original clinical augmentation
   and its 1,000 shared participant-bootstrap resamples.
4. After all 26 matched codes, `bash rebuild.sh collect`: collect and apply
   marginal interval calibration, producing the medication-free figure/table
   results in the canonical secondary-analysis directory.

All intermediate work stays inside `no_targeted_medication/rebuilt`. Current
primary caches, predictions and estimates are never reused as if they came
from this earlier design. `recalibrate.R` also supports replay of already
completed archived predictions without retraining them.
