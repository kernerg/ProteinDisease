# Environmental liability contributions and PDV sensitivity

This analysis extends the imputed smoking/alcohol sensitivity to the ten
concepts examined by Durvasula and Price (AJHG2025,
https://doi.org/10.1016/j.ajhg.2025.01.014). Public reference code:
https://github.com/arundurvasula/GxE/tree/main/scripts/0_data_management.
This is a study-inspired sensitivity, not a claim of identical original
recoding or causal environmental effects.

## Variables and missing values

All source fields are initial assessment (instance0), except the explicitly
named2010residential pollution estimates. All31,082 participants remain.

| Concept | UKB field or existing design | Handling |
|---|---|---|
| Smoking | Existing smoking-status design; source20116 | Frozen modal imputation from smoking/alcohol run; categorical |
| Alcohol | Existing drinker-status design plus1558 frequency | Status uses frozen modal imputation; frequency mode, reversed to increasing consumption; ordinal |
| Vigorous activity |904| Median; days/week |
| Deprivation |189| Median; negative Townsend values remain valid |
| Television time |1070| Median; -10 less than1 becomes0.5hour |
| Daytime napping |1190| Mode; ordinal |
| Sleeplessness |1200| Mode; ordinal |
| Wheat avoidance |6144| Any baseline array entry3; blank trailing cells allowed; unanswered response imputed by mode |
| Diet PC1 |1289,1299,1309,1349,1369,1379,1389,1498| Complete-case PCA with centering/scaling as in author code; component medians imputed, then projected with frozen loadings |
| Particulate pollution |24005PM10 and24006PM2.5| Median then rank-inverse-normal transformation; separate alternative models |

Negative refusal/unknown codes are missing, apart from valid Townsend values
and documented -10 less-than-one responses. Imputation never uses diagnoses,
protein levels, predicted disease risk or fitted disease coefficients. The
imputation audit records all counts and values; observed responses are checked
for preservation. The raw extraction stays in the approved O2 results area.

The author's generic air-pollution variable did not establish an exact field
mapping. Therefore PM10 and PM2.5 are parallel, explicitly named operational
definitions, not silently equated to the author's variable.

## Pipeline

1. Reuse `../environment/extract_baseline.py` to stream the authorized source
   export once. Its byte-preserving Latin-1 reader handles unrelated free-text
   fields; only numeric prespecified fields are retained. The failed previous
   UTF-8 extraction is rerun; no successful model is rebuilt for that failure.
2. `prepare.R imputed_bundle.rds baseline_fields.tsv.gz output_directory` writes
   a finite, participant-aligned environmental design and imputation audit.
3. `fit.R settings.R ICD10` runs the two full-environment protein REML models
   and the corresponding liability calibrations. Both proteins and phenotype
   use the complete covariate design. Save threshold fits and diagnostics.
4. `collect.R settings.R` reuses no-environment and smoking/alcohol-only models
   from `../smoking_alcohol_imputed/`. Those comparator models use the identical
   imputed bundle and participants. Thus only250newprotein fits are needed.

The four matched designs are no environmental covariates, smoking/alcohol only,
full environment with PM10, and full environment with PM2.5. Age, age², sex,
BMI, blood-cell PCs and selected targeted-medication covariates remain in all
four. Alcohol frequency is part of the added full environmental set; the
smoking/alcohol-only comparator retains the primary status covariates.

## Estimands and reporting

For each disease, report ordinary conditional PDV and a model-based protein
share of total baseline liability: PDV divided by1+Var(full fitted baseline
covariate index). This addresses the denominator distinction; it assumes a
compatible liability interpretation across separately calibrated models and
is not an exact identification result for one common latent variable.

Environmental liability contribution is the variance of the full fitted
covariate index remaining after projection on the non-environmental covariates,
divided by1+Var(full index). This is a unique conditional association. The
variance of the environmental score itself is also retained, and is generally
different when covariates correlate. Individual unique contributions for the
ten concepts are provided but must not be added to obtain the combined share.

Means are incident-case weighted on common disease sets (125 and26). Protein
retention is the ratio of matched weighted means. Point estimates only; do not
infer SEs, significance, causality, or mediation. Review zero-case categories
and numerical stability before promoting CPDV to the manuscript: imputation
removes missing-category separation but not every possible separation pattern.

SourceData and main-paper outputs remain unchanged; versioned outputs are under
`02_pdv/secondary/environment_imputed/` beneath the configured results root.

## Shared geometry cache and final validation

For diseases without targeted-medication covariates, six projection geometries
are shared with the smoking/alcohol sensitivity. Optionally run
`shared/build_protein_geometries.R imputed_settings.R environmental_settings.R`
after preparing both inputs. The builder checks the residualized kernel on
independent test vectors, orthogonality and covariate projection. The reader
requires identical participant order, actual covariate matrix, protein source
version, kernel denominator and geometry function. Any mismatch falls back to
the original computation; cached disease fits are never refitted for packaging.

After collection and the numerical diagnostic, run `validate.R settings.R`.
It checks500point rows, the common participant/disease sets, all environmental
shares, weighted means and ratio-of-means retention. It preserves all-disease
summaries and verifies that numerically unstable diagnostic diseases are
excluded from the labeled without-separation sensitivity. A numerical PASS
does not claim that zero-case-category CPDV values are identified.
