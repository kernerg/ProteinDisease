# Cross-modality analyses

Compare proteomic disease information with common SNPs, baseline disease
history, metabolites and medication use beyond the targeted covariates.

## Primary analyses

- `primary/fig5a/`: full-cohort SNP input preparation, geometries, fits and collection.
- `primary/fig5b/`: matched-cohort geometry preparation, weighted-moments fits
  and collection of the18 model/component combinations.

For Figure5b, build one geometry for each shared deletion before disease fits:

```sh
bash tools/run_stage.sh joint-geometry 0
# The fit worker takes deletion index followed by disease code:
bash tools/run_stage.sh joint-fit 0 E11
# After all required disease/deletion records finish:
bash tools/run_stage.sh joint-collect
```

The SourceData adapter reads the metabolomic/protein axes, standardized
history matrix and SNP GRM.

Disease-history exclusions and removal of overlapping targeted-medication
indicators are disease-specific.

## Secondary analyses

`secondary/binary_validation/`, `secondary/gaussian_validation/` and
`secondary/prior_design_controls/` assess
the moment estimator.

