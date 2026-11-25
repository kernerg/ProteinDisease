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

The SourceData adapter reads the pinned metabolomic/protein axes, standardized
history matrix and SNP GRM. It retains the production feature directions and
matched-cohort deletion seed. The matched geometry was rebuilt from SourceData and an E11 replay reproduced
all 18 components; see the [verification record](../docs/REPRODUCTION_STATUS.md).

Disease-history exclusions and removal of overlapping targeted-medication
indicators are disease-specific. Keep all modalities in the same residual
space and retain shared deletions for uncertainty and retention summaries.

## Secondary analyses

`secondary/binary_validation/`, `secondary/gaussian_validation/` and
`secondary/prior_design_controls/` assess
the moment estimator. Retained empirical validation uses the earlier design
and must not be labeled as a current-design rerun.

