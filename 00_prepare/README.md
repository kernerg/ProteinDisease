# Prepare study inputs

The preparation code reads SourceData and
writes only to `shared/preparation/` under the results directory.

We run these stages in order on compute nodes:

```sh
bash 00_prepare/run.sh check
bash 00_prepare/run.sh proteins
bash 00_prepare/run.sh axes
bash 00_prepare/run.sh cohort
bash 00_prepare/run.sh geometry
```

- **Proteins:** transform, impute and standardize the measured proteome.
- **Axes:** calculate the natural protein principal components.
- **Cohort:** apply the study exclusions and construct shared covariates.
- **Geometry:** create the reusable protein representation for the original
  non-medication design. Disease-specific designs are handled downstream.
