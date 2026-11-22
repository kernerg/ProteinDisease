# Simulations

Validate PDV estimation, liability conversion and cross-interval correlation
using synthetic data. Simulations require no UK Biobank participant records.

## Primary analyses

Both `primary/pdv_rp_validation/` and `primary/rp_onestep_validation/` number
scripts in execution order: design, geometry, replicate fitting, collection
and plotting. Use `01_simulations/config.R` for the section-based results layout.
For a small design, start with:

```sh
Rscript 01_simulations/primary/pdv_rp_validation/00_design_manifest.R \
  01_simulations/config.R smoke
Rscript 01_simulations/primary/pdv_rp_validation/01_build_geometry.R \
  01_simulations/config.R smoke 1
```

The design writes a replicate manifest; `02_run_one_replicate.R` takes the
configuration, design name and manifest task index. Use the submission scripts
for arrays, then `04_collect_results.R` to collect completed replicates. Shared
protein geometries are generated once and reused across outcome replicates.
For simulations alone, the configured SourceData directory may be empty.

## Secondary analyses

- `secondary/age_fixed_effect_robustness/`: age effects and liability calibration.
- `secondary/localization_validation/`: estimated versus generating localization.
- `secondary/model_comparison/`: alternative covariance estimators.
- `secondary/diagnostics/`: uncertainty and supporting simulation summaries.

## Figure

Figure 2 uses the primary simulation summaries and age-calibration sensitivity:

```sh
Rscript 01_simulations/plot.R "$PD_RUN_ROOT"
```

See [the figure guide](../docs/FIGURES.md) for supplementary panels.
