# Proteomic disease variance

Estimate the proteomic component of incident disease liability and its
contribution along the leading protein principal components.

## Primary analyses

1. `primary/disease_fits/pdv.R` fits one disease and participant deletion.
   It uses the same covariates for proteins, phenotypes and liability calibration.
2. `primary/disease_fits/collect_pdv.R` collects all diseases and shared deletions.
3. `primary/proteomic_axes/` fits and collects the fixed-axis decomposition;
   `ppc_proteome_variance.R` measures the corresponding total-proteome variation.

On a compute node, after [initializing the study data](../README.md#getting-started):

```sh
bash tools/run_stage.sh pdv-fit E11 0
# After all125 diseases and50 deletions finish:
bash tools/run_stage.sh pdv-collect
```

Deletion0 is the full sample. Deletions1–50 remove the corresponding shared
participant group. The PPC worker takes a run mode and disease code, with the
deletion specified through `PPC_REPLICATE`; its collector requires all records.

## Secondary analyses

- `robustness/`: prevalent cases, liability transformations and covariance constraints.
- `random_panel_size/`: random protein panels.
- `smoking_alcohol_imputed/` and `environment_imputed/`: covariate contributions
  and changes in PDV after lifestyle/environmental adjustment.
- `joint_covariate_protein/`: joint-model diagnostic, with its stated limitations.
- `medication/`: individual-drug sensitivity.
- `disease_overlap/`: overlap between disease case sets.

These directories are under `secondary/`. Their README or script header gives
the required inputs and order. Keep earlier-design sensitivities labeled.

## Figure

After collecting PDV and PPC results:

```sh
Rscript 02_pdv/plot.R "$PD_RUN_ROOT"
```

Outputs are under `02_pdv/` and `figures/` in Results. The main PDV estimand
uses residual liability; see [analysis conventions](../docs/PREDICTION_SCALES.md).
