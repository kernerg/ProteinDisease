# ProteinDisease

Analysis code accompanying **The architecture of plasma proteomic information
about future disease**.

We study how much information baseline plasma proteins carry about future
disease, how that information is distributed across proteins, how much overlaps
with other measurements, and how it persists over time. The analyses use
31,082 UK Biobank participants, 2,923 proteins and 125 diseases.

## Requirements

The analyses were developed with **R 4.4.2** and **Python 3**. Common R packages
are `data.table`, `Matrix`, `ggplot2`, `patchwork` and `scales`. Specific analyses
also use `glmnet`, `RSpectra`, `Rcpp` and `ukbnmr`. Genotype preparation requires
PLINK 2 and GCTA. Large fits and resampling analyses should run on a compute
cluster; submission examples use SLURM.

Install the R packages needed for your analyses, for example:

```r
install.packages(c("data.table", "Matrix", "ggplot2", "patchwork", "scales",
                   "glmnet", "RSpectra", "Rcpp"))
```

## Data

UK Biobank participant-level data are **not included**. Reproduction requires
authorized access to the study inputs: protein measurements, cumulative disease
statuses, covariates, medication indicators, resampling assignments and the
additional inputs for genetic, metabolomic and cross-population analyses.

Keep three locations separate:

- This repository contains code and small, non-participant metadata.
- **SourceData** contains authorized inputs and prepared study data.
- **Results** receives every generated file, including fits, resamples,
  summaries, figures and tables.

See [the input formats](docs/INPUT_CONTRACT.md) for the required schemas.

## Getting started

Open a terminal in the repository directory and choose your data locations:

```sh
export PD_SOURCE_ROOT=/path/to/SourceData
export PD_RUN_ROOT=/path/to/ProteinDisease_results
source tools/configure.sh
```

When using the prepared study SourceData, initialize the analysis as follows:

```sh
Rscript tools/import_prepared_inputs.R "$PD_SOURCE_ROOT" \
  "$PD_SOURCE_ROOT/intermediate/medications/all_disease/inputs.rds" \
  "$PD_SOURCE_ROOT/intermediate/expanded_release/reference_inputs/design/selected_pooled_class_members.tsv" \
  "$PD_RUN_ROOT"

bash tools/prepare_run.sh \
  "$PD_SOURCE_ROOT/intermediate/expanded_release/reference_inputs/design/selected_pooled_class_members.tsv"
```

The import retains the frozen participants, outcomes and resampling assignments.
To prepare inputs from raw exports instead, follow [data preparation](00_prepare/).
These are two different starting points; the prepared-data route does not
repeat the earlier preprocessing.

## Analyses

Each section separates its **primary** analyses from **secondary** analyses.
Its README explains the main scripts, their inputs and the outputs they create.

| Section | Analyses | Main figure |
| --- | --- | --- |
| [Simulations](01_simulations/) | Estimator and liability-calibration validation | 2 |
| [PDV](02_pdv/) | Proteomic disease variance and principal-component contributions | 3 |
| [Localization](03_localization/) | Protein rankings and the number of proteins recovering half of PDV | 4a |
| [Prediction](04_prediction/) | Protein scores, clinical predictors, PRS and transport across populations | 4b–c |
| [Cross-modality](05_cross_modality/) | Genetic, disease-history, metabolomic and medication components | 5 |
| [Temporal](06_temporal/) | Early/late disease components and interval-specific prediction | 6 |

Reusable calibration, design and fitting functions are in `shared/`.

### Example: estimate PDV

After initializing the data, fit one disease in the full cohort:

```sh
bash tools/run_stage.sh pdv-fit E11 0
```

Here `E11` identifies type 2 diabetes and `0` uses all participants.
Deletion indices `1`–`50` identify shared participant-jackknife groups.
After all required disease/deletion fits finish:

```sh
bash tools/run_stage.sh pdv-collect
Rscript 02_pdv/plot.R "$PD_RUN_ROOT"
```

Figure 3 also requires the principal-component results described in the
[PDV guide](02_pdv/). Plotting reports missing inputs rather than substituting
results from another analysis.

## Figures and tables

Each section has a `plot.R` entry point. Localization and prediction share
Figure 4, so their plotting entry points draw the same combined figure.
For example:

```sh
Rscript 04_prediction/plot.R "$PD_RUN_ROOT"
```

To redraw existing aggregate plotting tables without preparing them again,
add `--prepared`. This option assumes those tables match the intended analysis.

The [figure guide](docs/FIGURES.md) maps main and supplementary figures to
scripts. The [table guide](tables/) describes the numerical exports and Excel
workbooks. You can also draw selected figures directly:

```sh
python3 tools/render_figures.py "$PD_RUN_ROOT" --render-available \
  --only "Figure 3" "Supplementary Figure 2"
```

Outputs stay in Results, organized by paper section. Model fitting and plotting
are separate, so completed fits can be reused.

## Reproduction notes

The repository includes the current analysis scripts, but complete reproduction
from SourceData has not yet been verified for every branch. Outstanding checks
are stated in [reproduction notes](docs/REPRODUCIBILITY.md), including the
full-interval temporal comparison and cross-modality geometry replay. Some
supporting figures retain the earlier covariate design and are labeled as such.

PDV and covariate-adjusted protein prediction use the **residual liability
scale**. Predictions including clinical covariates use the **total liability
scale**. See [prediction scales](docs/PREDICTION_SCALES.md) and
[across-disease summaries](docs/ACROSS_DISEASE_AVERAGING.md) before comparing them.

## Reference

Please cite the accompanying manuscript when using these analyses.
