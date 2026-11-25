# Reproducing the simulations and PDV sections

This guide covers Fig. 2–3 and Supplementary Fig. 1–6. Read
`SOURCE_DATA_SIMULATIONS_PDV.tsv` for the additional input contract and
`REPRODUCTION_STATUS.md` for the verification boundary. The prepared
analysis bundle is a licensed input, not a public download. Its referenced
protein, phenotype and covariate files must also be present in SourceData.

## Choose two locations

Run from the checkout, using R and Python with the documented dependencies:

```bash
export PD_SOURCE_ROOT=/your/licensed/SourceData
export PD_RUN_ROOT=/your/private/results
source tools/configure.sh
bash tools/run_simulations_pdv.sh source-check
bash tools/run_simulations_pdv.sh init
```

`init` relocates the prepared bundle to your SourceData root and stages the
fixed design and selected medication classes in results. It does not change
cohort IDs, folds, deletion groups or scientific settings. All newly generated
fits, geometries and tables belong in results. Never place results inside
SourceData. Do not upload either individual-level inputs or private caches.

Preparation and fitting stages belong in SLURM compute jobs. The commands
below describe dependencies; they do not submit large arrays automatically.
Pass each task number explicitly, for example:

```bash
sbatch -p short --mem=16G --wrap='bash tools/run_simulations_pdv.sh sim-normalization-fit 1'
```

Memory and time depend on the worker and local installation. Existing fitted
outputs must be checked before submitting a task; do not delete caches to
force a rerun.

## Simulations: three campaigns, kept separate

1. `sim-design`, then `sim-geometry`, creates the manifests and shared synthetic
   protein geometry. `sim-pdv-fit TASK` and `sim-pdv-univariate TASK` produce
   PDV fits; `sim-pdv-collect` collects them. Use the generated manifests to
   determine task counts, rather than guessing array limits.
2. `sim-binary-fit TASK` uses nested binary diagnoses at baseline, year 5 and
   year 10. It saves the exact outcomes and trivariate fit.
   `sim-correction ID` reads that saved fit and applies the complete selection
   correction, including its conditional analytical standard error.
   `sim-correlation-collect` validates joins and counts. Fig. 2c uses 200 raw
   replicates per correlation, except 500 at correlation 1; corrected estimates
   use 100 at each of six correlations. The Gaussian campaign is not a source
   for this panel. The corrected campaign uses the first 100 original task IDs
   per primary setting, preserving their original seeds.
3. `sim-normalization-prepare`, `sim-normalization-fit TASK`, and
   `sim-normalization-collect` produce Fig. 2b's final normalization experiment:
   five age-variance settings, 100 replicates each, using the original independent
   geometry and seeds. Both liability conversions reuse the same fitted model.

Run `sim-diagnostics`, then `render-simulations` after collection. Diagnostics
bootstrap saved simulation replicates, not participants. This is Monte Carlo
uncertainty, not uncertainty for an individual disease. The original Fig. 2
plotting script is retained in `figures/legacy/figures`; the active `fig02.R`
changes its input/output locations while preserving the final panel choices.

## Main PDV and PPC decomposition

`pdv-fit` and `pdv-collect` use the current medication-adjusted design.
`ppc-fit`, `ppc-collect`, and `ppc-proteome-variance` generate the axis
contributions and their shared-deletion uncertainty. Their task conventions
are described in `tools/run_stage.sh` and the section READMEs.

PDV is relative to residual liability after fixed-effect adjustment. A
clinical-inclusive prediction R² is a different, total-liability estimand.
PPC contribution fractions retain their original decomposition denominator;
do not replace it with the headline PDV denominator. Retention and recovery
use ratios of weighted means with shared diseases and weights in every
resample; see `paper/ACROSS_DISEASE_AVERAGING.md`.

## PDV secondary analyses

- `robustness-fit TASK` (0–6374), then `robustness-collect`: prevalent-case
  exclusion, alternative conversions, component constraints and SE checks.
- `covariate-fit TASK`, then `covariate-collect`: three covariate designs. This
  reconstructed entry point still needs a numerical comparison with an archived
  no-covariate and non-medication fit before it is certified.
- `impute-status`, `imputed-cpdv`, `imputed-pdv`, `imputed-collect`, followed by
  `environment-extract`, `environment-prepare`, `environment-fit`,
  `environment-collect`, `environment-check`, `environment-validate`: use the
  existing environmental workers and their documented settings. These are
  separate total-liability comparisons; do not compare residual-scale PDV
  directly across different covariate sets.
- `biomarker-prepare`, `biomarker-fit TASK` (1–102), `biomarker-collect`: two
  diseases, full cohort and 50 deletions, matched primary/linear/spline models.
- `survivor-prepare`, `survivor-fit TASK` (1–250),
  `survivor-jackknife TASK` (1–100), `survivor-collect`: reconstruct both survivor
  cohorts, validate the original IDs/design, and compare 0–5-year PDV using
  identical weights and shared deletions.
- `random-panel-prepare`, `random-panel-geometry DELETION`,
  `random-panel-fit DELETION [DISEASE]`, `random-panel-collect`: preserve the
  original fifteen panels and earlier non-medication design. Deletion 0 is the
  published point-estimate coverage analysis. Its historical scale registry
  must be frozen inside SourceData; see the status file before running.

## PPC characterization and laboratory factors

`02_pdv/secondary/ppc_biology` contains the original numbered producers for
covariate associations, SNP heritability, GWAS, annotations and enrichment.
Use `ppc-biology SCRIPT.R` for R stages; the two shell workers are submitted
separately. PLINK2/GCTA must be installed on your PATH. Some locus-annotation
stages query external public services; use their frozen outputs for an exact
historical annotation rather than silently updating the reference release.

The UniProt per-protein annotation is a frozen reference input.
The hub CSVs are external public-analysis exports, not a new credible-set
analysis conducted by this package. Their upstream report/provenance must
accompany a final public release.

Run `laboratory` to repeat the original seven-block leave-one-block-out model,
including laboratory factors on the same complete-case cohort as all other
blocks. There is no separate partial-R² overlay and no special laboratory
asterisk. Both panels of SF3 read this matched result. Laboratory assessment
fields and all three Olink metadata files now resolve inside SourceData.

Finally, run both PPC collectors (`collect_axes.R`, `collect_biology.R`) and
`render-pdv`. The assembler fails on missing aggregate dependencies rather
than substituting earlier figures. Main/SF plots write to `results/figures`.
