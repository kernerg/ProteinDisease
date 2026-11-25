# Source-to-output routes

The package starts from the prepared inputs specified in `INPUT_CONTRACT.md`.
All subsequent files are generated under the configured results directory.
`paper/output_register.tsv` records the final outputs and their direct inputs;
`tables/supplementary/results_sources.tsv` records numerical worksheet sources.

| Paper section | Production route |
| --- | --- |
| Simulations / Fig2 / SF1 | Seeded design and protein geometry → binary outcomes and covariance fits → original normalization/selection correction → simulation collectors → renderers |
| PDV / Fig3 / SF2–6 | Aligned protein/outcome/covariate bundle → shared disease-specific calibration and bivariate fits → 50-group participant jackknife → disease/weighted summaries |
| PPC biology / SF3 | Natural protein PCA and authorized covariates/genotypes → covariate-block, SNP-heritability and GWAS stages → frozen external protein/variant annotations → biology collectors |
| Localization / Fig4a / SF7–9 | Shared outer-fold spectra → training rankings and held-out subset fits → calibrated isotonic curves → shared fold bootstrap; separate earlier-design and alternative-ranking branches |
| Prediction / Fig4b–c / SF10–12 | Nested protein fits and published-score reconstruction → held-out scores → conditional protein-only or total clinical-inclusive evaluation → shared participant resampling |
| Cross-modality / Fig5 / SF13 | Prepared protein/history/metabolite axes and GRM → disease/deletion geometry → REML or weighted moment equations → paired component summaries; retained earlier-design controls stay separate |
| Temporal / Fig6 / SF14 | Three cumulative disease statuses → trivariate fits and selection correction → shared-deletion summaries → interval-targeted score diagnostics |
| Tables | Scientific summaries → pair-specific annotations/cohort summaries/numerical registry → four plain workbooks with export checksums |

The earlier non-medication branch has its own input/design initialization,
protein spectra, fits and clinical comparison. It does not reuse the current
medication-adjusted protein fits. Frozen external reference annotations are
inputs; fitted disease-component estimates are generated outputs.

A saved summary establishes neither a fit replay nor raw-data preprocessing.
The verification record states which numerical examples and output layers were
actually checked. In particular, simulation generators remain available even
where the historical per-replicate archive was not retained in its old location.
