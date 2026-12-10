# Source-to-output routes

Files are generated under the configured results directory.
`paper/output_register.tsv` records the final outputs and their direct inputs;
`tables/supplementary/results_sources.tsv` records numerical worksheet sources.

| Paper section | Production route |
| --- | --- |
| Simulations / Fig2 / SF1 | Seeded design and protein geometry → binary outcomes and covariance fits → original normalization/selection correction → simulation collectors → renderers |
| PDV / Fig3 / SF2–6 | Aligned protein/outcome/covariate bundle → shared disease-specific calibration and bivariate fits → 50-group participant jackknife → disease/weighted summaries |
| PPC biology / SF3 | Protein PCA and covariates/genotypes → covariate-block, SNP-heritability and GWAS stages → frozen external protein/variant annotations → biology collectors |
| Localization / Fig4a / SF7–9 | Shared outer-fold spectra → training rankings and held-out subset fits → calibrated isotonic curves → shared fold bootstrap |
| Prediction / Fig4b–c / SF10–12 | Nested protein fits and published-score reconstruction → held-out scores → conditional protein-only or total clinical-inclusive evaluation → shared participant resampling |
| Cross-modality / Fig5 / SF13 | Prepared protein/history/metabolite axes and GRM → disease/deletion geometry → REML or weighted moment equations → paired component summaries |
| Temporal / Fig6 / SF14 | Three cumulative disease statuses → trivariate fits and selection correction → shared-deletion summaries → interval-targeted score diagnostics |
| Tables | Scientific summaries → pair-specific annotations/cohort summaries/numerical registry → four plain workbooks with export checksums |
