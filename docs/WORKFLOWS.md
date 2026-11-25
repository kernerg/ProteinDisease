# Workflow and figure map

## Primary figures

| Figure | Fit and collection order | Rendering |
| --- | --- | --- |
| 1 | Study-design illustration | `figures/main/Fig1.svg` |
| 2 | Simulation manifests → geometry → replicate fits → collectors in `01_simulations/` | `figures/main/fig02.R`, with the organized run root and a figure output directory |
| 3 | `pdv-fit` → `pdv-collect`; `ppc-fit` → `ppc-collect`; `ppc-proteome-variance` | Run `prepare_inputs.R 3` before `fig03.R` to render panels a and b with the shared highlights and the PPC jackknife errors. |
| 4 | `shared/folds/` → localization and nested BLUP+FE fits → localization, prediction and clinical collectors | `fig04.R` takes the highlight table and `fig4a.tsv`, `fig4b.tsv`, `fig4c.tsv`. |
| 5 | `05_cross_modality/primary/fig5a/` prepare → geometry → fit → collect. For 5b use `fig5b.R` → `fig5b_collect.R`. | `fig05.R` takes the highlight table, `fullcohort_panel_a_inputs.tsv` and `points.tsv`. The adapter expects expanded SNP estimates and the 18-row participant-jackknife summary. |
| 6 | `06_temporal/primary/temporal.R` → `temporal_collect.R` | `fig06.R` takes the highlight table and `Fig6a_expanded_point_estimates.tsv`, `Fig6b_expanded_point_estimates.tsv`. This renderer follows the November preview. |

The figure scripts expect the saved plotting schemas from the November figure build. The aggregate table adapters from all fit collectors to those plotting schemas still need an end-to-end check.

## Supplementary figures

| Figure | Code or status |
| --- | --- |
| 1 | `01_simulations/secondary/diagnostics/` and `01_simulations/primary/rp_onestep_validation/`. The diagnostics renderer is an original snapshot. |
| 2 | Run the Figure 3 PPC stages, then `figures/supplementary/supp02.R <run-directory> <output-directory>`. This sums PPC2 onward within each shared jackknife deletion. |
| 3 | `figures/supplementary/legacy/50_ED2_PPC_architecture_biology.R`, retained PPC biology. |
| 4 | `02_pdv/secondary/robustness/fit.R` → `collect.R`. Render with `figures/supplementary/suppfig04_covariate_rows_nov12.R <input-dir> <output-dir>`. |
| 5 | `02_pdv/secondary/robustness/collect.R` also renders the standard-error comparison. It uses the original production input layout. |
| 6 | `02_pdv/secondary/random_panel_size/`, retained previous-design fits. `supp06.R` reads `random_panel_point_estimates.tsv`. |
| 7 | Localization primary collectors and simulation validation. `supp07.R` reads `disease_summary.tsv`, `SuppFig5_simulation_validation.tsv`, and `SuppFig5c_simulated_architecture.tsv`. |
| 8 | `02_pdv/secondary/medication/`, original sensitivity and figure sources. |
| 9 | `figures/supplementary/legacy/54_ED5_localization_methods.R` provides earlier plotting logic. Expanded alternative-ranking fits and figure pending. |
| 10 | `04_prediction/primary/uncertainty/`. `supp10.R` reads `disease_summary.tsv` and `paired_BLUP_tests.tsv` from the prediction uncertainty collector. |
| 11 | `04_prediction/secondary/external_scores/` and `figures/supplementary/clinical_prs.R`. Clinical-inclusive panels use marginal interval calibration; covariate-adjusted PRS+PrRS panels retain conditional calibration. Original runners require the external-score inputs and layout. |
| 12 | `04_prediction/secondary/cross_ancestry/`, including the transport, resampling, collection and figure scripts. |
| 13 | `05_cross_modality/secondary/binary_validation/` and `figures/supplementary/supp13_reference.R`. The saved empirical comparison used the earlier design. |
| 14 | Matched empirical bivariate and trivariate full-interval PDV. Both fit workflows are present. `supp14.R` accepts a matched TSV with code, pdv_bivariate and pdv_trivariate (fractions). The expanded collector adapter and final input verification are pending. |
| 15 | `06_temporal/secondary/interval_prediction/`, including a figure in its collector. |

See the [manuscript citation audit](SUPPLEMENTARY_FIGURES.md) for the previous figure numbers and version details. Never substitute an earlier-design estimate for an expanded estimate without labeling the difference.

## Imputed smoking/alcohol sensitivity (November18)

`02_pdv/secondary/smoking_alcohol_imputed/`: prepare.R -> thresholds.R -> fit.R (one disease, four designs) -> collect.R. check_stability.R compares saved threshold fits across numerical environments. Uses a separate imputed bundle and run directory; main-paper inputs unchanged. Review zero_case_categories.tsv and numerical_stability.tsv before promoting CPDV.

## Full environmental sensitivity (imputed)

`02_pdv/secondary/environment_imputed/`: ten exposure concepts; prepare.R -> fit.R (two named pollution definitions per disease) -> collect.R. Reuses no-environment and smoking/alcohol-only comparators from the imputed workflow. Identical31,082 participants;250new fits and250reused comparators; point estimates only. Reports conditional PDV, model-based total-liability protein shares, and unique environmental liability contributions. See section README for imputation, source fields and normalization assumptions.

## Liability-scale convention
Figure 4c and every clinical-inclusive prediction use **total liability**;
Figure 4b, PDV and covariate-adjusted protein prediction use **residual liability**.
See [PREDICTION_SCALES.md](PREDICTION_SCALES.md) before comparing these quantities.

## Additional prediction and validation stages

The following stages use `bash tools/run_stage.sh STAGE` after configuration.
Fit stages run in a compute allocation and preserve existing output fits.
Collectors evaluate saved predictions; they do not retrain them.

| Analysis | Order | Task selection |
| --- | --- | --- |
| Refit CZ protein weights | `cz-refit-prepare` → `cz-refit-fit` → `cz-refit-collect` | Inspect fit.R for the disease/fold task index. |
| Recalibrate BLUP+FE | `hybrid-recalibrate-fit` → `hybrid-recalibrate-collect` | Same outer folds; coefficients learned using inner held-out scores. |
| Select a sparse FE-only score | `fe-only-fit` → `fe-only-collect` | Candidate sizes 0, 1, 2, 5, 10, 20; inner cross-validation. |
| Temporal score diagnostics | `interval-diagnostics` → `interval-diagnostics-collect` | Saved interval scores; no REML refits. |
| Gaussian moment validation | `moment-validation-fit CHUNK` → `moment-validation-collect` | Chunks 1–7; 1,000 replicates per scenario. |
| BPR-weighted PDV | `bpr-weights` → `bpr-fit` → `bpr-collect` | Array tasks 1–125; private BPR source reference required. |

BPR is a preliminary change of the kernel, combining omission of unweighted
assays with reliability weighting. It does not independently identify a
noise-free disease component. No BPR uncertainty is claimed.

After prediction/temporal and Gaussian collectors finish, run
`Rscript tools/collect_other_figure_inputs.R`. It stages their aggregate
inputs for SF10, SF13 and SF14, with checksums. Other inputs required by those
figures must also be collected by their corresponding producers.

The individual-drug localization sensitivity is generated by
`03_localization/secondary/medication_effects/fit.R DELETION` for deletions
0–50, followed by `collect.R`. Medication-shared information is assigned to
medication first. The fixed protein contribution is an in-sample fitted
variance, not prediction R²; all designs retain the original ordinary-covariate
liability denominator. The collector exports the six SF8 rows separately.

## Complete table assembly and retained controls

- `tables/build_submission.sh LABEL` regenerates the main table and exports all
  four plain workbooks. Supplementary Table 1 has a full SourceData producer;
  Supplementary Table 2 uses the current submission worksheet list and rejects
  missing inputs. Use a new label to preserve previous releases.
- `01_simulations/secondary/localization_validation/run.R` uses the same full
  synthetic geometry as the PDV simulations. Its `design`, `geometry`, and
  individual-task stages precede `collect.R`; caches stay under results.
- `05_cross_modality/secondary/prior_design_controls/fit.R TASK` and
  `reml_reference.R CODE`, followed by `collect.R`, generate the retained
  earlier-design SF13 computational controls. They do not replace Fig5b.
- `04_prediction/secondary/no_targeted_medication/rebuild.sh` documents the
  complete original-design protein-training and clinical-comparison route,
  with separate caches and unchanged original bootstrap seeds.
