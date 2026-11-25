# Source data and generated results

Set `PD_SOURCE_ROOT` to the authorized SourceData directory and `PD_RUN_ROOT` to a new private results directory. The repository is the code root. Treat source data as read-only.

| Generated path under the results root | Contents |
| --- | --- |
| `shared/preparation/` | Raw-input preparation outputs: normalized proteins, natural PCs and cohort |
| `tables/` | Main/supplementary numerical exports and their input indexes |
| `shared/intermediates/` | Aligned analysis bundle |
| `shared/protein_spectra/<ICD>/` | Shared disease-specific full, held-out and training spectra |
| `01_simulations/` | Primary and secondary simulation results and shared geometries |
| `02_pdv/primary/` | Full-sample and deletion PDV fits, disease and weighted summaries, proteomic axes |
| `02_pdv/secondary/robustness/` | Covariate, risk-set, transformation and uncertainty comparisons |
| `03_localization/primary/` | Held-out recovery curves and disease-level P50 summaries |
| `04_prediction/primary/` | Cross-fitted predictions, uncertainty and the clinical comparison |
| `04_prediction/secondary/` | Published-score and transport analyses |
| `05_cross_modality/primary/protein_snp_comparison/` | Full-cohort geometry, fits and summaries |
| `05_cross_modality/primary/joint_models/` | Matched-cohort geometry, fits and jackknife summaries |
| `06_temporal/primary/interval_components/` | Trivariate PDV and correlation results |
| `06_temporal/secondary/interval_prediction/` | Interval-specific prediction results |

The current runner keeps `fold_jobs/` and `snp/` as staging directories for bundled workers. Run Figure 3 PDV jobs with `bash tools/run_stage.sh pdv-fit E11 0` or dispatch the same command for each disease and deletion on your scheduler. Run `pdv-collect` after all required fits finish. For Figure 5b, run `joint-geometry` once per deletion index 0–50 before its disease fits. Index 0 denotes the full matched sample. Keep the source GRM (`hapmap3.grm.bin` and `hapmap3.grm.id`), standardized metabolite and history matrices, and matched-cohort deletion assignments in `SourceData/cross_modality/`. The geometry stage produces the deletion intermediates under the joint-model results directory.

Some inherited workflows still need to be migrated. Consult [reproduction status](REPRODUCTION_STATUS.md) before running a full analysis.
