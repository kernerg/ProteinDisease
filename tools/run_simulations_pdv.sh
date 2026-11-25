#!/usr/bin/env bash
# One explicit stage at a time. Submit fitting/preparation stages through SLURM.
# Example: sbatch --wrap='bash tools/run_simulations_pdv.sh biomarker-fit 1'
set -euo pipefail
code_root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)
cd "$code_root"
source tools/configure.sh
stage=${1:?Supply a stage; see docs/SIMULATIONS_PDV.md}
shift
r(){ Rscript "$code_root/$1" "${@:2}"; }
simcfg="$code_root/01_simulations/config.R"
case "$stage" in
 init)
  r tools/import_prepared_inputs.R "$PD_SOURCE_ROOT" "$PD_SOURCE_ROOT/intermediate/medications/all_disease/inputs.rds" "$PD_SOURCE_ROOT/intermediate/medications/all_disease/selected_pooled_class_members.tsv" "$PD_RUN_ROOT"
  bash tools/prepare_run.sh "$PD_SOURCE_ROOT/intermediate/medications/all_disease/selected_pooled_class_members.tsv" ;;
 source-check) exec python3 tools/check_simulations_pdv.py --source "$PD_SOURCE_ROOT" ;;
 sim-design) r 01_simulations/primary/pdv_rp_validation/00_design_manifest.R "$simcfg" full
  r 01_simulations/primary/rp_selection_validation/01_binary_datasets.R "$simcfg" design
  r 01_simulations/primary/rp_selection_validation/00_correction_tasks.R "$simcfg" ;;
 sim-geometry) r 01_simulations/primary/pdv_rp_validation/01_build_geometry.R "$simcfg" full 1 ;;
 sim-pdv-fit) r 01_simulations/primary/pdv_rp_validation/02_run_one_replicate.R "$simcfg" full "$@" ;;
 sim-pdv-univariate) r 01_simulations/primary/pdv_rp_validation/02b_rerun_unconstrained_univariate.R "$simcfg" full "$@" ;;
 sim-pdv-collect) r 01_simulations/primary/pdv_rp_validation/04_collect_results.R "$simcfg" full ;;
 sim-binary-fit) r 01_simulations/primary/rp_selection_validation/01_binary_datasets.R "$simcfg" "$@" ;;
 sim-correction) r 01_simulations/primary/rp_selection_validation/02_selection_correction.R "$simcfg" "$@" ;;
 sim-correlation-collect) r 01_simulations/primary/rp_selection_validation/04_collect_pipeline.R "$simcfg" ;;
 sim-normalization-prepare) r 01_simulations/secondary/liability_normalization_validation/00_prepare.R "$simcfg" ;;
 sim-normalization-fit) r 01_simulations/secondary/liability_normalization_validation/01_fit.R "$simcfg" "$@" ;;
 sim-normalization-collect) r 01_simulations/secondary/liability_normalization_validation/02_collect.R "$simcfg" ;;
 sim-diagnostics) r 01_simulations/secondary/diagnostics/collect_release.R ;;
 pdv-fit|pdv-collect|ppc-fit|ppc-collect|ppc-proteome-variance|impute-status|imputed-cpdv|imputed-pdv|imputed-collect|environment-extract|environment-prepare|environment-fit|environment-collect|environment-check|environment-validate) exec bash tools/run_stage.sh "$stage" "$@" ;;
 biomarker-prepare|biomarker-fit|biomarker-collect) r "02_pdv/secondary/baseline_biomarker_adjustment/${stage#biomarker-}.R" "$@" ;;
 survivor-prepare)
  r 02_pdv/secondary/survivor_restriction/prepare_cohort.R
  python3 02_pdv/secondary/survivor_restriction/extract_medications.py
  python3 02_pdv/secondary/survivor_restriction/extract_targets.py
  r 02_pdv/secondary/survivor_restriction/build_inputs.R
  r 02_pdv/secondary/survivor_restriction/prepare_jackknife.R ;;
 survivor-fit) r 02_pdv/secondary/survivor_restriction/fit.R "$@" ;;
 survivor-jackknife) r 02_pdv/secondary/survivor_restriction/fit_jackknife.R "$@" ;;
 survivor-collect) r 02_pdv/secondary/survivor_restriction/collect.R
  r 02_pdv/secondary/survivor_restriction/collect_jackknife.R ;;
 robustness-fit)
  cd "$PD_RUN_ROOT"; SLURM_ARRAY_TASK_ID=${1:?Supply task 0-6374} Rscript "$code_root/02_pdv/secondary/robustness/fit.R" full 0 ;;
 robustness-collect)
  cd "$PD_RUN_ROOT"; r 02_pdv/secondary/robustness/collect.R ;;
 random-panel-prepare) r 02_pdv/secondary/random_panel_size/run_random_panel_participant_jackknife.R "$code_root/shared/legacy/config.R" prepare ;;
 random-panel-geometry|random-panel-fit) r 02_pdv/secondary/random_panel_size/run_random_panel_participant_jackknife.R "$code_root/shared/legacy/config.R" "${stage#random-panel-}" "$@" ;;
 random-panel-collect) r 02_pdv/secondary/random_panel_size/collect_points.R ;;
 covariate-fit) r 02_pdv/secondary/covariate_design/fit.R "$@" ;;
 covariate-collect) r 02_pdv/secondary/covariate_design/collect.R ;;
 laboratory) r 02_pdv/secondary/laboratory_context/matched_analysis.R "$code_root/02_pdv/secondary/laboratory_context/matched_config.R" ;;
 ppc-biology) script=${1:?Supply the numbered biology stage filename}; shift
  r "02_pdv/secondary/ppc_biology/$script" "$code_root/02_pdv/secondary/ppc_biology/config.R" "$@" ;;
 render-simulations) r figures/main/fig02.R "$PD_RUN_ROOT" "$PD_RUN_ROOT/figures/main"
  r figures/supplementary/final/01_simulation_diagnostics.R "$PD_RUN_ROOT/figures/supplementary/figure_data" "$PD_RUN_ROOT/figures/supplementary" ;;
 render-pdv) r tools/collect_pdv_figure_inputs.R
  cd "$code_root";r figures/main/prepare_inputs.R 3 "$PD_RUN_ROOT" "$PD_RUN_ROOT/figure-inputs"
  r figures/main/fig03.R "$PD_RUN_ROOT/figure-inputs" "$PD_RUN_ROOT/figures/main"
  for script in 02_PPC_cumulative 03_PPC_biology 04_statistical_robustness 05_clinical_environmental_adjustment 06_cohort_and_protein_coverage; do
   r "figures/supplementary/final/$script.R" "$PD_RUN_ROOT/figures/supplementary/figure_data" "$PD_RUN_ROOT/figures/supplementary"
  done ;;
 *) echo "Unknown stage: $stage; see docs/SIMULATIONS_PDV.md" >&2; exit 2 ;;
esac
