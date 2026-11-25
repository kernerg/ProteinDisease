# Simulation configuration for the public package.
# Source tools/configure.sh first. This file keeps all simulation products
# in the same section layout as the scripts, including shared geometries.
package_root <- Sys.getenv("PD_EXPANDED_CODE_ROOT")
results_root <- Sys.getenv("PD_RUN_ROOT")
stopifnot(nzchar(package_root), nzchar(results_root))
source(file.path(package_root, "shared/legacy/config.R"), local = TRUE)
SIMULATION_ROOT <- file.path(results_root, "01_simulations")
SIMULATION_PRIMARY_ROOT <- file.path(SIMULATION_ROOT, "primary")
SIMULATION_SECONDARY_ROOT <- file.path(SIMULATION_ROOT, "secondary")
SIMULATION_PDV_ESTIMATOR_ROOT <- file.path(SIMULATION_PRIMARY_ROOT, "pdv_rp_validation")
SIMULATION_PDV_RP_ROOT <- SIMULATION_PDV_ESTIMATOR_ROOT
SIMULATION_RP_ONESTEP_ROOT <- file.path(SIMULATION_PRIMARY_ROOT, "rp_onestep_validation")
SIMULATION_AGE_LIABILITY_ROOT <- file.path(SIMULATION_SECONDARY_ROOT, "age_fixed_effect_robustness")
SIMULATION_PDV_AGE_R2_ROOT <- SIMULATION_AGE_LIABILITY_ROOT
SIMULATION_METHOD_COMPARISON_ROOT <- file.path(SIMULATION_SECONDARY_ROOT, "model_comparison")
SIMULATION_PDV_RP_GEOMETRY_ROOT <- file.path(SIMULATION_ROOT, "shared/geometries")

SIMULATION_RP_SELECTION_ROOT <- file.path(SIMULATION_PRIMARY_ROOT,'rp_selection_validation/full')
SIMULATION_NORMALIZATION_ROOT <- file.path(SIMULATION_SECONDARY_ROOT,'liability_normalization_validation/full')
