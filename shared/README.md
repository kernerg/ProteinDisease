# Shared functions

These files contain operations reused across the paper. Start with the section
scripts; read the shared functions when you need the implementation details.

| File or folder | Role |
| --- | --- |
| `design.R` | Disease-specific covariates and the additional-medication block |
| `calibration.R` | Fixed-effect-aware threshold model and liability factors |
| `marginal_interval_prediction.R` | Total-liability conversion for clinical-inclusive prediction |
| `folds/` | Shared folds, aligned model inputs and reusable protein spectra |
| `medications/` | Frozen medication classification rules |
| `plot_section.R` | Common figure entry point used by the section plot scripts |
| `legacy/core/model/` | Numerical REML and covariance routines used by the analysis scripts |
| `legacy/core/input/` | Original protein/cohort preparation and data loaders |
| `legacy/workflow/` | Shared implementations retained for the supporting analyses |
| `legacy_helpers/` | GRM operations and temporal-correction helpers |
| `runtime/temporal_archive/` | Pinned routines required by the temporal correction |

The retained backend implementations are dependencies of the current workflows,
not alternative instructions for running the paper. They are kept together so
all sections call the same fitting and calibration routines where appropriate.
The temporal archive is a versioned dependency and should not be merged with
another fitting implementation without numerical validation.
