# ============================================================
# Canonical fixed effects for the ProteinDisease paper
# ============================================================
#
# This is the single source of truth for ordinary covariates conditioned on in
# the paper analyses.  Analysis-specific covariates (for example PPC fixed
# add-back terms) are NOT part of this set.
#
# Keep the covariate names here rather than duplicating them in input builders,
# prediction, localization or sensitivity analyses.

CANONICAL_QUANTITATIVE_COVARIATES <- c(
  "AGE",
  "BMI",
  paste0("BLOOD_PC", 1:5)
)

CANONICAL_CATEGORICAL_COVARIATES <- c(
  "SEX",
  "SMOKING_STATUS",
  "ALCOHOL_DRINKER_STATUS"
)

CANONICAL_FIXED_EFFECT_COVARIATES <- c(
  CANONICAL_QUANTITATIVE_COVARIATES,
  CANONICAL_CATEGORICAL_COVARIATES
)

canonical_fixed_effect_spec <- function() {
  list(
    quantitative = CANONICAL_QUANTITATIVE_COVARIATES,
    categorical = CANONICAL_CATEGORICAL_COVARIATES,
    all = CANONICAL_FIXED_EFFECT_COVARIATES,
    definition = paste(
      "Canonical ordinary fixed effects:",
      paste(CANONICAL_FIXED_EFFECT_COVARIATES, collapse = ", ")
    )
  )
}

canonical_fixed_effect_formula <- function(response = NULL) {
  rhs <- paste(CANONICAL_FIXED_EFFECT_COVARIATES, collapse = " + ")
  if (is.null(response)) stats::as.formula(paste("~", rhs))
  else stats::as.formula(paste(response, "~", rhs))
}

canonical_fixed_effect_design <- function(data) {
  data <- as.data.frame(data)
  miss <- setdiff(CANONICAL_FIXED_EFFECT_COVARIATES, names(data))
  if (length(miss)) {
    stop("Canonical fixed-effect data are missing: ", paste(miss, collapse = ", "))
  }
  for (x in CANONICAL_CATEGORICAL_COVARIATES) {
    data[[x]] <- droplevels(factor(data[[x]]))
  }
  stats::model.matrix(canonical_fixed_effect_formula(), data = data)
}

canonical_fixed_effect_qr <- function(data) {
  base::qr(canonical_fixed_effect_design(data))
}

canonical_residualize <- function(x, qr_fixed_effects) {
  x <- as.matrix(x)
  base::qr.resid(qr_fixed_effects, x)
}
