# Construct the covariates for one target disease.
#
# The aligned analysis bundle (a) contains participant IDs, the shared
# non-medication covariates (C), and baseline medication indicators (M).
# The membership table says which products belong to each selected treatment
# class for each disease. Selection is frozen before these analyses run.
#
# Returns:
#   C                 covariates used for proteins, outcomes and calibration
#   extra_medication  medication block used in the cross-modality analysis
#   removed           indicators excluded from that additional block
#   omitted           redundant covariates dropped from the fitting design
#   age_center        training-sample mean used to center age squared

expanded_design <- function(a, members, code,
                            fit_rows = seq_along(a$eid), original = FALSE) {
  stopifnot(code %in% a$codes,
            identical(rownames(a$M), as.character(a$eid)),
            length(fit_rows) > 0, !anyDuplicated(fit_rows))
  covariates <- a$C
  stopifnot("AGE" %in% colnames(covariates), all(is.finite(covariates)))

  # 1. The earlier-design sensitivity uses the original non-medication
  # covariates without adding age squared or target-specific treatment terms.
  if (original) {
    return(list(C = covariates, extra_medication = a$M, removed = character()))
  }

  # 2. Center age in the fitting participants, then add its square.
  # A held-out participant uses this same training-sample center.
  age_center <- mean(covariates[fit_rows, "AGE"])
  covariates <- cbind(covariates, AGE2 = (covariates[, "AGE"] - age_center)^2)

  # 3. Pool eligible products into their selected medication classes.
  # A participant taking two products in one class is still counted once.
  disease_members <- members[members$ICD10 == code, , drop = FALSE]
  stopifnot(all(disease_members$panel_indicator %in% colnames(a$M)))
  selected_classes <- unique(disease_members$drug_class)
  for (drug_class in selected_classes) {
    products <- unique(disease_members$panel_indicator[
      disease_members$drug_class == drug_class
    ])
    class_use <- as.integer(rowSums(a$M[, products, drop = FALSE]) > 0)
    covariates <- cbind(covariates, class_use)
    colnames(covariates)[ncol(covariates)] <- paste0("target_", drug_class)
  }

  # 4. Remove redundant covariate columns in the fitting sample. For example,
  # a medication class may have no remaining users after a deletion. Preserve
  # the original column order for the independent terms retained by QR.
  decomposition <- qr(covariates[fit_rows, , drop = FALSE])
  retained <- sort(decomposition$pivot[seq_len(decomposition$rank)])
  omitted <- setdiff(colnames(covariates), colnames(covariates)[retained])

  # 5. Exclude products already used as covariates from the additional-
  # medication modality. Also exclude the directly overlapping aggregate
  # encodings below, so treatment information is not entered a second time.
  overlapping_indicators <- list(
    ACE_inhibitor = c("primary_ACEi", "RAAS"),
    ARB = c("primary_ARB", "RAAS"),
    RAAS = c("primary_ACEi", "primary_ARB", "RAAS"),
    beta_blocker = "primary_beta_blocker",
    dihydropyridine_CCB = "primary_CCB",
    rate_limiting_CCB = "primary_CCB",
    thiazide_diuretic = "primary_diuretic",
    loop_diuretic = "primary_diuretic",
    centrally_acting_antihypertensive = "primary_other_antihypertensive",
    metformin = "metformin"
  )
  removed <- intersect(colnames(a$M), unique(c(
    disease_members$panel_indicator,
    unlist(overlapping_indicators[selected_classes])
  )))

  list(
    C = covariates[, retained, drop = FALSE],
    extra_medication = a$M[, setdiff(colnames(a$M), removed), drop = FALSE],
    removed = removed,
    omitted = omitted,
    age_center = age_center
  )
}
