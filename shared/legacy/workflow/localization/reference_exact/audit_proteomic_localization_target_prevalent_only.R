#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

# ============================================================
# FINAL MANUSCRIPT PROTEOMIC-LOCALIZATION AVAILABILITY AUDIT
# ============================================================
#
# Master disease universe:
#   manuscript_target_ICDs_ge400_codes.txt
#
# Final localization phenotype:
#   TARGET PREVALENT ONLY
#
# This audit NEVER changes disease eligibility.
# It only asks whether the final localization workflow has a
# complete, internally readable set of outputs for each master ICD.
#
# A disease is considered complete when:
#   - localization_summary.tsv is readable and has finite P50;
#   - phenotype_definition, when present, is target_prevalent_only;
#   - localization_calibration.tsv is readable with positive finite
#     held-out calibration denominator;
#   - full_proteome_heldout_fits.tsv has all 5 folds;
#   - localization_fold_results.tsv has all 5 folds and at least one K;
#   - localization_curve.tsv is readable, monotonic, and anchored at
#     K=0 -> 0 and K=P -> 1;
#   - localization_fold_bootstrap.tsv is non-empty and contains P50.
#
# The generated missing-code list is HEADERLESS and can be passed
# directly to the localization SLURM array.
# ============================================================


BASE <-
  file.path(Sys.getenv("PD_AUXILIARY_RESULTS_ROOT"), "backup/reml/GCTA")

ICD_LIST <-
  file.path(Sys.getenv("PD_UKB_ROOT"), "code_data/manuscript_target_ICDs_ge400_codes.txt")

OUT_ROOT <-
  file.path(
    BASE,
    "proteomic_localization_5fold_target_prevalent_only"
  )

LIST_DIR <-
  file.path(Sys.getenv("PD_UKB_ROOT"), "code_data/manuscript_analysis_availability")

EXPECTED_FOLDS <- 5L

EXPECTED_PHENOTYPE_DEFINITION <-
  "target_prevalent_only"

dir.create(
  LIST_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# Helpers
# ============================================================

valid_nonempty <- function(f) {

  length(f) == 1L &&
    !is.na(f) &&
    file.exists(f) &&
    is.finite(file.info(f)$size) &&
    file.info(f)$size > 0
}


safe_read <- function(f) {

  if (!valid_nonempty(f))
    return(NULL)

  tryCatch(
    fread(
      f,
      showProgress = FALSE
    ),
    error = function(e)
      NULL
  )
}


safe_num <- function(x) {

  suppressWarnings(
    as.numeric(x)
  )
}


collapse_missing <- function(...) {

  x <- unlist(
    list(...)
  )

  x <- x[
    !is.na(x) &
      nzchar(x)
  ]

  paste(
    x,
    collapse = ","
  )
}


# ============================================================
# Read final frozen disease set
# ============================================================

if (!file.exists(ICD_LIST)) {

  stop(
    "Missing final manuscript ICD list: ",
    ICD_LIST
  )
}


codes <- fread(
  ICD_LIST,
  header = FALSE
)[[1]]

codes <- unique(
  as.character(codes)
)

codes <- codes[
  grepl(
    "^[A-Z][0-9]{2}$",
    codes
  )
]


cat(
  "\n============================================================\n",
  "FINAL TARGET-ONLY LOCALIZATION AUDIT\n",
  "============================================================\n",
  "Master manuscript ICDs: ",
  length(codes),
  "\n",
  sep = ""
)


# ============================================================
# Audit one ICD
# ============================================================

audit_one <- function(code) {

  d <- file.path(
    OUT_ROOT,
    code
  )

  summary_file <- file.path(
    d,
    "localization_summary.tsv"
  )

  calibration_file <- file.path(
    d,
    "localization_calibration.tsv"
  )

  heldout_file <- file.path(
    d,
    "full_proteome_heldout_fits.tsv"
  )

  fold_file <- file.path(
    d,
    "localization_fold_results.tsv"
  )

  curve_file <- file.path(
    d,
    "localization_curve.tsv"
  )

  bootstrap_file <- file.path(
    d,
    "localization_fold_bootstrap.tsv"
  )

  denominator_file <- file.path(
    d,
    "full_sample_denominator.tsv"
  )


  # ----------------------------------------------------------
  # Summary
  # ----------------------------------------------------------

  S <- safe_read(
    summary_file
  )

  summary_ok <-
    !is.null(S) &&
    nrow(S) >= 1L

  finite_P50 <- FALSE
  P50 <- NA_real_
  P_total <- NA_real_
  phenotype_definition_ok <- NA

  if (summary_ok) {

    if ("P50" %in% names(S)) {

      P50 <- safe_num(
        S$P50[1]
      )

      finite_P50 <-
        is.finite(P50)
    }

    if ("P_total" %in% names(S)) {

      P_total <- safe_num(
        S$P_total[1]
      )
    }

    if ("phenotype_definition" %in% names(S)) {

      phenotype_definition_ok <-
        identical(
          as.character(
            S$phenotype_definition[1]
          ),
          EXPECTED_PHENOTYPE_DEFINITION
        )
    }
  }


  # ----------------------------------------------------------
  # Full-sample denominator
  # ----------------------------------------------------------

  DEN <- safe_read(
    denominator_file
  )

  denominator_ok <-
    !is.null(DEN) &&
    nrow(DEN) >= 1L &&
    "Vp_full_0to10_obs" %in% names(DEN) &&
    is.finite(
      safe_num(
        DEN$Vp_full_0to10_obs[1]
      )
    ) &&
    safe_num(
      DEN$Vp_full_0to10_obs[1]
    ) > 0


  # ----------------------------------------------------------
  # Calibration
  # ----------------------------------------------------------

  CAL <- safe_read(
    calibration_file
  )

  calibration_ok <- FALSE
  calibration_denominator <- NA_real_

  if (
    !is.null(CAL) &&
    nrow(CAL) >= 1L
  ) {

    cal_col <- intersect(
      c(
        "mean_Vp_full_heldout_obs",
        "Vp_full_heldout_mean_obs"
      ),
      names(CAL)
    )

    if (length(cal_col)) {

      calibration_denominator <-
        safe_num(
          CAL[[cal_col[1]]][1]
        )

      calibration_ok <-
        is.finite(
          calibration_denominator
        ) &&
        calibration_denominator > 0
    }
  }


  # ----------------------------------------------------------
  # Five held-out full-proteome fits
  # ----------------------------------------------------------

  H <- safe_read(
    heldout_file
  )

  heldout_ok <- FALSE
  n_heldout_folds <- 0L

  if (
    !is.null(H) &&
    nrow(H) &&
    "fold" %in% names(H)
  ) {

    folds_H <- sort(
      unique(
        as.integer(
          H$fold[
            is.finite(
              safe_num(H$fold)
            )
          ]
        )
      )
    )

    n_heldout_folds <-
      length(
        folds_H
      )

    heldout_ok <-
      identical(
        folds_H,
        seq_len(
          EXPECTED_FOLDS
        )
      )

    if (
      heldout_ok &&
      "Vp_full_heldout_obs" %in% names(H)
    ) {

      heldout_ok <-
        all(
          is.finite(
            safe_num(
              H$Vp_full_heldout_obs
            )
          )
        )
    }
  }


  # ----------------------------------------------------------
  # Fold top-K results
  # ----------------------------------------------------------

  F <- safe_read(
    fold_file
  )

  fold_results_ok <- FALSE
  n_result_folds <- 0L
  n_K <- 0L
  n_fold_rows <- 0L

  if (
    !is.null(F) &&
    nrow(F) &&
    all(
      c(
        "fold",
        "K",
        "localization_ratio_calibrated"
      ) %in%
        names(F)
    )
  ) {

    n_fold_rows <- nrow(F)

    folds_F <- sort(
      unique(
        as.integer(
          F$fold[
            is.finite(
              safe_num(F$fold)
            )
          ]
        )
      )
    )

    Ks <- sort(
      unique(
        as.integer(
          F$K[
            is.finite(
              safe_num(F$K)
            )
          ]
        )
      )
    )

    n_result_folds <-
      length(
        folds_F
      )

    n_K <-
      length(
        Ks
      )

    expected_grid_rows <-
      EXPECTED_FOLDS *
      n_K

    fold_results_ok <-
      identical(
        folds_F,
        seq_len(
          EXPECTED_FOLDS
        )
      ) &&
      n_K > 0L &&
      nrow(F) ==
        expected_grid_rows
  }


  # ----------------------------------------------------------
  # Weighted isotonic curve
  # ----------------------------------------------------------

  C <- safe_read(
    curve_file
  )

  curve_ok <- FALSE
  curve_monotonic <- FALSE
  curve_anchor_0 <- FALSE
  curve_anchor_P <- FALSE

  if (
    !is.null(C) &&
    nrow(C) &&
    all(
      c(
        "K",
        "isotonic_ratio"
      ) %in%
        names(C)
    )
  ) {

    C[
      ,
      K_audit :=
        safe_num(K)
    ]

    C[
      ,
      ratio_audit :=
        safe_num(
          isotonic_ratio
        )
    ]

    C <- C[
      is.finite(K_audit) &
        is.finite(ratio_audit)
    ]

    setorder(
      C,
      K_audit
    )

    if (nrow(C)) {

      curve_monotonic <-
        all(
          diff(
            C$ratio_audit
          ) >=
            -1e-8
        )

      zero_row <- C[
        abs(K_audit) <
          1e-8
      ]

      curve_anchor_0 <-
        nrow(zero_row) >= 1L &&
        abs(
          zero_row$ratio_audit[1]
        ) <
          1e-6


      if (
        is.finite(P_total)
      ) {

        p_row <- C[
          abs(
            K_audit -
              P_total
          ) <
            1e-8
        ]

        curve_anchor_P <-
          nrow(p_row) >= 1L &&
          abs(
            p_row$ratio_audit[1] -
              1
          ) <
            1e-6
      }

      curve_ok <-
        curve_monotonic &&
        curve_anchor_0 &&
        curve_anchor_P
    }
  }


  # ----------------------------------------------------------
  # Fold bootstrap
  # ----------------------------------------------------------

  B <- safe_read(
    bootstrap_file
  )

  bootstrap_ok <- FALSE
  bootstrap_reps_observed <- 0L
  bootstrap_finite_P50 <- 0L

  if (
    !is.null(B) &&
    nrow(B) &&
    "P50" %in% names(B)
  ) {

    bootstrap_reps_observed <-
      nrow(B)

    bootstrap_finite_P50 <-
      sum(
        is.finite(
          safe_num(
            B$P50
          )
        )
      )

    bootstrap_ok <-
      bootstrap_reps_observed > 0L &&
      bootstrap_finite_P50 > 0L
  }


  # ----------------------------------------------------------
  # Overall completion
  #
  # For backward compatibility, if a completed result predates
  # the new phenotype_definition column then the root itself is
  # already target-only. But new final runs should carry the tag.
  # ----------------------------------------------------------

  phenotype_tag_pass <-
    isTRUE(
      phenotype_definition_ok
    ) ||
    is.na(
      phenotype_definition_ok
    )


  complete_localization <-
    summary_ok &&
    finite_P50 &&
    phenotype_tag_pass &&
    denominator_ok &&
    calibration_ok &&
    heldout_ok &&
    fold_results_ok &&
    curve_ok &&
    bootstrap_ok


  missing_parts <- character()

  if (!summary_ok)
    missing_parts <- c(missing_parts, "summary")

  if (summary_ok && !finite_P50)
    missing_parts <- c(missing_parts, "finite_P50")

  if (identical(phenotype_definition_ok, FALSE))
    missing_parts <- c(missing_parts, "wrong_phenotype_definition")

  if (!denominator_ok)
    missing_parts <- c(missing_parts, "full_sample_denominator")

  if (!calibration_ok)
    missing_parts <- c(missing_parts, "calibration")

  if (!heldout_ok)
    missing_parts <- c(missing_parts, "heldout_full_proteome_fits")

  if (!fold_results_ok)
    missing_parts <- c(missing_parts, "fold_results")

  if (!curve_ok)
    missing_parts <- c(missing_parts, "isotonic_curve")

  if (!bootstrap_ok)
    missing_parts <- c(missing_parts, "bootstrap")


  data.table(

    code =
      code,

    directory_exists =
      dir.exists(d),

    summary_ok =
      summary_ok,

    finite_P50 =
      finite_P50,

    P50 =
      P50,

    P_total =
      P_total,

    phenotype_definition_ok =
      phenotype_definition_ok,

    denominator_ok =
      denominator_ok,

    calibration_ok =
      calibration_ok,

    calibration_denominator =
      calibration_denominator,

    n_heldout_folds =
      n_heldout_folds,

    heldout_ok =
      heldout_ok,

    n_result_folds =
      n_result_folds,

    n_K =
      n_K,

    n_fold_rows =
      n_fold_rows,

    fold_results_ok =
      fold_results_ok,

    curve_monotonic =
      curve_monotonic,

    curve_anchor_0 =
      curve_anchor_0,

    curve_anchor_P =
      curve_anchor_P,

    curve_ok =
      curve_ok,

    bootstrap_reps_observed =
      bootstrap_reps_observed,

    bootstrap_finite_P50 =
      bootstrap_finite_P50,

    bootstrap_ok =
      bootstrap_ok,

    complete_localization =
      complete_localization,

    missing_parts =
      paste(
        missing_parts,
        collapse = ","
      )
  )
}


# ============================================================
# Run audit
# ============================================================

A <- rbindlist(
  lapply(
    codes,
    audit_one
  ),
  fill = TRUE
)


missing <- A[
  complete_localization == FALSE
]


# ============================================================
# Summary
# ============================================================

summary_dt <- data.table(

  metric = c(
    "master_ICDs",
    "directories_present",
    "finite_P50",
    "complete_calibration",
    "complete_5fold_results",
    "complete_curve",
    "complete_bootstrap",
    "COMPLETE_LOCALIZATION"
  ),

  n = c(
    length(codes),
    sum(A$directory_exists),
    sum(A$finite_P50),
    sum(A$calibration_ok),
    sum(A$fold_results_ok),
    sum(A$curve_ok),
    sum(A$bootstrap_ok),
    sum(A$complete_localization)
  )
)


cat(
  "\n============================================================\n",
  "SUMMARY\n",
  "============================================================\n",
  sep = ""
)

print(
  summary_dt
)


cat(
  "\n============================================================\n",
  "ICDs NEEDING FINAL TARGET-ONLY LOCALIZATION\n",
  "============================================================\n",
  sep = ""
)

print(
  missing[
    ,
    .(
      code,
      missing_parts
    )
  ]
)


# ============================================================
# Write outputs
# ============================================================

availability_file <- file.path(
  LIST_DIR,
  "manuscript_proteomic_localization_target_prevalent_only_availability.tsv"
)

summary_file <- file.path(
  LIST_DIR,
  "manuscript_proteomic_localization_target_prevalent_only_summary.tsv"
)

missing_file <- file.path(
  LIST_DIR,
  "ICDs_missing_proteomic_localization_target_prevalent_only.txt"
)


fwrite(
  A,
  availability_file,
  sep = "\t"
)


fwrite(
  summary_dt,
  summary_file,
  sep = "\t"
)


fwrite(
  missing[
    ,
    .(
      code
    )
  ],
  missing_file,
  col.names = FALSE,
  quote = FALSE
)


cat(
  "\n============================================================\n",
  "OUTPUTS\n",
  "============================================================\n",
  "Availability:\n  ",
  availability_file,
  "\n\n",
  "Summary:\n  ",
  summary_file,
  "\n\n",
  "Headerless rerun list:\n  ",
  missing_file,
  "\n",
  sep = ""
)
