#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(optparse)
})

# ============================================================
# Define cumulative temporal phenotypes
# ============================================================
#
# Target-specific cumulative indicators:
#
#   C0  = target disease by baseline
#   C5  = target disease by baseline + 5 years
#   C10 = target disease by baseline + 10 years
#
# Participants carrying a prevalent/early ICD code that shares
# the same parent phecodeX as the target ICD are treated as
# prevalent cases of the target disease:
#
#   C0 = C5 = C10 = 1.
#
# They remain in the analysis but contribute zero to:
#
#   C5  - C0
#   C10 - C5.
# ============================================================

assert_file <- function(path, label = "file") {
  if (
    is.null(path) ||
      is.na(path) ||
      !nzchar(path) ||
      !file.exists(path)
  ) {
    stop(
      "Missing ",
      label,
      ": ",
      path,
      call. = FALSE
    )
  }
}

clean_icd <- function(x) {
  x <- gsub(
    "[^A-Za-z0-9]",
    "",
    toupper(
      as.character(x)
    )
  )

  sub(
    "^([A-Z][0-9]{2}).*$",
    "\\1",
    x
  )
}

phe_parent <- function(x) {
  sub(
    "\\..*$",
    "",
    as.character(x)
  )
}

row_any_date_before <- function(
  dt,
  columns,
  cutoff
) {
  if (!length(columns)) {
    return(
      rep(
        FALSE,
        nrow(dt)
      )
    )
  }

  out <- rep(
    FALSE,
    nrow(dt)
  )

  for (column in columns) {
    event_date <- as.IDate(
      dt[[column]]
    )

    out <- out |
      (
        !is.na(event_date) &
          event_date <= cutoff
      )
  }

  out
}

define_temporal_cumulative_traits <- function(
  sample_info_file,
  icd10,
  out_dir,

  year_days = 365.25,
  require_base_qc = TRUE,

  apply_related_prevalent = TRUE,

  phecodex_map = paste0(
    Sys.getenv("PD_UKB_ROOT"),
    "code_data/phecodeX_unrolled_ICD_WHO.csv"
  ),

  first_occurrence_rds = paste0(
    Sys.getenv("PD_UKB_ROOT"),
    "ukb_projects_data/",
    "ukb31063.first_occurrence.rds"
  ),

  baseline_date_file = paste0(
    Sys.getenv("PD_UKB_ROOT"),
    "ukb_projects_data/",
    "ukb31063.covars.with_genetic_pcs.",
    "labs_alcohol.blood_pcs.tsv.gz"
  ),

  related_prevalent_within_days = 183L,
  verbose = TRUE
) {
  assert_file(
    sample_info_file,
    "sample information file"
  )

  dir.create(
    out_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  dt <- fread(
    sample_info_file
  )

  if (!"eid" %in% names(dt)) {
    stop(
      "sample information file has no eid column",
      call. = FALSE
    )
  }

  if (!"days_to_event" %in% names(dt)) {
    stop(
      "sample information file has no days_to_event column",
      call. = FALSE
    )
  }

  dt[, eid := as.character(eid)]

  if (
    require_base_qc &&
      "pass_base_qc" %in% names(dt)
  ) {
    dt <- dt[
      pass_base_qc == TRUE
    ]
  }

  five_years <- 5 * year_days
  ten_years <- 10 * year_days

  has_target_event <- !is.na(
    dt$days_to_event
  )

  # ----------------------------------------------------------
  # Target-ICD cumulative phenotypes
  # ----------------------------------------------------------

  dt[, C0_target := as.integer(
    has_target_event &
      days_to_event <= 0
  )]

  dt[, C5_target := as.integer(
    has_target_event &
      days_to_event <= five_years
  )]

  dt[, C10_target := as.integer(
    has_target_event &
      days_to_event <= ten_years
  )]

  # ----------------------------------------------------------
  # Same-parent phecodeX prevalent disease
  # ----------------------------------------------------------

  dt[, related_prevalent := 0L]

  related_map <- data.table()
  related_fo_codes <- character()
  related_fo_columns <- character()
  target_phecodes <- character()
  target_parents <- character()

  if (apply_related_prevalent) {
    assert_file(
      phecodex_map,
      "phecodeX map"
    )

    assert_file(
      first_occurrence_rds,
      "first-occurrence RDS"
    )

    px <- fread(
      phecodex_map
    )

    required_map_columns <- c(
      "phecode",
      "ICD"
    )

    if (
      !all(
        required_map_columns %in%
          names(px)
      )
    ) {
      stop(
        "phecodeX map must contain columns phecode and ICD",
        call. = FALSE
      )
    }

    px[, `:=`(
      ICD_clean = clean_icd(ICD),
      phe_parent = phe_parent(phecode)
    )]

    target_clean <- clean_icd(
      icd10
    )

    target_phecodes <- unique(
      px[
        ICD_clean == target_clean,
        phecode
      ]
    )

    target_parents <- unique(
      phe_parent(
        target_phecodes
      )
    )

    if (!length(target_parents)) {
      stop(
        "Could not map target ICD ",
        icd10,
        " to a phecodeX parent",
        call. = FALSE
      )
    }

    related_map <- unique(
      px[
        phe_parent %in% target_parents,
        .(
          phecode,
          phe_parent,
          ICD,
          ICD_clean
        )
      ]
    )

    related_codes_clean <- unique(
      related_map$ICD_clean
    )

    # --------------------------------------------------------
    # Baseline protein dates
    # --------------------------------------------------------

    if (
      "BASELINE_PROTEIN_DATE" %in%
        names(dt)
    ) {
      dt[, BASELINE_PROTEIN_DATE :=
        as.IDate(
          BASELINE_PROTEIN_DATE
        )]
    } else {
      assert_file(
        baseline_date_file,
        "baseline-date file"
      )

      baseline_dt <- fread(
        baseline_date_file,
        select = c(
          "eid",
          "BASELINE_PROTEIN_DATE"
        )
      )

      baseline_dt[, `:=`(
        eid = as.character(eid),
        BASELINE_PROTEIN_DATE =
          as.IDate(
            BASELINE_PROTEIN_DATE
          )
      )]

      baseline_dt <- unique(
        baseline_dt,
        by = "eid"
      )

      dt <- baseline_dt[
        dt,
        on = "eid"
      ]
    }

    if (
      anyNA(
        dt$BASELINE_PROTEIN_DATE
      )
    ) {
      stop(
        "Missing baseline protein date for ",
        sum(
          is.na(
            dt$BASELINE_PROTEIN_DATE
          )
        ),
        " participants",
        call. = FALSE
      )
    }

    # --------------------------------------------------------
    # Full first-occurrence matrix
    # --------------------------------------------------------

    fo <- as.data.table(
      readRDS(
        first_occurrence_rds
      )
    )

    if (!"eid" %in% names(fo)) {
      setnames(
        fo,
        1L,
        "eid"
      )
    }

    fo[, eid := as.character(eid)]

    fo_columns <- grep(
      "^fo_date_",
      names(fo),
      value = TRUE
    )

    fo_codes <- sub(
      "^fo_date_",
      "",
      fo_columns
    )

    fo_codes_clean <- clean_icd(
      fo_codes
    )

    related_index <- which(
      fo_codes_clean %in%
        related_codes_clean
    )

    related_fo_codes <- fo_codes[
      related_index
    ]

    related_fo_columns <- fo_columns[
      related_index
    ]

    if (!length(related_fo_columns)) {
      warning(
        "No first-occurrence columns matched the same-parent ",
        "phecodeX ICD set for ",
        icd10,
        call. = FALSE
      )
    } else {
      fo_sub <- fo[
        ,
        c(
          "eid",
          related_fo_columns
        ),
        with = FALSE
      ]

      fo_sub <- fo_sub[
        dt,
        on = "eid"
      ]

      cutoff_date <-
        dt$BASELINE_PROTEIN_DATE +
        related_prevalent_within_days

      dt[, related_prevalent :=
        as.integer(
          row_any_date_before(
            dt = fo_sub,
            columns =
              related_fo_columns,
            cutoff =
              cutoff_date
          )
        )]
    }
  }

  # ----------------------------------------------------------
  # Final cumulative phenotypes
  # ----------------------------------------------------------
  #
  # A same-parent prevalent/early diagnosis means that disease
  # was already present at baseline for this analysis.
  # Therefore it is carried forward through every cumulative
  # boundary.
  # ----------------------------------------------------------

  dt[, `:=`(
    C0 = pmax(
      C0_target,
      related_prevalent
    ),

    C5 = pmax(
      C5_target,
      related_prevalent
    ),

    C10 = pmax(
      C10_target,
      related_prevalent
    )
  )]

  stopifnot(
    all(dt$C0 %in% 0:1),
    all(dt$C5 %in% 0:1),
    all(dt$C10 %in% 0:1),
    all(dt$C0 <= dt$C5),
    all(dt$C5 <= dt$C10)
  )

  # ----------------------------------------------------------
  # Require complete observation through ten years
  # ----------------------------------------------------------

  if ("days_to_death" %in% names(dt)) {
    dt <- dt[
      is.na(days_to_death) |
        days_to_death >= ten_years
    ]
  }

  # ----------------------------------------------------------
  # Diagnostics
  # ----------------------------------------------------------

  diagnostic <- data.table(
    icd10 = icd10,

    n = nrow(dt),

    n_target_prevalent =
      sum(dt$C0_target),

    n_related_prevalent =
      sum(dt$related_prevalent),

    n_related_only =
      sum(
        dt$related_prevalent == 1L &
          dt$C0_target == 0L
      ),

    n_final_prevalent =
      sum(dt$C0),

    n_near =
      sum(dt$C5 - dt$C0),

    n_far =
      sum(dt$C10 - dt$C5),

    related_prevalent_within_days =
      related_prevalent_within_days,

    target_phecodes =
      paste(
        target_phecodes,
        collapse = ","
      ),

    target_parents =
      paste(
        target_parents,
        collapse = ","
      ),

    n_related_icd_codes =
      nrow(related_map),

    n_related_fo_columns =
      length(
        related_fo_columns
      )
  )

  if (verbose) {
    cat(
      "\n=========================================\n",
      "Temporal cumulative phenotypes\n",
      "=========================================\n",
      sep = ""
    )

    print(
      diagnostic
    )
  }

  # ----------------------------------------------------------
  # Outputs
  # ----------------------------------------------------------

  prefix <- file.path(
    out_dir,
    paste0(
      icd10,
      ".temporal_cumulative"
    )
  )

  fwrite(
    dt[
      ,
      .(
        FID = eid,
        IID = eid
      )
    ],
    paste0(
      prefix,
      ".keep.txt"
    ),
    sep = "\t",
    col.names = FALSE
  )

  fwrite(
    dt[
      ,
      .(
        FID = eid,
        IID = eid,
        C0,
        C5,
        C10
      )
    ],
    paste0(
      prefix,
      ".pheno.txt"
    ),
    sep = "\t"
  )

  fwrite(
    dt,
    paste0(
      prefix,
      ".sample_table.tsv"
    ),
    sep = "\t"
  )

  fwrite(
    diagnostic,
    paste0(
      prefix,
      ".related_prevalent_summary.tsv"
    ),
    sep = "\t"
  )

  if (apply_related_prevalent) {
    fwrite(
      related_map,
      paste0(
        prefix,
        ".phecodex_same_parent_icd_map.tsv"
      ),
      sep = "\t"
    )

    fwrite(
      data.table(
        code =
          related_fo_codes,

        fo_column =
          related_fo_columns,

        code_clean =
          clean_icd(
            related_fo_codes
          )
      ),
      paste0(
        prefix,
        ".phecodex_same_parent_fo_codes.tsv"
      ),
      sep = "\t"
    )

    fwrite(
      dt[
        related_prevalent == 1L,
        .(
          FID = eid,
          IID = eid
        )
      ],
      paste0(
        prefix,
        ".related_prevalent_cases.txt"
      ),
      sep = "\t",
      col.names = FALSE
    )
  }

  invisible(dt)
}

# ============================================================
# CLI
# ============================================================

if (sys.nframe() == 0L) {
  option_list <- list(
    make_option(
      "--sample_info_file",
      type = "character"
    ),

    make_option(
      "--icd10",
      type = "character"
    ),

    make_option(
      "--out_dir",
      type = "character"
    ),

    make_option(
      "--year_days",
      type = "double",
      default = 365.25
    ),

    make_option(
      "--related_prevalent_within_days",
      type = "integer",
      default = 183L
    ),

    make_option(
      "--phecodex_map",
      type = "character",
      default = paste0(
        Sys.getenv("PD_UKB_ROOT"),
        "code_data/phecodeX_unrolled_ICD_WHO.csv"
      )
    ),

    make_option(
      "--first_occurrence_rds",
      type = "character",
      default = paste0(
        Sys.getenv("PD_UKB_ROOT"),
        "ukb_projects_data/",
        "ukb31063.first_occurrence.rds"
      )
    ),

    make_option(
      "--baseline_date_file",
      type = "character",
      default = paste0(
        Sys.getenv("PD_UKB_ROOT"),
        "ukb_projects_data/",
        "ukb31063.covars.with_genetic_pcs.",
        "labs_alcohol.blood_pcs.tsv.gz"
      )
    ),

    make_option(
      "--no_related_prevalent",
      action = "store_true",
      default = FALSE
    ),

    make_option(
      "--no_require_base_qc",
      action = "store_true",
      default = FALSE
    ),

    make_option(
      "--quiet",
      action = "store_true",
      default = FALSE
    )
  )

  opt <- parse_args(
    OptionParser(
      option_list = option_list
    )
  )

  define_temporal_cumulative_traits(
    sample_info_file =
      opt$sample_info_file,

    icd10 =
      opt$icd10,

    out_dir =
      opt$out_dir,

    year_days =
      opt$year_days,

    require_base_qc =
      !opt$no_require_base_qc,

    apply_related_prevalent =
      !opt$no_related_prevalent,

    phecodex_map =
      opt$phecodex_map,

    first_occurrence_rds =
      opt$first_occurrence_rds,

    baseline_date_file =
      opt$baseline_date_file,

    related_prevalent_within_days =
      opt$related_prevalent_within_days,

    verbose =
      !opt$quiet
  )
}