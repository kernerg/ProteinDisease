#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ============================================================
# Sources of variation in PPC1-PPC10
# ============================================================
#
# For each PPC:
#
#   A. Individual-variable scan
#      Descriptive / interpretable associations.
#
#   B. Six-block leave-one-block-out decomposition
#
#      Blocks:
#
#        1. demographics_lifestyle
#        2. genetic_ancestry
#        3. sampling_context
#        4. blood_cells
#        5. serum_biomarkers
#        6. prevalent_disease
#
#      For each block b:
#
#        unique incremental R2_b =
#
#          R2(all six blocks)
#            -
#          R2(all blocks except b)
#
#      Thus every block is tested conditional on ALL OTHER
#      measured sources of variation.
#
# Prevalent disease:
#
#   direct 3-character ICD10 prefix with first occurrence
#   <= BASELINE_PROTEIN_DATE.
#
# ============================================================


# ============================================================
# 1. Files / settings -- fresh v15 annex inputs
# ============================================================

if (!nzchar(Sys.getenv("SLURM_JOB_ID")) ||
    !grepl("^compute-", unname(Sys.info()[["nodename"]]))) {
  stop("Submit this analysis through Slurm; do not run on a login node.")
}

args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=1L) stop("Usage: Rscript 01_ppc_covariate_architecture.R annex_config.R")
cfg_env <- new.env(parent=baseenv()); sys.source(normalizePath(args[1]),envir=cfg_env); cfg <- as.list(cfg_env)

PHENO_FILE <- file.path(cfg$INPUT_BUILD_ROOT,"02_natural_ppcs","PPC1_to_PPC20_scores.tsv.gz")
COVAR_FILE <- cfg$ANNEX_EXTENDED_COVARIATES
BLOCK_FILE <- cfg$ANNEX_EXTENDED_COVARIATE_BLOCKS
QC_FILE <- cfg$ANNEX_EXTENDED_COVARIATE_QC
FIRST_OCCURRENCE_FILE <- cfg$ANNEX_FIRST_OCCURRENCE_RDS
OUT <- file.path(cfg$ANNEX_PPC_ROOT,"ppc_covariate_architecture")
EXPECTED_N <- 43738L
N_PPCS <- 10L
MAX_MISSING <- 0.10
BLOCK_MAX_MISSING <- 0.20
MIN_DISEASE_PREVALENCE <- 0.01
ICD_PREFIX_LENGTH <- 3L

used_files <- c(PHENO_FILE,COVAR_FILE,BLOCK_FILE,QC_FILE,FIRST_OCCURRENCE_FILE)
if (!all(file.exists(used_files))) stop("Missing fresh/raw PPC covariate input: ",paste(used_files[!file.exists(used_files)],collapse=", "))
if (dir.exists(OUT)) stop("Output folder already exists; inspect/archive before rerunning: ",OUT)
dir.create(OUT,recursive=TRUE); writeLines("Analysis not yet complete",file.path(OUT,"INCOMPLETE"))
fwrite(data.table(file=normalizePath(used_files),md5=unname(tools::md5sum(used_files))),file.path(OUT,"analysis_input_hashes.tsv"),sep="\t")
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1L])
if (!is.na(script_file) && file.exists(script_file)) file.copy(script_file,file.path(OUT,"analysis_script.R"))
capture.output(sessionInfo(),file=file.path(OUT,"sessionInfo.txt"))

# ============================================================
# 2. Helpers
# ============================================================

is_categorical_variable <- function(x) {

  if (
    is.character(x) ||
    is.factor(x)
  ) {
    return(TRUE)
  }

  n_unique <- uniqueN(
    x,
    na.rm = TRUE
  )

  n_unique <= 30
}


make_term <- function(
    dt,
    v
) {

  if (
    is_categorical_variable(
      dt[[v]]
    )
  ) {

    paste0(
      "factor(`",
      v,
      "`)"
    )

  } else {

    paste0(
      "scale(`",
      v,
      "`)"
    )
  }
}


make_formula <- function(
    response,
    variables,
    dt
) {

  if (!length(variables)) {
    return(
      as.formula(
        paste(
          response,
          "~ 1"
        )
      )
    )
  }

  terms <- vapply(
    variables,
    function(v) {
      make_term(
        dt,
        v
      )
    },
    character(1)
  )

  as.formula(
    paste(
      response,
      "~",
      paste(
        terms,
        collapse = " + "
      )
    )
  )
}


# ============================================================
# 3. Read PPC scores
# ============================================================

message("Reading corrected natural PPC1-PPC10 scores...")
pheno <- fread(PHENO_FILE)

# Current v15 natural-PPC export contains IID + PPC1...PPC20.
# Accept eid as a backwards-compatible participant-ID name.
if (!"IID" %in% names(pheno)) {
  if ("eid" %in% names(pheno)) {
    pheno[, IID := as.character(eid)]
  } else {
    stop("The PPC score file lacks a participant ID column (IID/eid).")
  }
}

pheno[, IID := as.character(IID)]

ppc_names <- paste0("PPC", seq_len(N_PPCS))

if (!all(ppc_names %in% names(pheno))) {
  stop(
    "The PPC score file lacks required PPC columns: ",
    paste(setdiff(ppc_names, names(pheno)), collapse = ", ")
  )
}

if (anyNA(pheno$IID) || anyDuplicated(pheno$IID) || nrow(pheno) != EXPECTED_N) {
  stop("PPC sample IDs/count do not match the prepared basis.")
}
ppc_dt <- pheno[, c("IID", ppc_names), with = FALSE]
setnames(ppc_dt, "IID", "eid")
if (any(!is.finite(as.matrix(ppc_dt[, ..ppc_names])))) {
  stop("Non-finite PPC scores.")
}
message("PPC sample N = ", nrow(ppc_dt))

# ============================================================
# 4. Read extended covariates / blocks / QC
# ============================================================

message(
  "Reading extended covariates..."
)

cov <- fread(
  COVAR_FILE
)

cov[
  ,
  eid :=
    as.character(eid)
]

if (anyNA(cov$eid) || anyDuplicated(cov$eid)) stop("Duplicate/missing covariate IDs.")

blocks <- fread(
  BLOCK_FILE
)

qc <- fread(
  QC_FILE
)

usable_variables <- qc[
  is.finite(
    missing_fraction
  ) &
    missing_fraction <=
      MAX_MISSING &
    n_unique > 1,
  variable
]

blocks <- blocks[
  variable %in%
    usable_variables
]


# ============================================================
# 5. Merge PPCs and covariates
# ============================================================

d <- merge(
  ppc_dt,
  cov,
  by = "eid",
  all.x = TRUE,
  sort = FALSE
)

message(
  "Merged PPC sample N = ",
  nrow(d)
)

if (
  !"BASELINE_PROTEIN_DATE" %in%
    names(d)
) {
  stop(
    "BASELINE_PROTEIN_DATE is required to define prevalent disease."
  )
}

d[
  ,
  BASELINE_PROTEIN_DATE :=
    as.IDate(
      BASELINE_PROTEIN_DATE
    )
]


# ============================================================
# 6. Build prevalent ICD10 disease matrix
# ============================================================
#
# Based on the same first-occurrence representation used by the
# temporal pipeline:
#
#   fo_date_<ICD>
#
# We collapse detailed codes to 3-character ICD prefixes.
#
# Example:
#
#   fo_date_E110
#   fo_date_E111
#   fo_date_E119
#
# become:
#
#   PREV_E11
#
# and:
#
#   PREV_E11 = 1
#
# if ANY matching first-occurrence date is
# <= BASELINE_PROTEIN_DATE.
#
# ============================================================

message(
  "Reading first-occurrence data..."
)

fo <- as.data.table(
  readRDS(
    FIRST_OCCURRENCE_FILE
  )
)

if (
  !"eid" %in%
    names(fo)
) {
  setnames(
    fo,
    1L,
    "eid"
  )
}

fo[
  ,
  eid :=
    as.character(eid)
]

if (anyNA(fo$eid) || anyDuplicated(fo$eid)) stop("Duplicate/missing first-occurrence IDs.")

fo_cols <- grep(
  "^fo_date_",
  names(fo),
  value = TRUE
)

if (!length(fo_cols)) {
  stop(
    "No fo_date_* columns found in first-occurrence RDS."
  )
}

fo_codes <- sub(
  "^fo_date_",
  "",
  fo_cols
)

# Remove punctuation if present and normalize case.
fo_codes_clean <- toupper(
  gsub(
    "[^A-Z0-9]",
    "",
    fo_codes
  )
)

icd_prefix <- substr(
  fo_codes_clean,
  1L,
  ICD_PREFIX_LENGTH
)

prefix_map <- data.table(
  column = fo_cols,
  code = fo_codes_clean,
  prefix = icd_prefix
)

# Require something that resembles a 3-character ICD10 code:
# one letter + two characters/numbers.
prefix_map <- prefix_map[
  grepl(
    "^[A-Z][0-9][0-9]$",
    prefix
  )
]

message(
  "Candidate ICD prefixes = ",
  uniqueN(
    prefix_map$prefix
  )
)


# ------------------------------------------------------------
# Align FO data to the PPC sample
# ------------------------------------------------------------

fo <- fo[
  d[
    ,
    .(
      eid,
      BASELINE_PROTEIN_DATE
    )
  ],
  on = "eid"
]

stopifnot(
  identical(
    fo$eid,
    d$eid
  )
)


# ------------------------------------------------------------
# Efficiently generate one binary prevalent variable per prefix
# ------------------------------------------------------------

message(
  "Constructing prevalent disease indicators..."
)

disease_list <- vector(
  "list",
  length(
    unique(
      prefix_map$prefix
    )
  )
)

prefixes <- sort(
  unique(
    prefix_map$prefix
  )
)

for (
  ii in seq_along(prefixes)
) {

  prefix <- prefixes[ii]

  if (
    ii %% 25L ==
      0L
  ) {
    message(
      "  ICD prefix ",
      ii,
      " / ",
      length(prefixes)
    )
  }

  # data.table does not use !! tidy evaluation; reset explicitly.
  cols <- prefix_map[
    prefix ==
      prefixes[ii],
    column
  ]

  M <- fo[
    ,
    ..cols
  ]

  # Convert all matching first-occurrence columns to numeric
  # IDate representation.
  #
  # Dates in the RDS are handled the same way as in the
  # temporal scripts: as.IDate().
  date_mat <- matrix(
    NA_real_,
    nrow = nrow(M),
    ncol = ncol(M)
  )

  for (
    jj in seq_along(cols)
  ) {

    date_mat[
      ,
      jj
    ] <- as.numeric(
      as.IDate(
        M[[jj]]
      )
    )
  }

  baseline_num <- as.numeric(
    fo$BASELINE_PROTEIN_DATE
  )

  prevalent <- rowSums(
    date_mat <=
      baseline_num,
    na.rm = TRUE
  ) > 0

  disease_list[[ii]] <- data.table(
    eid =
      fo$eid,

    value =
      as.integer(
        prevalent
      )
  )

  setnames(
    disease_list[[ii]],
    "value",
    paste0(
      "PREV_",
      prefix
    )
  )
}


# ------------------------------------------------------------
# Assemble prevalence table
# ------------------------------------------------------------

prev_dt <- data.table(
  eid = d$eid
)

for (
  ii in seq_along(
    disease_list
  )
) {

  v <- setdiff(
    names(
      disease_list[[ii]]
    ),
    "eid"
  )

  prev_dt[
    ,
    (v) :=
      disease_list[[ii]][[v]]
  ]
}


# ------------------------------------------------------------
# Filter to common prevalent diseases
# ------------------------------------------------------------

disease_cols_all <- setdiff(
  names(prev_dt),
  "eid"
)

prevalence_dt <- rbindlist(
  lapply(
    disease_cols_all,
    function(v) {

      data.table(
        variable = v,

        ICD =
          sub(
            "^PREV_",
            "",
            v
          ),

        prevalence =
          mean(
            prev_dt[[v]] == 1L,
            na.rm = TRUE
          ),

        n_prevalent =
          sum(
            prev_dt[[v]] == 1L,
            na.rm = TRUE
          ),

        n =
          sum(
            !is.na(
              prev_dt[[v]]
            )
          )
      )
    }
  )
)

prevalence_dt <- prevalence_dt[
  prevalence >=
    MIN_DISEASE_PREVALENCE
]

setorder(
  prevalence_dt,
  -prevalence
)

disease_covars <-
  prevalence_dt$variable

message(
  "Prevalent ICD prefixes with prevalence >= ",
  MIN_DISEASE_PREVALENCE,
  ": ",
  length(
    disease_covars
  )
)

print(
  prevalence_dt[
    1:min(
      .N,
      30
    )
  ]
)

fwrite(
  prevalence_dt,
  file.path(
    OUT,
    "prevalent_ICD10_prefixes_used.tsv"
  ),
  sep = "\t"
)


# ------------------------------------------------------------
# Keep selected diseases only and merge
# ------------------------------------------------------------

prev_use <- prev_dt[
  ,
  c(
    "eid",
    disease_covars
  ),
  with = FALSE
]

d <- merge(
  d,
  prev_use,
  by = "eid",
  all.x = TRUE,
  sort = FALSE
)

stopifnot(
  identical(
    d$eid,
    ppc_dt$eid
  )
)


# ============================================================
# 7. Define six analysis blocks
# ============================================================

demographic_covars <- intersect(
  c(
    "SEX",
    "AGE",
    "BMI",
    "SMOKING_STATUS",
    "ALCOHOL_DRINKER_STATUS"
  ),
  names(d)
)

genetic_pc_covars <- intersect(
  paste0(
    "GENETIC_PC",
    1:20
  ),
  names(d)
)

sampling_covars <- intersect(
  blocks[
    block ==
      "sampling_context",
    variable
  ],
  names(d)
)

blood_covars <- intersect(
  blocks[
    block ==
      "blood_cells",
    variable
  ],
  names(d)
)

serum_covars <- intersect(
  blocks[
    block ==
      "serum_biomarkers",
    variable
  ],
  names(d)
)


# ------------------------------------------------------------
# Drop redundant representations where desired
# ------------------------------------------------------------

sampling_covars <- setdiff(
  sampling_covars,
  c(
    "ASSESSMENT_MONTH_DERIVED",
    "BLOOD_DRAW_HOUR"
  )
)


analysis_blocks <- list(

  demographics_lifestyle =
    demographic_covars,

  genetic_ancestry =
    genetic_pc_covars,

  sampling_context =
    sampling_covars,

  blood_cells =
    blood_covars,

  serum_biomarkers =
    serum_covars,

  prevalent_disease =
    disease_covars
)


message(
  "\nVariables per block:"
)

print(
  data.table(
    block =
      names(
        analysis_blocks
      ),

    n_variables =
      lengths(
        analysis_blocks
      )
  )
)


# ============================================================
# 8. Individual covariate scan
# ============================================================
#
# Keep this as a complementary descriptive analysis.
#
# For every variable X:
#
#   PPC ~ all demographic/lifestyle + ancestry covariates + X
#
# except when X itself belongs to those conventional blocks,
# in which case X is removed from the adjustment set.
#
# Disease indicators are also tested individually.
#
# This is NOT the main block decomposition.
# ============================================================

core_covars <- c(
  demographic_covars,
  genetic_pc_covars
)


test_covariate <- function(
    dt,
    ppc,
    variable,
    adjustment_covars
) {

  vars_needed <- unique(
    c(
      ppc,
      variable,
      adjustment_covars
    )
  )

  dd <- dt[
    complete.cases(
      dt[
        ,
        ..vars_needed
      ]
    ),
    ..vars_needed
  ]

  if (
    nrow(dd) <
      500
  ) {
    return(NULL)
  }

  dd[
    ,
    Y :=
      as.numeric(
        scale(
          get(ppc)
        )
      )
  ]

  f0 <- make_formula(
    "Y",
    adjustment_covars,
    dd
  )

  fit0 <- lm(
    f0,
    data = dd
  )

  categorical <-
    is_categorical_variable(
      dd[[variable]]
    )

  if (categorical) {

    dd[
      ,
      CANDIDATE :=
        as.factor(
          get(variable)
        )
    ]

    fit1 <- update(
      fit0,
      . ~ . + CANDIDATE
    )

    a <- anova(
      fit0,
      fit1
    )

    p <-
      a$`Pr(>F)`[2]

    beta <- NA_real_
    se <- NA_real_

  } else {

    x <- as.numeric(
      dd[[variable]]
    )

    if (
      !is.finite(
        sd(x)
      ) ||
      sd(x) == 0
    ) {
      return(NULL)
    }

    dd[
      ,
      CANDIDATE :=
        as.numeric(
          scale(x)
        )
    ]

    fit1 <- update(
      fit0,
      . ~ . + CANDIDATE
    )

    co <- coef(
      summary(
        fit1
      )
    )

    beta <-
      co[
        "CANDIDATE",
        "Estimate"
      ]

    se <-
      co[
        "CANDIDATE",
        "Std. Error"
      ]

    p <-
      co[
        "CANDIDATE",
        "Pr(>|t|)"
      ]
  }

  rss0 <- sum(
    resid(
      fit0
    )^2
  )

  rss1 <- sum(
    resid(
      fit1
    )^2
  )

  data.table(
    PPC = ppc,
    variable = variable,
    categorical = categorical,
    n = nrow(dd),
    beta_std = beta,
    se_std = se,
    p = p,

    partial_r2 =
      pmax(
        0,
        (
          rss0 -
            rss1
        ) /
          rss0
      )
  )
}


candidate_table <- rbindlist(
  lapply(
    names(
      analysis_blocks
    ),
    function(bb) {

      data.table(
        variable =
          analysis_blocks[[bb]],

        block =
          bb
      )
    }
  )
)

candidate_table <- unique(
  candidate_table,
  by = c(
    "variable",
    "block"
  )
)


association_results <- rbindlist(
  lapply(
    paste0(
      "PPC",
      1:N_PPCS
    ),
    function(ppc) {

      message(
        "Individual scan: ",
        ppc
      )

      rbindlist(
        lapply(
          seq_len(
            nrow(
              candidate_table
            )
          ),
          function(ii) {

            v <-
              candidate_table$variable[ii]

            bb <-
              candidate_table$block[ii]

            adjustment_covars <-
              if (
                bb %in%
                  c(
                    "demographics_lifestyle",
                    "genetic_ancestry"
                  )
              ) {

                setdiff(
                  core_covars,
                  v
                )

              } else {

                core_covars
              }

            tryCatch(
              test_covariate(
                dt = d,
                ppc = ppc,
                variable = v,
                adjustment_covars =
                  adjustment_covars
              ),
              error = function(e) {

                warning(
                  ppc,
                  " / ",
                  v,
                  ": ",
                  conditionMessage(e)
                )

                NULL
              }
            )
          }
        ),
        fill = TRUE
      )
    }
  ),
  fill = TRUE
)

association_results <- merge(
  association_results,
  candidate_table,
  by = "variable",
  all.x = TRUE
)

association_results[
  ,
  q_global :=
    p.adjust(
      p,
      method = "BH"
    )
]

association_results[
  ,
  q_within_PPC :=
    p.adjust(
      p,
      method = "BH"
    ),
  by = PPC
]

fwrite(
  association_results,
  file.path(
    OUT,
    "PPC1_PPC10_all_covariate_associations.tsv"
  ),
  sep = "\t"
)


# ============================================================
# 9. Prepare blocks for leave-one-block-out model
# ============================================================
#
# Missingness handling:
#
# To make R2 differences valid, ALL reduced models and the full
# model for a given PPC must use exactly the same participants.
#
# Therefore we first define ONE common analysis dataset using
# all variables entering the six-block model.
#
# ============================================================

usable_block_variables <- list()

for (
  bb in names(
    analysis_blocks
  )
) {

  vv <-
    analysis_blocks[[bb]]

  vv <- vv[
    vv %in%
      names(d)
  ]

  # Disease indicators have no missingness by construction.
  if (
    bb !=
      "prevalent_disease"
  ) {

    vv <- vv[
      vapply(
        vv,
        function(v) {

          mean(
            is.na(
              d[[v]]
            )
          ) <=
            BLOCK_MAX_MISSING &&
            uniqueN(
              d[[v]],
              na.rm = TRUE
            ) > 1

        },
        logical(1)
      )
    ]

  } else {

    vv <- vv[
      vapply(
        vv,
        function(v) {

          uniqueN(
            d[[v]],
            na.rm = TRUE
          ) > 1

        },
        logical(1)
      )
    ]
  }

  usable_block_variables[[bb]] <-
    vv
}


block_variable_table <- rbindlist(
  lapply(
    names(
      usable_block_variables
    ),
    function(bb) {

      data.table(
        block = bb,
        variable =
          usable_block_variables[[bb]]
      )
    }
  )
)

fwrite(
  block_variable_table,
  file.path(
    OUT,
    "block_variables_used.tsv"
  ),
  sep = "\t"
)

message(
  "\nVariables retained for block models:"
)

print(
  block_variable_table[
    ,
    .N,
    by = block
  ]
)


# ============================================================
# 10. Leave-one-block-out R2 decomposition
# ============================================================

fit_leave_one_block_out <- function(
    dt,
    ppc,
    block_list
) {

  all_variables <- unique(
    unlist(
      block_list,
      use.names = FALSE
    )
  )

  vars_needed <- c(
    ppc,
    all_variables
  )

  # ----------------------------------------------------------
  # SAME individuals for full and every reduced model
  # ----------------------------------------------------------

  dd <- dt[
    complete.cases(
      dt[
        ,
        ..vars_needed
      ]
    ),
    ..vars_needed
  ]

  if (
    nrow(dd) <
      1000
  ) {

    warning(
      ppc,
      ": only ",
      nrow(dd),
      " complete cases for joint block analysis."
    )

    return(NULL)
  }

  dd[
    ,
    Y :=
      as.numeric(
        scale(
          get(ppc)
        )
      )
  ]


  # ----------------------------------------------------------
  # Full model
  # ----------------------------------------------------------

  full_formula <- make_formula(
    "Y",
    all_variables,
    dd
  )

  full_fit <- lm(
    full_formula,
    data = dd
  )

  full_r2 <- summary(
    full_fit
  )$r.squared

  full_adj_r2 <- summary(
    full_fit
  )$adj.r.squared

  rss_full <- sum(
    resid(
      full_fit
    )^2
  )


  # ----------------------------------------------------------
  # Remove each block in turn
  # ----------------------------------------------------------

  out <- rbindlist(
    lapply(
      names(
        block_list
      ),
      function(bb) {

        block_vars <-
          block_list[[bb]]

        reduced_variables <-
          setdiff(
            all_variables,
            block_vars
          )

        reduced_formula <- make_formula(
          "Y",
          reduced_variables,
          dd
        )

        reduced_fit <- lm(
          reduced_formula,
          data = dd
        )

        reduced_r2 <- summary(
          reduced_fit
        )$r.squared

        reduced_adj_r2 <- summary(
          reduced_fit
        )$adj.r.squared

        rss_reduced <- sum(
          resid(
            reduced_fit
          )^2
        )

        a <- anova(
          reduced_fit,
          full_fit
        )

        data.table(
          PPC = ppc,
          block = bb,

          n =
            nrow(dd),

          n_block_variables =
            length(
              block_vars
            ),

          block_variables =
            paste(
              block_vars,
              collapse = ";"
            ),

          n_full_variables =
            length(
              all_variables
            ),

          full_r2 =
            full_r2,

          full_adj_r2 =
            full_adj_r2,

          reduced_r2 =
            reduced_r2,

          reduced_adj_r2 =
            reduced_adj_r2,

          # --------------------------------------------------
          # PRIMARY quantity
          # --------------------------------------------------

          incremental_r2 =
            full_r2 -
            reduced_r2,

          # Fraction of residual variance in the reduced model
          # uniquely explained when this block is restored.
          partial_r2 =
            (
              rss_reduced -
                rss_full
            ) /
              rss_reduced,

          F =
            a$F[2],

          p =
            a$`Pr(>F)`[2]
        )
      }
    )
  )

  out
}


message(
  "\nRunning six-block leave-one-block-out decomposition..."
)

block_results <- rbindlist(
  lapply(
    paste0(
      "PPC",
      1:N_PPCS
    ),
    function(ppc) {

      message(
        "Block decomposition: ",
        ppc
      )

      fit_leave_one_block_out(
        dt = d,
        ppc = ppc,
        block_list =
          usable_block_variables
      )
    }
  ),
  fill = TRUE
)

block_results[
  ,
  q_global :=
    p.adjust(
      p,
      method = "BH"
    )
]

block_results[
  ,
  q_within_PPC :=
    p.adjust(
      p,
      method = "BH"
    ),
  by = PPC
]

fwrite(
  block_results,
  file.path(
    OUT,
    "PPC1_PPC10_leave_one_block_out_R2.tsv"
  ),
  sep = "\t"
)


# ============================================================
# 11. Total measured variance explained
# ============================================================
#
# Useful companion to the unique contributions:
#
# The unique block increments need NOT sum to the full R2,
# because blocks can share explanatory information.
#
# ============================================================

total_r2 <- unique(
  block_results[
    ,
    .(
      PPC,
      n,
      full_r2,
      full_adj_r2
    )
  ]
)

fwrite(
  total_r2,
  file.path(
    OUT,
    "PPC1_PPC10_full_model_R2.tsv"
  ),
  sep = "\t"
)


# ============================================================
# 12. Figure 1:
# Individual-variable partial R2 heatmap
# ============================================================

MIN_PARTIAL_R2_PERCENT <- 0.01

plot_individual <- association_results[
  is.finite(partial_r2)
]

# Keep a covariate only if it explains at least X% of variance
# for at least one PPC.
plot_vars <- plot_individual[
  ,
  .(
    max_r2 =
      max(
        partial_r2,
        na.rm = TRUE
      )
  ),
  by = .(
    variable,
    block
  )
][
  max_r2 >= MIN_PARTIAL_R2_PERCENT
][
  order(
    block,
    -max_r2
  )
]

plot_individual <- plot_individual[
  variable %in%
    plot_vars$variable
]

plot_individual[
  ,
  variable :=
    factor(
      variable,
      levels =
        rev(
          plot_vars$variable
        )
    )
]

plot_individual[
  ,
  PPC :=
    factor(
      PPC,
      levels =
        paste0(
          "PPC",
          1:N_PPCS
        )
    )
]

p1 <- ggplot(
  plot_individual,
  aes(
    x = PPC,
    y = variable,
    fill =
      100 *
      partial_r2
  )
) +
  geom_tile(
    colour = "white",
    linewidth = 0.3
  ) +
  facet_grid(
    block ~ .,
    scales = "free_y",
    space = "free_y"
  ) +
  scale_fill_gradient(
    low = "white",
    high = "black"
  ) +
  labs(
    title =
      "Individual correlates of major proteomic axes",

    subtitle =
      paste0(
        "Variable-level partial R²; conventional variables are ",
        "conditioned on the other conventional covariates"
      ),

    x = NULL,
    y = NULL,

    fill =
      "Partial R² (%)"
  ) +
  theme_bw(
    base_size = 13
  ) +
  theme(
    plot.title =
      element_text(
        face = "bold"
      ),

    panel.grid =
      element_blank(),

    strip.text.y =
      element_text(
        angle = 0
      )
  )

ggsave(
  file.path(
    OUT,
    "PPC_individual_covariate_partial_R2_heatmap.pdf"
  ),
  p1,
  width = 11,
  height = 8
)


# ============================================================
# 13. Figure 2:
# UNIQUE block-level variance explained
# ============================================================

block_labels <- c(

  demographics_lifestyle =
    "Demographics / lifestyle",

  genetic_ancestry =
    "Genetic ancestry PCs",

  sampling_context =
    "Sampling / context",

  blood_cells =
    "Blood-cell traits",

  serum_biomarkers =
    "Serum biomarkers",

  prevalent_disease =
    "Prevalent disease"
)


plot_block <- copy(
  block_results
)

plot_block[
  ,
  block_label :=
    factor(
      block_labels[block],
      levels =
        unname(
          block_labels
        )
    )
]

plot_block[
  ,
  PPC :=
    factor(
      PPC,
      levels =
        paste0(
          "PPC",
          1:N_PPCS
        )
    )
]

p2 <- ggplot(
  plot_block,
  aes(
    x = PPC,
    y =
      100 *
      incremental_r2,
    fill =
      block_label
  )
) +
  geom_col(
    position =
      position_dodge(
        width = 0.84
      ),
    width = 0.78
  ) +
  labs(
    title =
      "Major proteomic axes reflect distinct sources of variation",

    subtitle =
      paste0(
        "Unique variance associated with each block: ",
        "R²(full model) − R²(full model without that block)"
      ),

    x =
      "Protein principal component",

    y =
      "Unique PPC variance explained (%)",

    fill =
      NULL
  ) +
  theme_bw(
    base_size = 14
  ) +
  theme(
    plot.title =
      element_text(
        face = "bold"
      ),

    legend.position =
      "top",

    panel.grid.minor =
      element_blank()
  )

ggsave(
  file.path(
    OUT,
    "PPC_leave_one_block_out_unique_R2.pdf"
  ),
  p2,
  width = 13,
  height = 6
)


# ============================================================
# 14. Figure 3:
# Total measured R2 versus sum of unique block R2
# ============================================================
#
# These are deliberately different quantities.
#
# full R2:
#   total PPC variance associated with all measured blocks.
#
# sum(unique increments):
#   portion unambiguously attributable to individual blocks.
#
# Their difference reflects shared / overlapping explanatory
# structure among blocks.
# ============================================================

shared_dt <- block_results[
  ,
  .(
    full_r2 =
      unique(
        full_r2
      ),

    sum_unique_r2 =
      sum(
        incremental_r2,
        na.rm = TRUE
      )
  ),
  by = PPC
]

shared_dt[
  ,
  shared_r2 :=
    pmax(
      0,
      full_r2 -
        sum_unique_r2
    )
]

shared_dt[
  ,
  unexplained_r2 :=
    pmax(
      0,
      1 -
        full_r2
    )
]

fwrite(
  shared_dt,
  file.path(
    OUT,
    "PPC_measured_unique_shared_unexplained_R2.tsv"
  ),
  sep = "\t"
)


shared_long <- melt(
  shared_dt[
    ,
    .(
      PPC,

      unique =
        sum_unique_r2,

      shared =
        shared_r2,

      unexplained =
        unexplained_r2
    )
  ],

  id.vars =
    "PPC",

  variable.name =
    "component",

  value.name =
    "r2"
)

shared_long[
  ,
  component :=
    factor(
      component,
      levels = c(
        "unique",
        "shared",
        "unexplained"
      ),
      labels = c(
        "Unique measured",
        "Shared measured",
        "Unexplained"
      )
    )
]

shared_long[
  ,
  PPC :=
    factor(
      PPC,
      levels =
        paste0(
          "PPC",
          1:N_PPCS
        )
    )
]

p3 <- ggplot(
  shared_long,
  aes(
    x = PPC,
    y =
      100 *
      r2,
    fill =
      component
  )
) +
  geom_col(
    width = 0.72
  ) +
  labs(
    title =
      "Much of each proteomic axis remains unexplained by measured covariates",

    subtitle =
      paste0(
        "Unique measured = sum of leave-one-block-out increments; ",
        "shared measured = remaining full-model R²"
      ),

    x =
      "Protein principal component",

    y =
      "PPC variance (%)",

    fill =
      NULL
  ) +
  theme_bw(
    base_size = 14
  ) +
  theme(
    plot.title =
      element_text(
        face = "bold"
      ),

    legend.position =
      "top",

    panel.grid.minor =
      element_blank()
  )

ggsave(
  file.path(
    OUT,
    "PPC_measured_shared_unexplained_variance.pdf"
  ),
  p3,
  width = 10,
  height = 5.5
)


# ============================================================
# 15. Figure 4:
# Signed effects for continuous individual covariates
# ============================================================

signed <- association_results[
  categorical == FALSE &
    is.finite(
      beta_std
    )
]

top_signed <- signed[
  ,
  .(
    max_abs_beta =
      max(
        abs(
          beta_std
        ),
        na.rm = TRUE
      )
  ),
  by = variable
][
  order(
    -max_abs_beta
  )
][
  1:min(
    .N,
    30
  ),
  variable
]

signed <- signed[
  variable %in%
    top_signed
]

signed[
  ,
  variable :=
    factor(
      variable,
      levels =
        rev(
          top_signed
        )
    )
]

signed[
  ,
  PPC :=
    factor(
      PPC,
      levels =
        paste0(
          "PPC",
          1:N_PPCS
        )
    )
]

p4 <- ggplot(
  signed,
  aes(
    x = PPC,
    y = variable,
    fill =
      beta_std
  )
) +
  geom_tile(
    colour = "white"
  ) +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0
  ) +
  labs(
    title =
      "Direction of continuous covariate associations differs across PPCs",

    subtitle =
      "Standardized individual-variable effects",

    x = NULL,
    y = NULL,

    fill =
      "Standardized β"
  ) +
  theme_bw(
    base_size = 13
  ) +
  theme(
    plot.title =
      element_text(
        face = "bold"
      ),

    panel.grid =
      element_blank()
  )

ggsave(
  file.path(
    OUT,
    "PPC_covariate_standardized_effect_heatmap.pdf"
  ),
  p4,
  width = 9,
  height = 9
)


# ============================================================
# 16. Compact console summaries
# ============================================================

cat(
  "\n============================================================\n",
  "Prevalent diseases included\n",
  "============================================================\n"
)

print(
  prevalence_dt
)


cat(
  "\n============================================================\n",
  "Largest unique BLOCK contributions\n",
  "============================================================\n"
)

print(
  block_results[
    order(
      -incremental_r2
    ),
    .(
      PPC,
      block,
      n,
      n_block_variables,
      full_r2,
      reduced_r2,
      incremental_r2,
      partial_r2,
      p,
      q_within_PPC
    )
  ]
)


cat(
  "\n============================================================\n",
  "Total measured / shared / unexplained PPC variance\n",
  "============================================================\n"
)

print(
  shared_dt[
    order(
      PPC
    )
  ]
)


cat(
  "\n============================================================\n",
  "Largest individual associations\n",
  "============================================================\n"
)

print(
  association_results[
    order(
      -partial_r2
    ),
    .(
      PPC,
      variable,
      block,
      n,
      beta_std,
      partial_r2,
      p,
      q_within_PPC
    )
  ][
    1:min(
      .N,
      50
    )
  ]
)


message(
  "\nOutputs written to: ",
  OUT
)

# ============================================================
# 17. Verify completion and compare with the previous results
# ============================================================

if (nrow(total_r2) != N_PPCS ||
    !setequal(total_r2$PPC, ppc_names) ||
    nrow(block_results) != N_PPCS * length(analysis_blocks) ||
    any(!is.finite(total_r2$full_r2))) {
  stop("The expected ten PPC / six-block results were not all produced.")
}

writeLines(as.character(Sys.time()), file.path(OUT, "COMPLETE"))
unlink(file.path(OUT, "INCOMPLETE"))
message("COMPLETE: corrected natural-PPC covariate architecture.")
