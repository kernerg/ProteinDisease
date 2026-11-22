#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

# ============================================================
# SETTINGS
# ============================================================

OUT <- file.path(Sys.getenv("PD_AUXILIARY_RESULTS_ROOT"), "backup/reml/GCTA/proteomic_localization_5fold_target_prevalent_only")

METHOD_ROOTS <- list(
  global_blup  = file.path(OUT, "global_blup"),
  global_enet  = file.path(OUT, "global_enet"),
  cluster_enet = file.path(OUT, "cluster_enet_average_absr0p100")
)

METHOD_LABELS <- c(
  global_blup  = "Global BLUP",
  global_enet  = "Global elastic net",
  cluster_enet = "Clustered elastic net"
)

METHOD_ORDER <- names(METHOD_ROOTS)

TOPK_OVERLAP <- c(10, 25, 50, 100, 250)

RESULT_DIR <- file.path(
  OUT,
  "three_method_across_diseases_comparison"
)

dir.create(
  RESULT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

# ============================================================
# HELPERS
# ============================================================

read_tsv <- function(f) {
  suppressWarnings(
    fread(
      f,
      showProgress = FALSE
    )
  )
}

numeric_first <- function(dt, column, default = NA_real_) {
  if (!column %in% names(dt))
    return(default)

  x <- suppressWarnings(as.numeric(dt[[column]][1]))

  if (!length(x) || !is.finite(x))
    return(default)

  x
}

calc_aulc <- function(K, L) {

  ok <- is.finite(K) &
    is.finite(L) &
    K > 0

  K <- K[ok]
  L <- L[ok]

  if (length(K) < 2)
    return(NA_real_)

  ord <- order(K)

  K <- K[ord]
  L <- L[ord]

  # Collapse any duplicated K values.
  z <- data.table(
    K = K,
    L = L
  )[
    ,
    .(L = mean(L)),
    by = K
  ][
    order(K)
  ]

  if (nrow(z) < 2)
    return(NA_real_)

  x <- log(z$K)

  area <- sum(
    diff(x) *
      (head(z$L, -1) + tail(z$L, -1)) / 2
  )

  area / diff(range(x))
}

topk_overlap <- function(r1, r2, k) {

  kk <- min(
    k,
    length(r1),
    length(r2)
  )

  if (kk == 0)
    return(NA_real_)

  length(
    intersect(
      head(r1, kk),
      head(r2, kk)
    )
  ) / kk
}

sign_test_p <- function(n_better, n_worse) {

  n <- n_better + n_worse

  if (n == 0)
    return(NA_real_)

  binom.test(
    x = n_better,
    n = n,
    p = 0.5,
    alternative = "two.sided"
  )$p.value
}

# ============================================================
# DISCOVER DISEASES
# ============================================================

discover_codes <- function(root) {

  if (!dir.exists(root))
    stop("Missing method directory: ", root)

  x <- list.dirs(
    root,
    recursive = FALSE,
    full.names = FALSE
  )

  x[grepl("^[A-Z][0-9][0-9]$", x)]
}

codes_by_method <- lapply(
  METHOD_ROOTS,
  discover_codes
)

all_codes <- sort(
  unique(
    unlist(
      codes_by_method,
      use.names = FALSE
    )
  )
)

availability <- rbindlist(
  lapply(
    all_codes,
    function(code) {

      rbindlist(
        lapply(
          METHOD_ORDER,
          function(method) {

            path <- file.path(
              METHOD_ROOTS[[method]],
              code
            )

            data.table(
              code = code,
              method = method,
              directory_exists =
                dir.exists(path),

              summary_exists =
                file.exists(
                  file.path(
                    path,
                    "localization_summary.tsv"
                  )
                ),

              curve_exists =
                file.exists(
                  file.path(
                    path,
                    "localization_curve.tsv"
                  )
                )
            )
          }
        )
      )
    }
  )
)

availability[
  ,
  complete :=
    directory_exists &
    summary_exists &
    curve_exists
]

complete_codes <- availability[
  ,
  .(all_methods_complete = all(complete)),
  by = code
][
  all_methods_complete == TRUE,
  code
]

complete_codes <- sort(
  complete_codes
)

cat("\n")
cat("==================================================\n")
cat("DISEASE AVAILABILITY\n")
cat("==================================================\n")
cat("Any method available:       ", length(all_codes), "\n")
cat("All three methods complete: ", length(complete_codes), "\n")

if (!length(complete_codes))
  stop("No diseases have complete results for all three methods.")

fwrite(
  availability,
  file.path(
    RESULT_DIR,
    "three_method_disease_availability.tsv"
  ),
  sep = "\t"
)

fwrite(
  data.table(code = complete_codes),
  file.path(
    RESULT_DIR,
    "three_method_complete_diseases.tsv"
  ),
  sep = "\t"
)

# ============================================================
# READ LOCALIZATION SUMMARIES + CURVES
# ============================================================

metric_list <- list()
curve_list <- list()

for (code in complete_codes) {

  for (method in METHOD_ORDER) {

    path <- file.path(
      METHOD_ROOTS[[method]],
      code
    )

    # --------------------------------------------------------
    # Summary
    # --------------------------------------------------------

    sf <- file.path(
      path,
      "localization_summary.tsv"
    )

    s <- read_tsv(sf)

    required_summary <- c(
      "P25",
      "P50",
      "P75",
      "P90"
    )

    missing_summary <- setdiff(
      required_summary,
      names(s)
    )

    if (length(missing_summary)) {
      stop(
        "Missing required columns in ",
        sf,
        ": ",
        paste(
          missing_summary,
          collapse = ", "
        )
      )
    }

    metric_list[[length(metric_list) + 1]] <-
      data.table(
        code = code,
        method = method,

        P_total =
          numeric_first(
            s,
            "P_total"
          ),

        P25 =
          numeric_first(
            s,
            "P25"
          ),

        P50 =
          numeric_first(
            s,
            "P50"
          ),

        P75 =
          numeric_first(
            s,
            "P75"
          ),

        P90 =
          numeric_first(
            s,
            "P90"
          ),

        P25_low =
          numeric_first(
            s,
            "P25_bootstrap_low"
          ),

        P25_high =
          numeric_first(
            s,
            "P25_bootstrap_high"
          ),

        P50_low =
          numeric_first(
            s,
            "P50_bootstrap_low"
          ),

        P50_high =
          numeric_first(
            s,
            "P50_bootstrap_high"
          ),

        P75_low =
          numeric_first(
            s,
            "P75_bootstrap_low"
          ),

        P75_high =
          numeric_first(
            s,
            "P75_bootstrap_high"
          ),

        P90_low =
          numeric_first(
            s,
            "P90_bootstrap_low"
          ),

        P90_high =
          numeric_first(
            s,
            "P90_bootstrap_high"
          ),

        alpha_mean =
          numeric_first(
            s,
            "alpha_global_mean"
          ),

        alpha_median =
          numeric_first(
            s,
            "alpha_global_median"
          ),

        ridge_unscaled_mean =
          numeric_first(
            s,
            "ridge_unscaled_mean"
          )
      )

    # --------------------------------------------------------
    # Localization curve
    # --------------------------------------------------------

    cf <- file.path(
      path,
      "localization_curve.tsv"
    )

    d <- read_tsv(cf)

    required_curve <- c(
      "K",
      "isotonic_ratio"
    )

    missing_curve <- setdiff(
      required_curve,
      names(d)
    )

    if (length(missing_curve)) {
      stop(
        "Missing required columns in ",
        cf,
        ": ",
        paste(
          missing_curve,
          collapse = ", "
        )
      )
    }

    d <- d[
      ,
      .(
        K = suppressWarnings(
          as.numeric(K)
        ),
        localization =
          suppressWarnings(
            as.numeric(
              isotonic_ratio
            )
          )
      )
    ]

    d <- d[
      is.finite(K) &
      K > 0 &
      is.finite(localization)
    ]

    d <- d[
      ,
      .(
        localization =
          mean(localization)
      ),
      by = K
    ]

    d[
      ,
      `:=`(
        code = code,
        method = method
      )
    ]

    curve_list[[length(curve_list) + 1]] <- d
  }
}

metrics <- rbindlist(
  metric_list,
  fill = TRUE
)

curves <- rbindlist(
  curve_list,
  fill = TRUE
)

# ============================================================
# CALCULATE AULC
# ============================================================

aulc <- curves[
  ,
  .(
    AULC = calc_aulc(
      K,
      localization
    )
  ),
  by = .(
    code,
    method
  )
]

metrics <- merge(
  metrics,
  aulc,
  by = c(
    "code",
    "method"
  ),
  all.x = TRUE
)

metrics[
  ,
  method_label :=
    METHOD_LABELS[method]
]

metrics[
  ,
  method_label :=
    factor(
      method_label,
      levels =
        METHOD_LABELS[
          METHOD_ORDER
        ]
    )
]

fwrite(
  metrics,
  file.path(
    RESULT_DIR,
    "three_method_localization_metrics_by_disease.tsv"
  ),
  sep = "\t"
)

# ============================================================
# CROSS-DISEASE METHOD SUMMARY
# ============================================================

method_summary <- metrics[
  ,
  .(
    n_diseases = .N,

    P25_mean =
      mean(P25, na.rm = TRUE),

    P25_median =
      median(P25, na.rm = TRUE),

    P50_mean =
      mean(P50, na.rm = TRUE),

    P50_median =
      median(P50, na.rm = TRUE),

    P75_mean =
      mean(P75, na.rm = TRUE),

    P75_median =
      median(P75, na.rm = TRUE),

    P90_mean =
      mean(P90, na.rm = TRUE),

    P90_median =
      median(P90, na.rm = TRUE),

    AULC_mean =
      mean(AULC, na.rm = TRUE),

    AULC_median =
      median(AULC, na.rm = TRUE),

    alpha_mean_across_diseases =
      mean(
        alpha_mean,
        na.rm = TRUE
      ),

    alpha_median_across_diseases =
      median(
        alpha_median,
        na.rm = TRUE
      )
  ),
  by = method
]

# Avoid NaN for BLUP alpha fields.
for (cc in c(
  "alpha_mean_across_diseases",
  "alpha_median_across_diseases"
)) {
  set(
    method_summary,
    which(
      !is.finite(
        method_summary[[cc]]
      )
    ),
    cc,
    NA_real_
  )
}

fwrite(
  method_summary,
  file.path(
    RESULT_DIR,
    "three_method_localization_method_summary.tsv"
  ),
  sep = "\t"
)

# ============================================================
# PAIRWISE DISEASE-LEVEL COMPARISONS
# ============================================================

method_pairs <- list(
  c(
    "global_blup",
    "global_enet"
  ),
  c(
    "global_blup",
    "cluster_enet"
  ),
  c(
    "global_enet",
    "cluster_enet"
  )
)

pairwise_list <- list()
pairwise_summary_list <- list()

for (pair in method_pairs) {

  m1 <- pair[1]
  m2 <- pair[2]

  a <- copy(
    metrics[
      method == m1
    ]
  )

  b <- copy(
    metrics[
      method == m2
    ]
  )

  keep_cols <- c(
    "code",
    "P25",
    "P50",
    "P75",
    "P90",
    "AULC"
  )

  a <- a[
    ,
    ..keep_cols
  ]

  b <- b[
    ,
    ..keep_cols
  ]

  setnames(
    a,
    setdiff(
      names(a),
      "code"
    ),
    paste0(
      setdiff(
        names(a),
        "code"
      ),
      "_1"
    )
  )

  setnames(
    b,
    setdiff(
      names(b),
      "code"
    ),
    paste0(
      setdiff(
        names(b),
        "code"
      ),
      "_2"
    )
  )

  z <- merge(
    a,
    b,
    by = "code"
  )

  z[
    ,
    `:=`(
      method1 = m1,
      method2 = m2,

      P25_diff =
        P25_2 - P25_1,

      P50_diff =
        P50_2 - P50_1,

      P75_diff =
        P75_2 - P75_1,

      P90_diff =
        P90_2 - P90_1,

      P50_ratio_2_over_1 =
        fifelse(
          P50_1 > 0,
          P50_2 / P50_1,
          NA_real_
        ),

      AULC_diff_1_minus_2 =
        AULC_1 - AULC_2
    )
  ]

  pairwise_list[[length(pairwise_list) + 1]] <- z

  # ----------------------------------------------------------
  # Primary benchmarking:
  # lower P50 is better;
  # higher AULC is better.
  # ----------------------------------------------------------

  p50_better <-
    sum(
      z$P50_1 < z$P50_2,
      na.rm = TRUE
    )

  p50_tie <-
    sum(
      z$P50_1 == z$P50_2,
      na.rm = TRUE
    )

  p50_worse <-
    sum(
      z$P50_1 > z$P50_2,
      na.rm = TRUE
    )

  aulc_tol <- 1e-10

  aulc_better <-
    sum(
      z$AULC_1 >
        z$AULC_2 + aulc_tol,
      na.rm = TRUE
    )

  aulc_tie <-
    sum(
      abs(
        z$AULC_1 -
        z$AULC_2
      ) <= aulc_tol,
      na.rm = TRUE
    )

  aulc_worse <-
    sum(
      z$AULC_1 <
        z$AULC_2 - aulc_tol,
      na.rm = TRUE
    )

  pairwise_summary_list[[length(pairwise_summary_list) + 1]] <- data.table(
    method1 = m1,
    method2 = m2,
    n_diseases = nrow(z),

    P50_method1_mean =
      mean(
        z$P50_1,
        na.rm = TRUE
      ),

    P50_method2_mean =
      mean(
        z$P50_2,
        na.rm = TRUE
      ),

    P50_method1_median =
      median(
        z$P50_1,
        na.rm = TRUE
      ),

    P50_method2_median =
      median(
        z$P50_2,
        na.rm = TRUE
      ),

    P50_median_ratio_method2_over_method1 =
      median(
        z$P50_ratio_2_over_1,
        na.rm = TRUE
      ),

    P50_method1_better =
      p50_better,

    P50_tie =
      p50_tie,

    P50_method1_worse =
      p50_worse,

    P50_fraction_method1_better_nonties =
      if (
        p50_better +
        p50_worse > 0
      )
        p50_better /
          (
            p50_better +
            p50_worse
          )
      else
        NA_real_,

    P50_sign_test_p =
      sign_test_p(
        p50_better,
        p50_worse
      ),

    AULC_method1_mean =
      mean(
        z$AULC_1,
        na.rm = TRUE
      ),

    AULC_method2_mean =
      mean(
        z$AULC_2,
        na.rm = TRUE
      ),

    AULC_mean_difference_method1_minus_method2 =
      mean(
        z$AULC_diff_1_minus_2,
        na.rm = TRUE
      ),

    AULC_method1_better =
      aulc_better,

    AULC_tie =
      aulc_tie,

    AULC_method1_worse =
      aulc_worse,

    AULC_fraction_method1_better_nonties =
      if (
        aulc_better +
        aulc_worse > 0
      )
        aulc_better /
          (
            aulc_better +
            aulc_worse
          )
      else
        NA_real_,

    AULC_sign_test_p =
      sign_test_p(
        aulc_better,
        aulc_worse
      )
  )
}

pairwise_metrics <- rbindlist(
  pairwise_list,
  fill = TRUE
)

pairwise_summary <- rbindlist(
  pairwise_summary_list,
  fill = TRUE
)

fwrite(
  pairwise_metrics,
  file.path(
    RESULT_DIR,
    "three_method_pairwise_metrics_by_disease.tsv"
  ),
  sep = "\t"
)

fwrite(
  pairwise_summary,
  file.path(
    RESULT_DIR,
    "three_method_pairwise_summary.tsv"
  ),
  sep = "\t"
)

# ============================================================
# READ PROTEIN RANKINGS ACROSS DISEASES
# ============================================================

ranking_list <- list()
alpha_list <- list()

for (code in complete_codes) {

  for (method in METHOD_ORDER) {

    path <- file.path(
      METHOD_ROOTS[[method]],
      code
    )

    for (fold in 1:5) {

      f <- file.path(
        path,
        paste0(
          "protein_ranking_fold",
          fold,
          ".tsv"
        )
      )

      if (!file.exists(f))
        next

      dt <- read_tsv(f)

      required_rank <- c(
        "protein",
        "abs_beta_0to10"
      )

      if (!all(
        required_rank %in%
          names(dt)
      )) {
        stop(
          "Unexpected ranking columns in ",
          f
        )
      }

      ranking_list[[length(ranking_list) + 1]] <- data.table(
        code = code,
        method = method,
        fold = fold,
        protein =
          as.character(
            dt$protein
          ),
        score =
          suppressWarnings(
            as.numeric(
              dt$abs_beta_0to10
            )
          )
      )

      # alpha_global is repeated across proteins within a fold.
      if (
        method != "global_blup" &&
        "alpha_global" %in%
          names(dt)
      ) {

        aa <- unique(
          suppressWarnings(
            as.numeric(
              dt$alpha_global
            )
          )
        )

        aa <- aa[
          is.finite(aa)
        ]

        if (length(aa) > 1) {
          stop(
            "Multiple alpha_global values in ",
            f
          )
        }

        if (length(aa) == 1) {

          alpha_list[[length(alpha_list) + 1]] <- data.table(
            code = code,
            method = method,
            fold = fold,
            alpha = aa
          )
        }
      }
    }
  }
}

if (length(ranking_list)) {

  rankings <- rbindlist(
    ranking_list,
    fill = TRUE
  )

  # ==========================================================
  # RANKING CONCORDANCE
  # ==========================================================

rank_results <- list()

for (code_i in complete_codes) {

  for (pair in method_pairs) {

    m1 <- pair[1]
    m2 <- pair[2]

    for (ff in 1:5) {

      a <- rankings[
        code == code_i &
        method == m1 &
        fold == ff
      ]

      b <- rankings[
        code == code_i &
        method == m2 &
        fold == ff
      ]

      if (!nrow(a) || !nrow(b))
        next

      a <- a[
        ,
        .(
          score1 = if (any(is.finite(score))) {
            max(score[is.finite(score)])
          } else {
            NA_real_
          }
        ),
        by = protein
      ]

      b <- b[
        ,
        .(
          score2 = if (any(is.finite(score))) {
            max(score[is.finite(score)])
          } else {
            NA_real_
          }
        ),
        by = protein
      ]

      z <- merge(
        a,
        b,
        by = "protein"
      )

      z <- z[
        is.finite(score1) &
        is.finite(score2)
      ]

      if (nrow(z) < 2)
        next

      rho <- cor(
        z$score1,
        z$score2,
        method = "spearman"
      )

      r1 <- z[
        order(-score1),
        protein
      ]

      r2 <- z[
        order(-score2),
        protein
      ]

      tmp <- data.table(
        code = code_i,
        method1 = m1,
        method2 = m2,
        fold = ff,
        n_common = nrow(z),
        spearman = rho
      )

      for (k in TOPK_OVERLAP) {

        tmp[[
          paste0(
            "overlap_top",
            k
          )
        ]] <- topk_overlap(
          r1,
          r2,
          k
        )
      }

      rank_results[[length(rank_results) + 1]] <- tmp
    }
  }
}

  if (length(rank_results)) {

    rank_by_fold <- rbindlist(
      rank_results,
      fill = TRUE
    )

    rank_summary <- rank_by_fold[
      ,
      c(
        list(
          n_diseases =
            uniqueN(code),

          n_disease_folds =
            .N,

          spearman_mean =
            mean(
              spearman,
              na.rm = TRUE
            ),

          spearman_sd =
            sd(
              spearman,
              na.rm = TRUE
            )
        ),
        lapply(
          paste0(
            "overlap_top",
            TOPK_OVERLAP
          ),
          function(v)
            mean(
              get(v),
              na.rm = TRUE
            )
        )
      ),
      by = .(
        method1,
        method2
      )
    ]

    overlap_names <- paste0(
      "overlap_top",
      TOPK_OVERLAP
    )

    setnames(
      rank_summary,
      paste0(
        "V",
        seq_along(
          overlap_names
        )
      ),
      overlap_names,
      skip_absent = TRUE
    )

    fwrite(
      rank_by_fold,
      file.path(
        RESULT_DIR,
        "three_method_rank_comparison_by_disease_fold.tsv"
      ),
      sep = "\t"
    )

    fwrite(
      rank_summary,
      file.path(
        RESULT_DIR,
        "three_method_rank_comparison_summary.tsv"
      ),
      sep = "\t"
    )
  }
}

# ============================================================
# SELECTED ALPHA SUMMARY
# ============================================================

if (length(alpha_list)) {

  alpha_selected <- rbindlist(
    alpha_list,
    fill = TRUE
  )

  alpha_summary <- alpha_selected[
    ,
    .(
      n_diseases =
        uniqueN(code),

      n_disease_folds =
        .N,

      alpha_mean =
        mean(alpha),

      alpha_median =
        median(alpha),

      n_alpha_zero =
        sum(
          abs(alpha) <
            1e-12
        ),

      fraction_alpha_zero =
        mean(
          abs(alpha) <
            1e-12
        ),

      fraction_alpha_gt_zero =
        mean(
          alpha >
            1e-12
        )
    ),
    by = method
  ]

  fwrite(
    alpha_selected,
    file.path(
      RESULT_DIR,
      "enet_selected_alpha_by_disease_fold.tsv"
    ),
    sep = "\t"
  )

  fwrite(
    alpha_summary,
    file.path(
      RESULT_DIR,
      "enet_selected_alpha_summary.tsv"
    ),
    sep = "\t"
  )
}

# ============================================================
# ACROSS-DISEASE MEAN LOCALIZATION CURVES
# ============================================================

curve_summary <- curves[
  ,
  .(
    n_diseases =
      uniqueN(code),

    mean_localization =
      mean(
        localization,
        na.rm = TRUE
      ),

    sd_localization =
      sd(
        localization,
        na.rm = TRUE
      ),

    se_localization =
      sd(
        localization,
        na.rm = TRUE
      ) /
      sqrt(
        sum(
          is.finite(
            localization
          )
        )
      )
  ),
  by = .(
    method,
    K
  )
]

curve_summary[
  ,
  `:=`(
    lo =
      pmax(
        0,
        mean_localization -
          1.96 *
          se_localization
      ),

    hi =
      pmin(
        1,
        mean_localization +
          1.96 *
          se_localization
      ),

    method_label =
      METHOD_LABELS[method]
  )
]

curve_summary[
  ,
  method_label :=
    factor(
      method_label,
      levels =
        METHOD_LABELS[
          METHOD_ORDER
        ]
    )
]

fwrite(
  curve_summary,
  file.path(
    RESULT_DIR,
    "three_method_mean_localization_curves.tsv"
  ),
  sep = "\t"
)

# ============================================================
# FIGURE DATA: BLUP VERSUS EACH ALTERNATIVE
# ============================================================

blup <- metrics[
  method == "global_blup",
  .(
    code,
    P50_blup = P50,
    AULC_blup = AULC
  )
]

comparison_plot_list <- list()

for (
  comp in c(
    "global_enet",
    "cluster_enet"
  )
) {

  z <- merge(
    blup,
    metrics[
      method == comp,
      .(
        code,
        P50_other = P50,
        AULC_other = AULC
      )
    ],
    by = "code"
  )

  z[
    ,
    comparator :=
      METHOD_LABELS[comp]
  ]

  comparison_plot_list[[length(comparison_plot_list) + 1]] <- z
}

comparison_plot <- rbindlist(
  comparison_plot_list
)

comparison_plot[
  ,
  comparator :=
    factor(
      comparator,
      levels = c(
        METHOD_LABELS[
          "global_enet"
        ],
        METHOD_LABELS[
          "cluster_enet"
        ]
      )
    )
]

# ============================================================
# PANEL A: MEAN LOCALIZATION CURVES
# ============================================================

pA <- ggplot(
  curve_summary,
  aes(
    x = K,
    y = mean_localization,
    group = method_label,
    linetype = method_label
  )
) +
  geom_ribbon(
    aes(
      ymin = lo,
      ymax = hi,
      group = method_label
    ),
    alpha = 0.12,
    linewidth = 0
  ) +
  geom_line(
    linewidth = 0.9
  ) +
  scale_x_log10(
    breaks = c(
      5,
      10,
      20,
      50,
      100,
      250,
      500,
      1000,
      2000
    )
  ) +
  scale_y_continuous(
    limits = c(
      0,
      1
    ),
    breaks = seq(
      0,
      1,
      0.25
    )
  ) +
  labs(
    x = "Number of prioritized proteins",
    y = "Mean fraction of full-proteome\ncomponent recovered",
    linetype = NULL
  ) +
  theme_classic(
    base_size = 10
  ) +
  theme(
    legend.position = "top"
  )

# ============================================================
# PANEL B: P50 COMPARISON
# ============================================================

pB <- ggplot(
  comparison_plot,
  aes(
    x = P50_blup,
    y = P50_other
  )
) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = 2
  ) +
  geom_point(
    alpha = 0.7,
    size = 1.6
  ) +
  facet_wrap(
    ~ comparator
  ) +
  scale_x_log10() +
  scale_y_log10() +
  coord_equal() +
  labs(
    x = expression(
      P[50] ~ "(Global BLUP)"
    ),
    y = expression(
      P[50] ~ "(Alternative method)"
    )
  ) +
  theme_classic(
    base_size = 10
  )

# Above the diagonal means the alternative requires more proteins,
# i.e. BLUP is more localized.

# ============================================================
# PANEL C: AULC COMPARISON
# ============================================================

pC <- ggplot(
  comparison_plot,
  aes(
    x = AULC_blup,
    y = AULC_other
  )
) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = 2
  ) +
  geom_point(
    alpha = 0.7,
    size = 1.6
  ) +
  facet_wrap(
    ~ comparator
  ) +
  coord_equal() +
  labs(
    x = "AULC (Global BLUP)",
    y = "AULC (Alternative method)"
  ) +
  theme_classic(
    base_size = 10
  )

# Below the diagonal means BLUP has higher AULC.

# ============================================================
# PANEL D: ELASTIC-NET ALPHA
# ============================================================

if (length(alpha_list)) {

  alpha_selected <- rbindlist(
    alpha_list,
    fill = TRUE
  )

  alpha_plot <- alpha_selected[
    ,
    .N,
    by = .(
      method,
      alpha
    )
  ][
    ,
    fraction :=
      N /
      sum(N),
    by = method
  ]

  alpha_plot[
    ,
    method_label :=
      METHOD_LABELS[method]
  ]

  alpha_plot[
    ,
    alpha_factor :=
      factor(
        alpha,
        levels =
          sort(
            unique(
              alpha_plot$alpha
            )
          )
      )
  ]

  pD <- ggplot(
    alpha_plot,
    aes(
      x = alpha_factor,
      y = fraction,
      fill = method_label
    )
  ) +
    geom_col(
      position = "dodge"
    ) +
    labs(
      x = expression(
        "Selected elastic-net " * alpha
      ),
      y = "Fraction of disease-fold fits",
      fill = NULL
    ) +
    theme_classic(
      base_size = 10
    ) +
    theme(
      legend.position = "top"
    )

} else {

  pD <- ggplot() +
    annotate(
      "text",
      x = 0,
      y = 0,
      label =
        "Selected alpha unavailable"
    ) +
    theme_void()
}

# ============================================================
# COMBINE EXTENDED DATA FIGURE
# ============================================================

FIG <- (
  pA + pB
) / (
  pC + pD
) +
  plot_annotation(
    tag_levels = "a"
  )

ggsave(
  filename = file.path(
    RESULT_DIR,
    "ExtendedData_localization_method_comparison.pdf"
  ),
  plot = FIG,
  width = 11.5,
  height = 8.5,
  units = "in",
  device = cairo_pdf
)

ggsave(
  filename = file.path(
    RESULT_DIR,
    "ExtendedData_localization_method_comparison.png"
  ),
  plot = FIG,
  width = 11.5,
  height = 8.5,
  units = "in",
  dpi = 300
)

# ============================================================
# PRINT KEY RESULTS
# ============================================================

cat("\n")
cat("==================================================\n")
cat("METHOD SUMMARY\n")
cat("==================================================\n")

print(
  method_summary
)

cat("\n")
cat("==================================================\n")
cat("PAIRWISE SUMMARY\n")
cat("==================================================\n")

print(
  pairwise_summary
)

if (exists("alpha_summary")) {

  cat("\n")
  cat("==================================================\n")
  cat("ELASTIC-NET ALPHA SUMMARY\n")
  cat("==================================================\n")

  print(
    alpha_summary
  )
}

if (exists("rank_summary")) {

  cat("\n")
  cat("==================================================\n")
  cat("RANKING CONCORDANCE SUMMARY\n")
  cat("==================================================\n")

  print(
    rank_summary
  )
}

cat("\n")
cat("Outputs written to:\n")
cat(RESULT_DIR, "\n")
cat("\nDone.\n")