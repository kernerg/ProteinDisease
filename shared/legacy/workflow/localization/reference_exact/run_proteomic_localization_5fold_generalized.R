#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(optparse)
})

# ============================================================
# GENERALIZED 5-FOLD PROTEOMIC LOCALIZATION
# ============================================================
#
# Proteomic localization:
#   number of empirically prioritized measured proteins sufficient
#   to recapitulate a specified fraction of the prospective
#   protein-associated disease component captured by the full proteome.
#
# For each of five folds:
#   - rank proteins in the other 80% using one of three primary methods:
#       global_blup: original full-proteome trivariate BLUP ranking;
#       global_enet: full-proteome elastic net with REML-fixed L2 shrinkage
#                    and only alpha (additional sparsity) selected by inner CV;
#       cluster_enet: the exact same globally selected alpha and REML-fixed
#                     L2 shrinkage, but coefficients are fit jointly only
#                     within phenotype-independent average-linkage clusters.
#
#     A legacy cluster_reml mode is retained for reproducibility only.
#   - estimate Vp_0to10 for top-K proteins in the held-out 20%.
#
# Each held-out 20% fold is also fit with the FULL proteome. These five
# full-proteome fits diagnose the REML scale at the smaller evaluation
# sample size. Their mean observed-scale Vp_0to10 is used as a stable
# small-sample calibration denominator for all held-out top-K estimates.
#
# The original full-sample trivariate Vp_0to10 is retained as the
# manuscript-scale reference and is used to quantify the calibration
# factor, but it is NOT the denominator used to define P50.
#
# The five held-out ratios at each K are summarized by their mean and
# fold-to-fold SE. The final localization curve is a weighted increasing
# isotonic fit with weights 1/SE^2 and structural anchors:
#
#   L(0) = 0
#   L(P) = 1
#
# Raw fold estimates are retained unchanged, including values <0 or >1.
# Only the latent monotonic localization curve is constrained to [0,1].
#
# P25/P50/P75/P90 are obtained from that weighted monotonic curve.
# Fold bootstrap intervals quantify cross-fit uncertainty in these
# crossing points without rerunning REML.
# ============================================================

BASE <- file.path(Sys.getenv("PD_AUXILIARY_RESULTS_ROOT"), "backup/reml/GCTA")
UKB  <- Sys.getenv("PD_UKB_ROOT")

opt <- parse_args(
  OptionParser(
    option_list = list(

      make_option(
        "--code",
        type = "character",
        default = "E11"
      ),

      make_option(
        "--ranking_method",
        type = "character",
        default = "global_blup",
        help = "Protein prioritization: global_blup, global_enet, or cluster_enet (cluster_reml retained as legacy)."
      ),

      make_option(
        "--prepare_clusters",
        action = "store_true",
        default = FALSE,
        help = "Build phenotype-independent protein clusters and exit (unless --prepare_cache is also supplied)."
      ),

      make_option(
        "--cluster_linkage",
        type = "character",
        default = "average",
        help = "Hierarchical clustering linkage on distance 1-|r|: average or complete [default %default]."
      ),

      make_option(
        "--cluster_corr_threshold",
        type = "double",
        default = 0.1,
        help = "Similarity cut for clustering; dendrogram is cut at height 1-threshold [default %default]."
      ),

      make_option(
        "--cluster_corr_thresholds",
        type = "character",
        default = "",
        help = "Optional comma-separated thresholds to generate together with --prepare_clusters, e.g. 0.2,0.5,0.7. Overrides --cluster_corr_threshold for preparation only."
      ),

      make_option(
        "--cluster_file",
        type = "character",
        default = "",
        help = "Optional reusable protein-cluster TSV. If empty, use the threshold-specific cluster file under out_root/_common_cluster_cache."
      ),

      make_option(
        "--cluster_max_n",
        type = "integer",
        default = 0L,
        help = "Maximum reference participants used to estimate protein correlations; 0 uses the full common cohort."
      ),

      make_option(
        "--cluster_seed",
        type = "integer",
        default = 20260910L,
        help = "Seed used only when cluster_max_n requests a deterministic reference subsample."
      ),

      make_option(
        "--cluster_rank_metric",
        type = "character",
        default = "h2_obs",
        help = "Cluster ranking metric: h2_obs or Vp_obs [default %default]."
      ),

      make_option(
        "--enet_alpha_grid",
        type = "character",
        default = "0,0.025,0.05,0.1,0.2,0.35,0.5,0.7,0.9",
        help = "Global alpha grid. Lambda is NOT tuned: the REML-derived L2 component is fixed while alpha adds sparsity [default %default]."
      ),

      make_option(
        "--enet_inner_folds",
        type = "integer",
        default = 5L,
        help = "Number of inner CV folds used to select the single global alpha within each outer training fold [default %default]."
      ),

      make_option(
        "--enet_seed",
        type = "integer",
        default = 20260910L,
        help = "Base seed for deterministic inner CV alpha selection [default %default]."
      ),

      make_option(
        "--enet_thresh",
        type = "double",
        default = 1e-8,
        help = "glmnet coordinate-descent convergence threshold [default %default]."
      ),

      make_option(
        "--enet_maxit",
        type = "integer",
        default = 100000L,
        help = "glmnet maximum coordinate-descent iterations [default %default]."
      ),

      make_option(
        "--prepare_cache",
        action = "store_true",
        default = FALSE,
        help = "Build the five phenotype-independent 80% training spectral caches and exit."
      ),

      make_option(
        "--cache_file",
        type = "character",
        default = file.path(
          BASE,
          "temporal_cumulative_lowrank_common",
          "common_protein_spectral_cache.rds"
        )
      ),

      make_option(
        "--phenotype_functions_file",
        type = "character",
        default = file.path(
          UKB,
          "scripts/GCTA_pipeline_temporal",
          "01_define_temporal_cumulative_traits.R"
        )
      ),

      make_option(
        "--phecodex_map",
        type = "character",
        default = file.path(
          UKB,
          "code_data",
          "phecodeX_unrolled_ICD_WHO.csv"
        )
      ),

      make_option(
        "--first_occurrence_rds",
        type = "character",
        default = file.path(
          UKB,
          "ukb_projects_data",
          "ukb31063.first_occurrence.rds"
        )
      ),

      make_option(
        "--sample_table",
        type = "character",
        default = ""
      ),

      make_option(
        "--out_root",
        type = "character",
        default = file.path(
          BASE,
          "proteomic_localization_5fold_generalized"
        )
      ),

      make_option(
        "--K_values",
        type = "character",
        default = "5,10,20,30,50,75,100,150,200,300,400,500,750,1000,1500,2000,2500"
      ),

      make_option(
        "--n_folds",
        type = "integer",
        default = 5L
      ),

      make_option(
        "--fold_seed",
        type = "integer",
        default = 20260817L
      ),

      make_option(
        "--bootstrap_reps",
        type = "integer",
        default = 1000L
      ),

      make_option(
        "--maxit",
        type = "integer",
        default = 700L
      ),

      make_option(
        "--overwrite",
        action = "store_true",
        default = FALSE
      )
    )
  )
)


RANKING_METHODS <- c("global_blup", "global_enet", "cluster_enet", "cluster_reml")
CLUSTER_RANK_METRICS <- c("h2_obs", "Vp_obs")
CLUSTER_LINKAGES <- c("average", "complete")

if (!(opt$ranking_method %in% RANKING_METHODS)) {
  stop("--ranking_method must be one of: ", paste(RANKING_METHODS, collapse = ", "), call. = FALSE)
}

if (!(opt$cluster_rank_metric %in% CLUSTER_RANK_METRICS)) {
  stop("--cluster_rank_metric must be one of: ", paste(CLUSTER_RANK_METRICS, collapse = ", "), call. = FALSE)
}

if (!(opt$cluster_linkage %in% CLUSTER_LINKAGES)) {
  stop("--cluster_linkage must be one of: ", paste(CLUSTER_LINKAGES, collapse = ", "), call. = FALSE)
}

if (!is.finite(opt$cluster_corr_threshold) || opt$cluster_corr_threshold <= 0 || opt$cluster_corr_threshold > 1) {
  stop("--cluster_corr_threshold must lie in (0,1].", call. = FALSE)
}

ENET_ALPHA_GRID <- suppressWarnings(as.numeric(trimws(strsplit(opt$enet_alpha_grid, ",", fixed = TRUE)[[1]])))
if (!length(ENET_ALPHA_GRID) || any(!is.finite(ENET_ALPHA_GRID)) || any(ENET_ALPHA_GRID < 0 | ENET_ALPHA_GRID >= 1)) {
  stop("--enet_alpha_grid must contain finite values in [0,1).", call. = FALSE)
}
ENET_ALPHA_GRID <- sort(unique(ENET_ALPHA_GRID))
if (!is.finite(opt$enet_inner_folds) || opt$enet_inner_folds < 2L) {
  stop("--enet_inner_folds must be >= 2.", call. = FALSE)
}

ranking_run_tag <- function(method, linkage, threshold, metric) {
  if (method == "global_blup") return("global_blup")
  if (method == "global_enet") return("global_enet")
  tag <- gsub("\\.", "p", formatC(threshold, format = "f", digits = 3))
  if (method == "cluster_enet") return(paste0("cluster_enet_", linkage, "_absr", tag))
  paste0("cluster_reml_", linkage, "_absr", tag, "_", metric)
}

RUN_TAG <- ranking_run_tag(opt$ranking_method, opt$cluster_linkage, opt$cluster_corr_threshold, opt$cluster_rank_metric)


assert_file <- function(path, label = path) {
  if (!file.exists(path)) {
    stop(
      "Missing ",
      label,
      ": ",
      path,
      call. = FALSE
    )
  }
}


split_csv_integer <- function(x) {
  x <- trimws(
    unlist(
      strsplit(
        x,
        ",",
        fixed = TRUE
      )
    )
  )

  z <- suppressWarnings(
    as.integer(x)
  )

  z[
    is.finite(z) &
    z > 0
  ]
}

split_csv_double <- function(x) {
  if (length(x) != 1L || is.na(x) || !nzchar(trimws(x))) return(numeric())
  vals <- trimws(unlist(strsplit(x, ",", fixed = TRUE)))
  z <- suppressWarnings(as.numeric(vals))
  z[is.finite(z)]
}



unpack_covariance3 <- function(par) {

  if (
    !is.numeric(par) ||
    length(par) != 6L ||
    !is.null(dim(par))
  ) {
    stop(
      "unpack_covariance3() requires a numeric vector of length 6.",
      call. = FALSE
    )
  }

  L <- matrix(
    c(
      exp(par[1]), 0,           0,
      par[2],      exp(par[3]), 0,
      par[4],      par[5],      exp(par[6])
    ),
    3,
    3,
    byrow = TRUE
  )

  tcrossprod(L)
}


pack_covariance3 <- function(S) {

  S <- as.matrix(S)

  if (!identical(dim(S), c(3L, 3L))) {
    stop(
      "pack_covariance3() requires a 3x3 covariance matrix; got ",
      paste(dim(S), collapse = "x"),
      call. = FALSE
    )
  }

  S <- (
    S +
    t(S)
  ) / 2

  ridge <-
    max(
      c(
        diag(S),
        1e-8
      ),
      na.rm = TRUE
    ) *
    1e-8

  R <- chol(
    S +
    diag(ridge, 3)
  )

  L <- t(R)

  c(
    log(L[1,1]),
    L[2,1],
    log(L[2,2]),
    L[3,1],
    L[3,2],
    log(L[3,3])
  )
}


positive_feature_eigensystem <- function(
  X,
  qrC,
  denominator = ncol(X)
) {

  X_res <- qr.resid(
    qrC,
    X
  )

  G <- crossprod(
    X_res
  )

  G <- (
    G +
    t(G)
  ) / 2

  eig <- eigen(
    G,
    symmetric = TRUE
  )

  tol <-
    max(
      eig$values,
      0
    ) *
    max(dim(X_res)) *
    .Machine$double.eps

  use <-
    is.finite(eig$values) &
    eig$values > tol

  if (!any(use)) {
    stop(
      "Selected protein matrix has zero residual rank.",
      call. = FALSE
    )
  }

  d <- eig$values[use]
  V <- eig$vectors[
    ,
    use,
    drop = FALSE
  ]

  s <- sqrt(d)

  list(
    V = V,
    s = s,
    lambda = d / denominator,
    rank = length(d),
    denominator = denominator,
    tolerance = tol
  )
}


make_spectral_phenotype <- function(
  Y,
  X,
  qrC,
  feature_spec
) {

  Y_res <- qr.resid(
    qrC,
    Y
  )

  # X_res'Y_res = X'Y_res because Y_res is orthogonal to C.
  XtY <- crossprod(
    X,
    Y_res
  )

  Z <- crossprod(
    feature_spec$V,
    XtY
  )

  Z <- sweep(
    Z,
    1L,
    feature_spec$s,
    "/"
  )

  Yperp <-
    crossprod(Y_res) -
    crossprod(Z)

  Yperp <- (
    Yperp +
    t(Yperp)
  ) / 2

  list(
    Y_res = Y_res,
    Z = Z,
    Yperp = Yperp,
    VY =
      (
        crossprod(Y_res) /
        (nrow(Y_res) - qrC$rank)
      )
  )
}


fit_trivariate_spectral <- function(
  Z,
  Yperp,
  lambda,
  n_perp,
  n_eff,
  VY,
  maxit = 700L
) {

  z1 <- Z[,1]
  z2 <- Z[,2]
  z3 <- Z[,3]

  nll <- function(par) {

    Sp <- unpack_covariance3(
      par[1:6]
    )

    Se <- unpack_covariance3(
      par[7:12]
    )

    if (
      any(!is.finite(Sp)) ||
      any(!is.finite(Se))
    ) {
      return(1e100)
    }

    detE <- det(Se)

    if (
      !is.finite(detE) ||
      detE <= 0
    ) {
      return(1e100)
    }

    Sei <- tryCatch(
      solve(Se),
      error = function(e) NULL
    )

    if (is.null(Sei)) {
      return(1e100)
    }

    logdet <-
      n_perp *
      log(detE)

    quad <-
      sum(
        Yperp *
        t(Sei)
      )

    a <- Se[1,1] + lambda*Sp[1,1]
    b <- Se[1,2] + lambda*Sp[1,2]
    c <- Se[1,3] + lambda*Sp[1,3]
    d <- Se[2,2] + lambda*Sp[2,2]
    e <- Se[2,3] + lambda*Sp[2,3]
    f <- Se[3,3] + lambda*Sp[3,3]

    detA <-
      a*d*f +
      2*b*c*e -
      a*e^2 -
      d*c^2 -
      f*b^2

    if (
      any(!is.finite(detA)) ||
      any(detA <= 0)
    ) {
      return(1e100)
    }

    C11 <- d*f - e^2
    C22 <- a*f - c^2
    C33 <- a*d - b^2

    C12 <- c*e - b*f
    C13 <- b*e - c*d
    C23 <- b*c - a*e

    quad_spec <- sum(
      (
        C11*z1^2 +
        C22*z2^2 +
        C33*z3^2 +
        2*C12*z1*z2 +
        2*C13*z1*z3 +
        2*C23*z2*z3
      ) /
      detA
    )

    value <- 0.5 * (
      logdet +
      sum(log(detA)) +
      quad +
      quad_spec +
      3*n_eff*log(2*pi)
    )

    if (!is.finite(value)) {
      return(1e100)
    }

    value
  }


  VY <- (
    VY +
    t(VY)
  ) / 2

  starts <- lapply(
    c(.05, .20, .40),
    function(fp) {

      Sp0 <- fp * VY
      Se0 <- (1-fp) * VY

      c(
        pack_covariance3(Sp0),
        pack_covariance3(Se0)
      )
    }
  )

  lower <- c(
    -15, -5, -15, -5, -5, -15,
    -15, -5, -15, -5, -5, -15
  )

  upper <- c(
      3,  5,   3,  5,  5,   3,
      3,  5,   3,  5,  5,   3
  )

  fits <- lapply(
    starts,
    function(st) {

      optim(
        par =
          pmin(
            pmax(
              st,
              lower
            ),
            upper
          ),
        fn = nll,
        method = "L-BFGS-B",
        lower = lower,
        upper = upper,
        control =
          list(
            maxit = maxit
          )
      )
    }
  )

  vals <- vapply(
    fits,
    function(x) x$value,
    numeric(1)
  )

  if (
    !any(
      is.finite(vals) &
      vals < 1e99
    )
  ) {
    stop(
      "All trivariate REML starts failed.",
      call. = FALSE
    )
  }

  best <- which.min(vals)
  fit <- fits[[best]]

  list(
    Sigma_p =
      unpack_covariance3(
        fit$par[1:6]
      ),

    Sigma_e =
      unpack_covariance3(
        fit$par[7:12]
      ),

    nll = fit$value,
    convergence = fit$convergence,
    message = fit$message,
    par = fit$par,
    best_start = best,
    all_start_nll = vals
  )
}


# ============================================================
# Univariate low-rank REML used for cluster-specific training fits
# ============================================================

fit_univariate_spectral <- function(
  z,
  yperp_ss,
  lambda,
  n_perp,
  n_eff,
  VY,
  maxit = 700L
) {

  z <- as.numeric(z)
  lambda <- as.numeric(lambda)
  VY <- as.numeric(VY)[1]

  nll <- function(par) {
    sp <- exp(par[1])
    se <- exp(par[2])
    v <- se + lambda * sp
    if (any(!is.finite(v)) || any(v <= 0) || !is.finite(se) || se <= 0) return(1e100)
    value <- 0.5 * (
      sum(log(v) + z^2 / v) +
      n_perp * log(se) +
      yperp_ss / se +
      n_eff * log(2*pi)
    )
    if (!is.finite(value)) 1e100 else value
  }

  VY <- max(VY, 1e-8)
  starts <- lapply(c(.05, .20, .40), function(fp) {
    c(log(max(fp * VY, 1e-8)), log(max((1-fp) * VY, 1e-8)))
  })

  lower <- c(-20, -20)
  upper <- c(5, 5)
  fits <- lapply(starts, function(st) {
    optim(
      par = pmin(pmax(st, lower), upper),
      fn = nll,
      method = "L-BFGS-B",
      lower = lower,
      upper = upper,
      control = list(maxit = maxit)
    )
  })

  vals <- vapply(fits, function(x) x$value, numeric(1))
  if (!any(is.finite(vals) & vals < 1e99)) {
    stop("All univariate cluster-REML starts failed.", call. = FALSE)
  }

  best <- which.min(vals)
  fit <- fits[[best]]
  sp <- exp(fit$par[1])
  se <- exp(fit$par[2])

  list(
    sigma_p2 = sp,
    sigma_e2 = se,
    h2_obs = sp / (sp + se),
    nll = fit$value,
    convergence = fit$convergence,
    message = fit$message,
    par = fit$par,
    best_start = best,
    all_start_nll = vals
  )
}

feature_blups_univariate <- function(
  fit,
  feature_spec,
  z,
  feature_names
) {

  shrink <- fit$sigma_p2 / (fit$sigma_e2 + feature_spec$lambda * fit$sigma_p2)
  coeff <- feature_spec$V %*% (feature_spec$s * shrink * as.numeric(z)) / feature_spec$denominator
  coeff <- as.numeric(coeff)
  names(coeff) <- feature_names
  coeff
}


contrast_0to10 <- c(
  -1,
   0,
   1
)

Vp_0to10 <- function(Sp) {

  as.numeric(
    t(contrast_0to10) %*%
    Sp %*%
    contrast_0to10
  )
}


protein_blups_from_fit <- function(
  fit,
  feature_spec,
  Z,
  protein_names
) {

  Sp <- fit$Sigma_p
  Se <- fit$Sigma_e

  Q <- matrix(
    0,
    nrow =
      length(
        feature_spec$lambda
      ),
    ncol = 3
  )

  for (
    j in seq_along(
      feature_spec$lambda
    )
  ) {

    lam <-
      feature_spec$lambda[j]

    A <-
      Se +
      lam*Sp

    Q[j, ] <-
      as.numeric(
        Sp %*%
        solve(
          A,
          Z[j, ]
        )
      )
  }

  SQ <- sweep(
    Q,
    1L,
    feature_spec$s,
    "*"
  )

  beta_cum <-
    feature_spec$V %*%
    SQ /
    feature_spec$denominator

  colnames(beta_cum) <-
    c(
      "C0",
      "C5",
      "C10"
    )

  beta_0to10 <-
    beta_cum[, "C10"] -
    beta_cum[, "C0"]

  data.table(
    protein =
      protein_names,

    beta_C0 =
      beta_cum[, "C0"],

    beta_C5 =
      beta_cum[, "C5"],

    beta_C10 =
      beta_cum[, "C10"],

    beta_0to10 =
      beta_0to10,

    abs_beta_0to10 =
      abs(beta_0to10)
  )[
    order(
      -abs_beta_0to10,
      protein
    )
  ][
    ,
    rank :=
      seq_len(.N)
  ][]
}


extract_protein_matrix <- function(
  common
) {

  pfile <- NULL

  if (
    !is.null(common$protein_matrix) &&
    file.exists(common$protein_matrix)
  ) {
    pfile <- common$protein_matrix
  }

  if (
    is.null(pfile) &&
    !is.null(common$source_files$protein_matrix) &&
    file.exists(common$source_files$protein_matrix)
  ) {
    pfile <- common$source_files$protein_matrix
  }

  if (is.null(pfile)) {
    stop(
      "Cannot identify protein matrix from common cache.",
      call. = FALSE
    )
  }

  obj <- readRDS(
    pfile
  )

  if (
    is.list(obj) &&
    !is.null(obj$X_global_pc1adj)
  ) {

    X <- as.matrix(
      obj$X_global_pc1adj
    )

    eid <- rownames(X)

  } else if (
    is.list(obj) &&
    !is.null(obj$X)
  ) {

    X <- as.matrix(
      obj$X
    )

    eid <-
      if (!is.null(obj$eid)) {
        as.character(obj$eid)
      } else {
        rownames(X)
      }

  } else if (
    is.matrix(obj) ||
    is.data.frame(obj)
  ) {

    X <- as.matrix(
      obj
    )

    eid <- rownames(X)

  } else {

    stop(
      "Unrecognized protein-matrix RDS structure.",
      call. = FALSE
    )
  }

  if (is.null(eid)) {
    stop(
      "Protein matrix has no participant IDs.",
      call. = FALSE
    )
  }

  eid <- as.character(eid)

  idx <- match(
    as.character(common$eid),
    eid
  )

  if (anyNA(idx)) {
    stop(
      sum(is.na(idx)),
      " common-cache participants missing from protein matrix.",
      call. = FALSE
    )
  }

  X <- X[
    idx,
    ,
    drop = FALSE
  ]

  storage.mode(X) <- "double"

  X[
    !is.finite(X)
  ] <- 0

  # Align columns exactly to cache proteins when names are available.
  pnames <- common$protein_names

  if (
    !is.null(pnames) &&
    !is.null(colnames(X))
  ) {

    j <- match(
      pnames,
      colnames(X)
    )

    if (anyNA(j)) {
      stop(
        sum(is.na(j)),
        " cached protein names missing from protein matrix.",
        call. = FALSE
      )
    }

    X <- X[
      ,
      j,
      drop = FALSE
    ]

    colnames(X) <- pnames

  } else if (
    !is.null(pnames) &&
    length(pnames) == ncol(X)
  ) {

    colnames(X) <- pnames

  } else if (
    is.null(colnames(X))
  ) {

    colnames(X) <-
      paste0(
        "protein_",
        seq_len(ncol(X))
      )
  }

  list(
    X = X,
    eid =
      as.character(
        common$eid
      ),
    protein_names =
      colnames(X),
    file = pfile
  )
}


# ============================================================
# Phenotype-independent protein correlation clusters
# ============================================================

cluster_threshold_tag <- function(x) {
  gsub("\\.", "p", formatC(x, format = "f", digits = 3))
}

cluster_cache_dir <- function(out_root) {
  file.path(out_root, "_common_cluster_cache")
}

cluster_assignment_path <- function(out_root, linkage, threshold) {
  file.path(
    cluster_cache_dir(out_root),
    paste0("protein_clusters_", linkage, "_absr", cluster_threshold_tag(threshold), ".tsv")
  )
}

cluster_summary_path <- function(out_root, linkage, threshold) {
  file.path(
    cluster_cache_dir(out_root),
    paste0("protein_cluster_summary_", linkage, "_absr", cluster_threshold_tag(threshold), ".tsv")
  )
}

cluster_abs_cor_path <- function(out_root) {
  file.path(cluster_cache_dir(out_root), "protein_abs_correlation_cache.rds")
}

cluster_hclust_path <- function(out_root, linkage) {
  file.path(cluster_cache_dir(out_root), paste0("protein_abs_correlation_", linkage, "_hclust.rds"))
}

legacy_complete_cache_path <- function(out_root) {
  file.path(cluster_cache_dir(out_root), "protein_abs_correlation_complete_hclust.rds")
}

cluster_cache_matches <- function(obj, X, idx) {
  !is.null(obj) &&
    identical(as.character(obj$protein_names), as.character(colnames(X))) &&
    identical(as.integer(obj$reference_indices), as.integer(idx)) &&
    !is.null(obj$abs_cor)
}

get_abs_protein_correlation <- function(
  X,
  out_root,
  max_n = 0L,
  seed = 20260910L,
  overwrite = FALSE
) {
  d <- cluster_cache_dir(out_root)
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  abs_file <- cluster_abs_cor_path(out_root)

  idx <- seq_len(nrow(X))
  if (is.finite(max_n) && max_n > 0L && max_n < nrow(X)) {
    set.seed(seed)
    idx <- sort(sample(idx, max_n, replace = FALSE))
  }

  if (file.exists(abs_file) && !overwrite) {
    cached <- tryCatch(readRDS(abs_file), error = function(e) NULL)
    if (cluster_cache_matches(cached, X, idx)) {
      message("Reusing cached absolute protein correlation matrix: ", abs_file)
      return(list(absR = cached$abs_cor, idx = idx))
    }
  }

  # Backward compatibility: reuse the absolute correlation matrix from the
  # earlier complete-linkage cache if it was generated from the same proteins
  # and reference participants. This avoids recomputing ~2,917 x 2,917
  # correlations merely to switch linkage methods.
  legacy_file <- legacy_complete_cache_path(out_root)
  if (file.exists(legacy_file) && !overwrite) {
    legacy <- tryCatch(readRDS(legacy_file), error = function(e) NULL)
    if (cluster_cache_matches(legacy, X, idx)) {
      message("Importing absolute protein correlations from legacy cache: ", legacy_file)
      saveRDS(
        list(
          protein_names = colnames(X),
          reference_indices = idx,
          reference_N_total = nrow(X),
          cluster_max_n = max_n,
          cluster_seed = seed,
          abs_cor = legacy$abs_cor
        ),
        abs_file,
        compress = FALSE
      )
      return(list(absR = legacy$abs_cor, idx = idx))
    }
  }

  message(
    "Computing phenotype-independent protein correlation matrix using ",
    length(idx), " participants and ", ncol(X), " proteins..."
  )
  R <- suppressWarnings(cor(X[idx, , drop = FALSE]))
  R[!is.finite(R)] <- 0
  diag(R) <- 1
  absR <- abs(R)

  saveRDS(
    list(
      protein_names = colnames(X),
      reference_indices = idx,
      reference_N_total = nrow(X),
      cluster_max_n = max_n,
      cluster_seed = seed,
      abs_cor = absR
    ),
    abs_file,
    compress = FALSE
  )
  list(absR = absR, idx = idx)
}

get_protein_hclust <- function(
  X,
  absR,
  idx,
  out_root,
  linkage = "average",
  max_n = 0L,
  seed = 20260910L,
  overwrite = FALSE
) {
  hc_file <- cluster_hclust_path(out_root, linkage)
  if (file.exists(hc_file) && !overwrite) {
    cached <- tryCatch(readRDS(hc_file), error = function(e) NULL)
    valid <- !is.null(cached) &&
      identical(as.character(cached$protein_names), as.character(colnames(X))) &&
      identical(as.integer(cached$reference_indices), as.integer(idx)) &&
      identical(as.character(cached$linkage), as.character(linkage)) &&
      !is.null(cached$hclust)
    if (valid) {
      message("Reusing cached ", linkage, "-linkage tree: ", hc_file)
      return(cached$hclust)
    }
  }

  message(
    toupper(substring(linkage, 1, 1)), substring(linkage, 2),
    "-linkage clustering on distance 1-|r|..."
  )
  hc <- hclust(as.dist(1 - absR), method = linkage)
  saveRDS(
    list(
      protein_names = colnames(X),
      reference_indices = idx,
      reference_N_total = nrow(X),
      cluster_max_n = max_n,
      cluster_seed = seed,
      linkage = linkage,
      hclust = hc
    ),
    hc_file,
    compress = FALSE
  )
  hc
}

summarize_cluster_assignment <- function(tab, linkage, threshold, reference_N, n_proteins) {
  C <- unique(tab[, .(
    cluster_id,
    cluster_size,
    n_pairs,
    min_abs_r,
    mean_abs_r,
    median_abs_r
  )])
  non_single <- C[cluster_size > 1L & n_pairs > 0L]

  pair_weighted_mean <- NA_real_
  if (nrow(non_single) && sum(non_single$n_pairs) > 0) {
    pair_weighted_mean <- weighted.mean(non_single$mean_abs_r, non_single$n_pairs)
  }

  data.table(
    cluster_linkage = linkage,
    corr_threshold = threshold,
    cut_height = 1 - threshold,
    reference_N = reference_N,
    n_proteins = n_proteins,
    n_clusters = nrow(C),
    n_singletons = sum(C$cluster_size == 1L),
    fraction_singletons = mean(C$cluster_size == 1L),
    mean_cluster_size = mean(C$cluster_size),
    median_cluster_size = median(C$cluster_size),
    p90_cluster_size = as.numeric(quantile(C$cluster_size, probs = 0.90, names = FALSE, type = 7)),
    max_cluster_size = max(C$cluster_size),
    n_non_singleton_clusters = nrow(non_single),
    pair_weighted_mean_abs_r = pair_weighted_mean,
    median_cluster_mean_abs_r = if (nrow(non_single)) median(non_single$mean_abs_r, na.rm = TRUE) else NA_real_,
    median_cluster_median_abs_r = if (nrow(non_single)) median(non_single$median_abs_r, na.rm = TRUE) else NA_real_,
    median_cluster_min_abs_r = if (nrow(non_single)) median(non_single$min_abs_r, na.rm = TRUE) else NA_real_
  )
}

build_protein_clusters <- function(
  X,
  out_root,
  threshold = 0.5,
  linkage = "average",
  max_n = 0L,
  seed = 20260910L,
  overwrite = FALSE
) {
  if (!(linkage %in% CLUSTER_LINKAGES)) {
    stop("Unsupported linkage: ", linkage, call. = FALSE)
  }
  if (!is.finite(threshold) || threshold <= 0 || threshold > 1) {
    stop("Cluster threshold must lie in (0,1].", call. = FALSE)
  }

  d <- cluster_cache_dir(out_root)
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  assignment_file <- cluster_assignment_path(out_root, linkage, threshold)
  summary_file <- cluster_summary_path(out_root, linkage, threshold)

  if (file.exists(assignment_file) && !overwrite) {
    message("Protein cluster assignment exists: ", assignment_file)
    tab <- fread(assignment_file)
    if (!file.exists(summary_file)) {
      ss <- summarize_cluster_assignment(
        tab, linkage, threshold,
        reference_N = unique(tab$reference_N)[1], n_proteins = ncol(X)
      )
      fwrite(ss, summary_file, sep = "\t")
    }
    return(tab)
  }

  corr_obj <- get_abs_protein_correlation(
    X = X, out_root = out_root, max_n = max_n,
    seed = seed, overwrite = overwrite
  )
  absR <- corr_obj$absR
  idx <- corr_obj$idx
  hc <- get_protein_hclust(
    X = X, absR = absR, idx = idx, out_root = out_root,
    linkage = linkage, max_n = max_n, seed = seed,
    overwrite = overwrite
  )

  # For average linkage, threshold is the dendrogram similarity cut:
  # h = 1-threshold. It is NOT a guarantee that every pair, or even the
  # final within-cluster mean |r|, exceeds threshold. We report the actual
  # within-cluster correlation diagnostics below. For complete linkage,
  # the same cut does imply min pairwise |r| >= threshold.
  raw_cluster <- cutree(hc, h = 1 - threshold)
  first_pos <- tapply(seq_along(raw_cluster), raw_cluster, min)
  old_ids <- as.integer(names(sort(first_pos)))
  id_map <- setNames(seq_along(old_ids), old_ids)
  cluster_id <- unname(id_map[as.character(raw_cluster)])

  tab <- data.table(
    protein = colnames(X),
    protein_index = seq_len(ncol(X)),
    cluster_id = as.integer(cluster_id)
  )
  tab[, cluster_size := .N, by = cluster_id]
  tab[, `:=`(
    n_pairs = as.integer(cluster_size * (cluster_size - 1L) / 2L),
    min_abs_r = NA_real_,
    mean_abs_r = NA_real_,
    median_abs_r = NA_real_
  )]

  for (cid in unique(tab$cluster_id)) {
    jj <- tab[cluster_id == cid, protein_index]
    if (length(jj) == 1L) next
    block <- absR[jj, jj, drop = FALSE]
    vals <- block[lower.tri(block)]
    tab[cluster_id == cid, `:=`(
      min_abs_r = min(vals, na.rm = TRUE),
      mean_abs_r = mean(vals, na.rm = TRUE),
      median_abs_r = median(vals, na.rm = TRUE)
    )]
  }

  tab[, `:=`(
    clustering_method = paste0(linkage, "_linkage_1_minus_abs_r"),
    cluster_linkage = linkage,
    corr_threshold = threshold,
    cut_height = 1 - threshold,
    reference_N = length(idx),
    reference_seed = if (length(idx) < nrow(X)) seed else NA_integer_
  )]

  if (linkage == "complete") {
    bad <- tab[cluster_size > 1 & is.finite(min_abs_r) & min_abs_r < threshold - 1e-10]
    if (nrow(bad)) {
      stop("Internal clustering error: complete-linkage cluster violates minimum |r| threshold.", call. = FALSE)
    }
  }

  fwrite(tab, assignment_file, sep = "\t")
  summary <- summarize_cluster_assignment(
    tab, linkage, threshold, reference_N = length(idx), n_proteins = ncol(X)
  )
  fwrite(summary, summary_file, sep = "\t")

  message(
    "Wrote ", summary$n_clusters, " ", linkage, "-linkage clusters to ", assignment_file,
    "; singletons=", summary$n_singletons,
    " (", sprintf("%.1f%%", 100 * summary$fraction_singletons), ")",
    ", median size=", summary$median_cluster_size,
    ", mean size=", sprintf("%.2f", summary$mean_cluster_size),
    ", p90 size=", summary$p90_cluster_size,
    ", max size=", summary$max_cluster_size, "."
  )

  tab[]
}

load_protein_clusters <- function(
  X,
  out_root,
  linkage,
  threshold,
  cluster_file = ""
) {
  path <- if (nzchar(cluster_file)) cluster_file else cluster_assignment_path(out_root, linkage, threshold)
  assert_file(path, "protein cluster assignment")
  tab <- fread(path)

  need <- c("protein", "cluster_id", "cluster_size", "min_abs_r", "mean_abs_r")
  miss <- setdiff(need, names(tab))
  if (length(miss)) stop("Cluster file is missing columns: ", paste(miss, collapse = ", "), call. = FALSE)
  if (anyDuplicated(tab$protein)) stop("Cluster file contains duplicated proteins.", call. = FALSE)
  counts <- tab[, .N, by = cluster_id]
  declared <- unique(tab[, .(cluster_id, cluster_size)])
  chk <- merge(counts, declared, by = "cluster_id", all = TRUE)
  if (any(chk$N != chk$cluster_size)) stop("Cluster file has inconsistent cluster_size values.", call. = FALSE)

  if ("cluster_linkage" %in% names(tab)) {
    ll <- unique(as.character(tab$cluster_linkage))
    ll <- ll[!is.na(ll) & nzchar(ll)]
    if (length(ll) == 1L && ll != linkage) {
      stop("Cluster file linkage (", ll, ") does not match --cluster_linkage (", linkage, ").", call. = FALSE)
    }
  }
  if ("corr_threshold" %in% names(tab)) {
    tt <- unique(tab$corr_threshold[is.finite(tab$corr_threshold)])
    if (length(tt) == 1L && abs(tt - threshold) > 1e-8) {
      stop("Cluster file threshold (", tt, ") does not match --cluster_corr_threshold (", threshold, ").", call. = FALSE)
    }
  }

  j <- match(colnames(X), tab$protein)
  if (anyNA(j)) stop(sum(is.na(j)), " proteins in X are missing from cluster file.", call. = FALSE)
  tab <- tab[j]
  if (!identical(as.character(tab$protein), as.character(colnames(X)))) {
    stop("Failed to align cluster file to protein matrix columns.", call. = FALSE)
  }
  tab[]
}


reconstruct_fixed_effect_design <- function(common) {

  if (is.null(common$qrC)) {
    stop(
      "Common cache does not contain qrC.",
      call. = FALSE
    )
  }

  qr_full <- common$qrC

  Q <- qr.Q(
    qr_full,
    complete = FALSE
  )

  R <- qr.R(
    qr_full,
    complete = FALSE
  )

  C <- Q %*% R

  storage.mode(C) <- "double"

  if (nrow(C) != length(common$eid)) {
    stop(
      "Reconstructed fixed-effect design has ",
      nrow(C),
      " rows but common cache has ",
      length(common$eid),
      " participants.",
      call. = FALSE
    )
  }

  # Numerical sanity check: the reconstructed design must produce the
  # same residual projection as the cached QR decomposition.
  set.seed(12345)
  y_test <- rnorm(nrow(C))

  r_cached <- qr.resid(
    qr_full,
    y_test
  )

  qr_reconstructed <- qr(C)

  r_reconstructed <- qr.resid(
    qr_reconstructed,
    y_test
  )

  max_err <- max(
    abs(
      r_cached -
      r_reconstructed
    )
  )

  if (
    !is.finite(max_err) ||
    max_err > 1e-7
  ) {
    stop(
      "Reconstructed fixed-effect design failed projection check; ",
      "max residual difference = ",
      signif(max_err, 6),
      call. = FALSE
    )
  }

  message(
    "Reconstructed exact fixed-effect column space from common$qrC: ",
    "N=",
    nrow(C),
    ", columns=",
    ncol(C),
    ", rank=",
    qr_reconstructed$rank,
    ", projection check max error=",
    format(
      max_err,
      scientific = TRUE,
      digits = 3
    )
  )

  list(
    C = C,
    qr_full = qr_reconstructed,
    projection_check_max_error = max_err
  )
}


build_disease_Ycum <- function(
  code,
  common_eid,
  sample_table,
  phenotype_functions_file,
  phecodex_map,
  first_occurrence_rds,
  phenotype_out_dir
) {

  assert_file(
    phenotype_functions_file,
    "phenotype functions"
  )

  assert_file(
    sample_table,
    "disease sample table"
  )

  source(
    phenotype_functions_file
  )

  dir.create(
    phenotype_out_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  pheno <-
    define_temporal_cumulative_traits(
      sample_info_file =
        sample_table,
      icd10 =
        code,
      out_dir =
        phenotype_out_dir,
      require_base_qc =
        TRUE,
      apply_related_prevalent =
        FALSE,
      phecodex_map =
        phecodex_map,
      first_occurrence_rds =
        first_occurrence_rds,
      related_prevalent_within_days =
        183L,
      verbose =
        TRUE
    )

  pheno[
    ,
    eid := as.character(eid)
  ]

  target_early <-
    !is.na(
      pheno$days_to_event
    ) &
    pheno$days_to_event <= 183

  # FINAL MANUSCRIPT DEFINITION:
  #
  # C0 is defined using the TARGET ICD only.
  # Same-parent / related prevalent ICDs do not cause a participant
  # to be classified as prevalent target disease.
  #
  # We retain the entire common population; this changes phenotype
  # definition only and therefore preserves reuse of the common
  # protein spectral decomposition.
  pheno[
    ,
    C0 :=
      as.integer(
        target_early
      )
  ]

  pheno[
    ,
    `:=`(
      C5 =
        pmax(
          C5,
          C0
        ),

      C10 =
        pmax(
          C10,
          C0
        )
    )
  ]

  idx <- match(
    common_eid,
    pheno$eid
  )

  if (anyNA(idx)) {
    stop(
      sum(is.na(idx)),
      " common participants missing from disease phenotype table.",
      call. = FALSE
    )
  }

  Ycum <- cbind(
    C0 =
      pheno$C0[idx],

    C5 =
      pheno$C5[idx],

    C10 =
      pheno$C10[idx]
  )

  storage.mode(Ycum) <-
    "double"

  if (
    any(Ycum[,1] > Ycum[,2]) ||
    any(Ycum[,2] > Ycum[,3])
  ) {
    stop(
      "Invalid cumulative phenotypes.",
      call. = FALSE
    )
  }

  Ycum
}


weighted_pava_increasing <- function(
  y,
  w
) {

  stopifnot(
    length(y) ==
    length(w)
  )

  n <- length(y)

  if (!n) {
    return(numeric())
  }

  blocks <- lapply(
    seq_len(n),
    function(i) {
      list(
        start = i,
        end = i,
        weight = w[i],
        mean = y[i]
      )
    }
  )

  i <- 1L

  while (
    i < length(blocks)
  ) {

    if (
      blocks[[i]]$mean <=
      blocks[[i+1L]]$mean
    ) {

      i <- i + 1L

    } else {

      b1 <- blocks[[i]]
      b2 <- blocks[[i+1L]]

      ww <-
        b1$weight +
        b2$weight

      mm <-
        (
          b1$weight*b1$mean +
          b2$weight*b2$mean
        ) /
        ww

      merged <- list(
        start = b1$start,
        end = b2$end,
        weight = ww,
        mean = mm
      )

      blocks[[i]] <- merged
      blocks[[i+1L]] <- NULL

      if (i > 1L) {
        i <- i - 1L
      }
    }
  }

  fit <- numeric(n)

  for (b in blocks) {
    fit[
      b$start:b$end
    ] <- b$mean
  }

  fit
}


# ============================================================
# Deterministic five-fold assignment
# ============================================================

make_folds <- function(eid, n_folds, seed) {

  set.seed(seed)

  ord <- sample(
    seq_along(eid),
    length(eid),
    replace = FALSE
  )

  fold <- integer(length(eid))

  fold[ord] <-
    rep(
      seq_len(n_folds),
      length.out = length(eid)
    )

  data.table(
    eid = as.character(eid),
    fold = fold
  )
}


# ============================================================
# Split-specific fixed-effect context
# ============================================================

make_context <- function(
  idx,
  common,
  X,
  C_full
) {

  C <- C_full[
    idx,
    ,
    drop = FALSE
  ]

  qrC <- qr(C)

  list(
    idx = idx,
    eid = as.character(common$eid[idx]),
    X = X[idx, , drop = FALSE],
    qrC = qrC,
    n_eff = length(idx) - qrC$rank
  )
}


# ============================================================
# Full-sample trivariate fit: stable denominator
# ============================================================
#
# Uses the already-cached manuscript full-sample U/lambda.
# No spectral decomposition is repeated.
# ============================================================

fit_full_sample <- function(
  Y,
  common,
  maxit
) {

  Y_res <- qr.resid(
    common$qrC,
    Y
  )

  Z <- crossprod(
    common$U,
    Y_res
  )

  Yperp <-
    crossprod(Y_res) -
    crossprod(Z)

  Yperp <- (
    Yperp +
    t(Yperp)
  ) / 2

  VY <-
    crossprod(Y_res) /
    common$n_eff

  fit <- fit_trivariate_spectral(
    Z = Z,
    Yperp = Yperp,
    lambda = common$lambda,
    n_perp = common$n_perp,
    n_eff = common$n_eff,
    VY = VY,
    maxit = maxit
  )

  list(
    fit = fit,
    Vp_full = Vp_0to10(fit$Sigma_p)
  )
}


# ============================================================
# Shared 80%-training spectral cache
# ============================================================

training_cache_path <- function(
  out_root,
  fold
) {

  file.path(
    out_root,
    "_common_5fold_cache",
    paste0(
      "training80_fold",
      fold,
      "_feature_spectral.rds"
    )
  )
}


heldout_cache_path <- function(
  out_root,
  fold
) {

  file.path(
    out_root,
    "_common_5fold_cache",
    paste0(
      "heldout20_fold",
      fold,
      "_feature_spectral.rds"
    )
  )
}


load_heldout_cache <- function(
  out_root,
  fold
) {

  path <- heldout_cache_path(
    out_root,
    fold
  )

  assert_file(
    path,
    paste0(
      "20% held-out full-proteome spectral cache for fold ",
      fold
    )
  )

  readRDS(path)
}


build_training_caches <- function(
  common,
  X,
  C_full,
  folds,
  out_root,
  overwrite = FALSE
) {

  cache_dir <- file.path(
    out_root,
    "_common_5fold_cache"
  )

  dir.create(
    cache_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  for (f in seq_len(opt$n_folds)) {

    # --------------------------------------------------------
    # 80% training cache used for BLUP ranking.
    # --------------------------------------------------------

    train_path <- training_cache_path(
      out_root,
      f
    )

    if (
      !file.exists(train_path) ||
      overwrite
    ) {

      message(
        "Building 80% training spectral cache for held-out fold ",
        f,
        "..."
      )

      idx_train <- which(
        folds$fold != f
      )

      ctx_train <- make_context(
        idx_train,
        common,
        X,
        C_full
      )

      spec_train <- positive_feature_eigensystem(
        X = ctx_train$X,
        qrC = ctx_train$qrC,
        denominator = ncol(ctx_train$X)
      )

      saveRDS(
        list(
          fold = f,
          idx_train = idx_train,
          eid_train = ctx_train$eid,
          V = spec_train$V,
          s = spec_train$s,
          lambda = spec_train$lambda,
          rank = spec_train$rank,
          denominator = spec_train$denominator,
          n_eff = ctx_train$n_eff,
          n_perp = ctx_train$n_eff - spec_train$rank,
          protein_names = colnames(X)
        ),
        train_path,
        compress = FALSE
      )

    } else {

      message(
        "Training cache exists: ",
        train_path
      )
    }


    # --------------------------------------------------------
    # 20% held-out FULL-proteome cache used only to estimate the
    # small-sample REML calibration scale.
    # --------------------------------------------------------

    test_path <- heldout_cache_path(
      out_root,
      f
    )

    if (
      !file.exists(test_path) ||
      overwrite
    ) {

      message(
        "Building 20% held-out full-proteome spectral cache for fold ",
        f,
        "..."
      )

      idx_test <- which(
        folds$fold == f
      )

      ctx_test <- make_context(
        idx_test,
        common,
        X,
        C_full
      )

      spec_test <- positive_feature_eigensystem(
        X = ctx_test$X,
        qrC = ctx_test$qrC,
        denominator = ncol(ctx_test$X)
      )

      saveRDS(
        list(
          fold = f,
          idx_test = idx_test,
          eid_test = ctx_test$eid,
          V = spec_test$V,
          s = spec_test$s,
          lambda = spec_test$lambda,
          rank = spec_test$rank,
          denominator = spec_test$denominator,
          n_eff = ctx_test$n_eff,
          n_perp = ctx_test$n_eff - spec_test$rank,
          protein_names = colnames(X)
        ),
        test_path,
        compress = FALSE
      )

    } else {

      message(
        "Held-out cache exists: ",
        test_path
      )
    }
  }

  invisible(TRUE)
}


load_training_cache <- function(
  out_root,
  fold
) {

  path <- training_cache_path(
    out_root,
    fold
  )

  assert_file(
    path,
    paste0(
      "80% training cache for fold ",
      fold
    )
  )

  readRDS(path)
}


# ============================================================
# Elastic-net ranking with REML-fixed L2 shrinkage
# ============================================================
# The full-proteome kernel is K = X X' / P.  For the 0-10 contrast,
# a full-proteome training REML fit estimates Vp and Ve.  The implied
# per-protein prior variance is q = Vp/P, giving the unnormalized ridge
# penalty
#
#     lambda_R,unscaled = Ve/q = P*Ve/Vp.
#
# glmnet uses (1/(2N))*RSS + lambda_EN * [ (1-alpha)/2 ||b||_2^2
#                                         + alpha ||b||_1 ].
# To preserve the REML-derived L2 component while changing alpha, use
#
#     lambda_EN(alpha, N) = lambda_R,unscaled / [N*(1-alpha)].
#
# Thus alpha=0 is the REML-derived ridge penalty, and increasing alpha
# adds L1 sparsity without weakening that L2 component.  Only alpha is
# selected by inner CV, once globally per disease/outer fold.  The exact
# same selected alpha and L2 penalty are reused by global_enet and
# cluster_enet.
# ============================================================

enet_shared_cache_dir <- function(out_root, code) {
  file.path(out_root, "_common_enet_cache", code)
}

enet_shared_cache_path <- function(out_root, code, fold) {
  file.path(enet_shared_cache_dir(out_root, code), paste0("fold", fold, "_global_alpha_tuning.rds"))
}

fit_training_full_proteome_reml <- function(
  fold, Y, common, X, C_full, maxit
) {
  cache <- load_training_cache(opt$out_root, fold)
  idx <- cache$idx_train
  ctx <- make_context(idx, common, X, C_full)
  Y_train <- Y[idx, , drop = FALSE]
  Y_res <- qr.resid(ctx$qrC, Y_train)
  XtY <- crossprod(ctx$X, Y_res)
  Z <- crossprod(cache$V, XtY)
  Z <- sweep(Z, 1L, cache$s, "/")
  Yperp <- crossprod(Y_res) - crossprod(Z)
  Yperp <- (Yperp + t(Yperp)) / 2
  VY <- crossprod(Y_res) / ctx$n_eff
  fit <- fit_trivariate_spectral(
    Z = Z,
    Yperp = Yperp,
    lambda = cache$lambda,
    n_perp = cache$n_perp,
    n_eff = ctx$n_eff,
    VY = VY,
    maxit = maxit
  )
  list(fit = fit, idx = idx, ctx = ctx, cache = cache)
}

reml_fixed_ridge_parameters <- function(fit, P) {
  Vp <- Vp_0to10(fit$Sigma_p)
  Ve <- Vp_0to10(fit$Sigma_e)
  if (!is.finite(Vp) || Vp <= 0) {
    stop("Training full-proteome REML produced non-positive Vp_0to10; cannot derive ridge penalty.", call. = FALSE)
  }
  if (!is.finite(Ve) || Ve <= 0) {
    stop("Training full-proteome REML produced non-positive Ve_0to10; cannot derive ridge penalty.", call. = FALSE)
  }
  q <- Vp / P
  list(
    Vp_obs = Vp,
    Ve_obs = Ve,
    h2_obs = Vp / (Vp + Ve),
    q_per_protein = q,
    ridge_unscaled = Ve / q
  )
}

glmnet_lambda_fixed_l2 <- function(ridge_unscaled, n, alpha) {
  if (!is.finite(alpha) || alpha < 0 || alpha >= 1) stop("alpha must lie in [0,1).", call. = FALSE)
  if (!is.finite(ridge_unscaled) || ridge_unscaled <= 0) stop("ridge_unscaled must be positive.", call. = FALSE)
  ridge_unscaled / (as.numeric(n) * (1 - alpha))
}

fit_enet_fixed_l2 <- function(X, y, alpha, ridge_unscaled, thresh, maxit) {
  X <- as.matrix(X)
  y <- as.numeric(y)
  if (nrow(X) != length(y)) stop("X/y size mismatch in elastic-net fit.", call. = FALSE)
  if (ncol(X) < 1L) stop("Elastic-net fit requires at least one predictor column.", call. = FALSE)

  n <- nrow(X)
  lam <- glmnet_lambda_fixed_l2(ridge_unscaled, n, alpha)

  # glmnet refuses a one-column x matrix.  For singleton protein clusters,
  # solve the identical one-dimensional elastic-net objective analytically:
  #   (1/(2N)) ||y - x b||^2
  #   + lambda * [ (1-alpha)/2 * b^2 + alpha * |b| ].
  # Because lambda*(1-alpha) = ridge_unscaled/N by construction, this uses
  # exactly the same REML-fixed L2 penalty and global alpha as multi-protein
  # cluster fits; it is only a different numerical solver.
  if (ncol(X) == 1L) {
    x <- as.numeric(X[, 1L])
    z <- sum(x * y) / n
    s <- sum(x * x) / n
    lambda_ridge <- ridge_unscaled / n
    lambda_l1 <- lambda_ridge * alpha / (1 - alpha)
    beta <- sign(z) * max(abs(z) - lambda_l1, 0) / (s + lambda_ridge)
    return(list(beta = beta, lambda_glmnet = lam, fit = NULL))
  }

  if (!requireNamespace("glmnet", quietly = TRUE)) {
    stop("global_enet/cluster_enet require the R package 'glmnet'.", call. = FALSE)
  }
  fit <- glmnet::glmnet(
    x = X,
    y = y,
    family = "gaussian",
    alpha = alpha,
    lambda = lam,
    intercept = FALSE,
    standardize = FALSE,
    thresh = thresh,
    maxit = maxit
  )
  cf <- as.matrix(stats::coef(fit, s = lam))
  beta <- as.numeric(cf[-1L, 1L])
  if (length(beta) != ncol(X)) stop("Unexpected glmnet coefficient length.", call. = FALSE)
  list(beta = beta, lambda_glmnet = lam, fit = fit)
}

make_inner_folds <- function(n, k, seed) {
  if (k >= n) stop("Number of inner folds must be smaller than training N.", call. = FALSE)
  set.seed(seed)
  ord <- sample.int(n, n, replace = FALSE)
  id <- integer(n)
  id[ord] <- rep(seq_len(k), length.out = n)
  id
}

# Residualize both proteins and phenotype using coefficients estimated only
# in the inner-training subset; apply those coefficients to inner validation.
# This keeps fixed-effect handling nested inside alpha selection.
residualize_train_validation <- function(Xtr, ytr, Ctr, Xva, yva, Cva) {
  q <- qr(Ctr)
  if (q$rank != ncol(Ctr)) {
    stop("Inner-training fixed-effect design is rank deficient.", call. = FALSE)
  }
  bx <- qr.coef(q, Xtr)
  by <- as.numeric(qr.coef(q, ytr))
  if (anyNA(bx) || anyNA(by)) stop("Failed to estimate inner-training fixed effects.", call. = FALSE)
  list(
    Xtr = Xtr - Ctr %*% bx,
    ytr = as.numeric(ytr - Ctr %*% by),
    Xva = Xva - Cva %*% bx,
    yva = as.numeric(yva - Cva %*% by)
  )
}

select_global_alpha <- function(
  code, fold, Y, common, X, C_full, maxit,
  alpha_grid, inner_folds, enet_seed, enet_thresh, enet_maxit,
  overwrite = FALSE
) {
  cache_file <- enet_shared_cache_path(opt$out_root, code, fold)
  dir.create(dirname(cache_file), recursive = TRUE, showWarnings = FALSE)

  idx_expected <- which(FOLDS$fold != fold)
  y_expected <- as.numeric(Y[idx_expected, 3] - Y[idx_expected, 1])
  case_count_expected <- sum(y_expected > 0.5, na.rm = TRUE)
  case_index_checksum_expected <- sum(which(y_expected > 0.5))

  if (file.exists(cache_file) && !overwrite) {
    old <- tryCatch(readRDS(cache_file), error = function(e) NULL)
    valid <- !is.null(old) &&
      identical(as.numeric(old$alpha_grid), as.numeric(alpha_grid)) &&
      identical(as.integer(old$inner_folds), as.integer(inner_folds)) &&
      identical(as.integer(old$enet_seed), as.integer(enet_seed)) &&
      identical(as.integer(old$P), as.integer(ncol(X))) &&
      identical(as.integer(old$N_outer_train), as.integer(length(idx_expected))) &&
      identical(as.integer(old$case_count_outer_train), as.integer(case_count_expected)) &&
      identical(as.numeric(old$case_index_checksum_outer_train), as.numeric(case_index_checksum_expected))
    if (valid) {
      message("Reusing global elastic-net alpha tuning: ", cache_file)
      return(old)
    }
  }

  reml <- fit_training_full_proteome_reml(
    fold = fold, Y = Y, common = common, X = X, C_full = C_full, maxit = maxit
  )
  shrink <- reml_fixed_ridge_parameters(reml$fit, ncol(X))
  idx <- reml$idx
  Xo <- X[idx, , drop = FALSE]
  Co <- C_full[idx, , drop = FALSE]
  yo <- as.numeric(Y[idx, 3] - Y[idx, 1])

  seed_code <- sum(utf8ToInt(as.character(code)))
  foldid <- make_inner_folds(
    n = length(idx), k = inner_folds,
    seed = as.integer(enet_seed + 1009L * fold + 7919L * seed_code)
  )

  loss_sum <- setNames(numeric(length(alpha_grid)), as.character(alpha_grid))
  n_sum <- setNames(integer(length(alpha_grid)), as.character(alpha_grid))
  cv_rows <- list()
  rr <- 0L

  for (iv in seq_len(inner_folds)) {
    itrn <- which(foldid != iv)
    ival <- which(foldid == iv)
    res <- residualize_train_validation(
      Xtr = Xo[itrn, , drop = FALSE], ytr = yo[itrn], Ctr = Co[itrn, , drop = FALSE],
      Xva = Xo[ival, , drop = FALSE], yva = yo[ival], Cva = Co[ival, , drop = FALSE]
    )

    for (aa in alpha_grid) {
      ef <- fit_enet_fixed_l2(
        X = res$Xtr, y = res$ytr, alpha = aa,
        ridge_unscaled = shrink$ridge_unscaled,
        thresh = enet_thresh, maxit = enet_maxit
      )
      pred <- as.numeric(res$Xva %*% ef$beta)
      sse <- sum((res$yva - pred)^2)
      key <- as.character(aa)
      loss_sum[key] <- loss_sum[key] + sse
      n_sum[key] <- n_sum[key] + length(ival)
      rr <- rr + 1L
      cv_rows[[rr]] <- data.table(
        code = code, heldout_fold = fold, inner_fold = iv,
        alpha = aa, lambda_glmnet = ef$lambda_glmnet,
        n_train = length(itrn), n_validation = length(ival),
        validation_mse = sse / length(ival)
      )
    }
    message("Fold ", fold, ": elastic-net inner CV fold ", iv, "/", inner_folds, " complete")
  }

  cv <- rbindlist(cv_rows)
  summary <- data.table(
    alpha = alpha_grid,
    cv_mse = as.numeric(loss_sum[as.character(alpha_grid)] / n_sum[as.character(alpha_grid)])
  )
  setorder(summary, cv_mse, alpha)
  selected_alpha <- summary$alpha[1]

  obj <- list(
    code = code,
    fold = fold,
    P = ncol(X),
    N_outer_train = length(idx),
    case_count_outer_train = sum(yo > 0.5, na.rm = TRUE),
    case_index_checksum_outer_train = sum(which(yo > 0.5)),
    alpha_grid = alpha_grid,
    inner_folds = as.integer(inner_folds),
    enet_seed = as.integer(enet_seed),
    selected_alpha = selected_alpha,
    cv_summary = summary,
    cv_folds = cv,
    Vp_obs = shrink$Vp_obs,
    Ve_obs = shrink$Ve_obs,
    h2_obs = shrink$h2_obs,
    q_per_protein = shrink$q_per_protein,
    ridge_unscaled = shrink$ridge_unscaled,
    reml_convergence = reml$fit$convergence,
    reml_nll = reml$fit$nll
  )
  saveRDS(obj, cache_file, compress = FALSE)
  message(
    "Fold ", fold, ": selected global alpha=", selected_alpha,
    "; REML Vp=", signif(shrink$Vp_obs, 5),
    ", Ve=", signif(shrink$Ve_obs, 5),
    ", ridge_unscaled=P*Ve/Vp=", signif(shrink$ridge_unscaled, 5)
  )
  obj
}

write_enet_tuning_outputs <- function(tuning, out_dir, fold) {
  cv <- copy(tuning$cv_folds)
  fwrite(cv, file.path(out_dir, paste0("enet_alpha_cv_fold", fold, ".tsv")), sep = "\t")
  ss <- copy(tuning$cv_summary)
  ss[, `:=`(
    code = tuning$code,
    heldout_fold = fold,
    selected = alpha == tuning$selected_alpha,
    Vp_train_obs = tuning$Vp_obs,
    Ve_train_obs = tuning$Ve_obs,
    h2_train_obs = tuning$h2_obs,
    q_per_protein = tuning$q_per_protein,
    ridge_unscaled = tuning$ridge_unscaled,
    lambda_glmnet_outer = vapply(alpha, function(a) glmnet_lambda_fixed_l2(tuning$ridge_unscaled, tuning$N_outer_train, a), numeric(1))
  )]
  fwrite(ss, file.path(out_dir, paste0("enet_alpha_tuning_fold", fold, ".tsv")), sep = "\t")
}

rank_proteins_training_global_enet <- function(
  code, fold, Y, common, X, C_full, out_dir, maxit,
  alpha_grid, inner_folds, enet_seed, enet_thresh, enet_maxit,
  overwrite = FALSE
) {
  out_file <- file.path(out_dir, paste0("protein_ranking_fold", fold, ".tsv"))
  if (file.exists(out_file) && !overwrite) return(fread(out_file))

  tuning <- select_global_alpha(
    code = code, fold = fold, Y = Y, common = common, X = X, C_full = C_full,
    maxit = maxit, alpha_grid = alpha_grid, inner_folds = inner_folds,
    enet_seed = enet_seed, enet_thresh = enet_thresh, enet_maxit = enet_maxit,
    overwrite = overwrite
  )
  write_enet_tuning_outputs(tuning, out_dir, fold)

  idx <- which(FOLDS$fold != fold)
  ctx <- make_context(idx, common, X, C_full)
  y <- as.numeric(Y[idx, 3] - Y[idx, 1])
  y_res <- as.numeric(qr.resid(ctx$qrC, y))
  X_res <- qr.resid(ctx$qrC, ctx$X)
  ef <- fit_enet_fixed_l2(
    X = X_res, y = y_res, alpha = tuning$selected_alpha,
    ridge_unscaled = tuning$ridge_unscaled,
    thresh = enet_thresh, maxit = enet_maxit
  )

  R <- data.table(
    code = code,
    heldout_fold = fold,
    ranking_method = "global_enet",
    protein = colnames(X),
    beta_0to10 = ef$beta,
    abs_beta_0to10 = abs(ef$beta),
    alpha_global = tuning$selected_alpha,
    lambda_glmnet = ef$lambda_glmnet,
    ridge_unscaled = tuning$ridge_unscaled,
    Vp_train_obs = tuning$Vp_obs,
    Ve_train_obs = tuning$Ve_obs
  )
  setorder(R, -abs_beta_0to10, protein)
  R[, rank := seq_len(.N)]
  fwrite(R, out_file, sep = "\t")
  R[]
}

rank_proteins_training_cluster_enet <- function(
  code, fold, Y, common, X, C_full, clusters, out_dir, maxit,
  alpha_grid, inner_folds, enet_seed, enet_thresh, enet_maxit,
  overwrite = FALSE
) {
  out_file <- file.path(out_dir, paste0("protein_ranking_fold", fold, ".tsv"))
  checkpoint_file <- file.path(out_dir, paste0("cluster_enet_training_effects_fold", fold, ".tsv"))
  if (file.exists(out_file) && !overwrite) return(fread(out_file))
  if (overwrite) {
    if (file.exists(out_file)) file.remove(out_file)
    if (file.exists(checkpoint_file)) file.remove(checkpoint_file)
  }

  tuning <- select_global_alpha(
    code = code, fold = fold, Y = Y, common = common, X = X, C_full = C_full,
    maxit = maxit, alpha_grid = alpha_grid, inner_folds = inner_folds,
    enet_seed = enet_seed, enet_thresh = enet_thresh, enet_maxit = enet_maxit,
    overwrite = overwrite
  )
  write_enet_tuning_outputs(tuning, out_dir, fold)

  idx <- which(FOLDS$fold != fold)
  ctx <- make_context(idx, common, X, C_full)
  y <- as.numeric(Y[idx, 3] - Y[idx, 1])
  y_res <- as.numeric(qr.resid(ctx$qrC, y))
  X_res <- qr.resid(ctx$qrC, ctx$X)

  checkpoint <- if (file.exists(checkpoint_file)) fread(checkpoint_file) else NULL

  # Failed cluster rows are intentionally not considered complete.  This is
  # important when resuming a run created by an older version of the script
  # (for example, singleton clusters that previously failed inside glmnet).
  # Remove failed rows from the checkpoint so those clusters are recomputed
  # and stale error rows do not trigger the final integrity check.
  if (!is.null(checkpoint) && "cluster_error" %in% names(checkpoint)) {
    failed <- !is.na(checkpoint$cluster_error) & nzchar(checkpoint$cluster_error)
    if (any(failed)) {
      message(
        "Fold ", fold, ": removing ", sum(failed),
        " failed checkpoint row(s) and retrying those cluster(s)."
      )
      checkpoint <- checkpoint[!failed]
      if (nrow(checkpoint) > 0L) {
        fwrite(checkpoint, checkpoint_file, sep = "\t")
      } else if (file.exists(checkpoint_file)) {
        file.remove(checkpoint_file)
      }
    }
  }
  done <- if (is.null(checkpoint) || nrow(checkpoint) == 0L) integer() else unique(checkpoint$cluster_id)
  cluster_ids <- sort(unique(clusters$cluster_id))

  for (cid in cluster_ids) {
    if (cid %in% done) next
    meta <- clusters[cluster_id == cid]
    proteins <- meta$protein
    j <- match(proteins, colnames(X))
    if (anyNA(j)) stop("Cluster proteins missing from X for cluster ", cid, call. = FALSE)

    rows <- tryCatch({
      ef <- fit_enet_fixed_l2(
        X = X_res[, j, drop = FALSE], y = y_res,
        alpha = tuning$selected_alpha,
        ridge_unscaled = tuning$ridge_unscaled,
        thresh = enet_thresh, maxit = enet_maxit
      )
      data.table(
        code = code,
        heldout_fold = fold,
        ranking_method = "cluster_enet",
        cluster_id = cid,
        cluster_size = meta$cluster_size,
        min_abs_r = meta$min_abs_r,
        mean_abs_r = meta$mean_abs_r,
        median_abs_r = if ("median_abs_r" %in% names(meta)) meta$median_abs_r else NA_real_,
        protein = proteins,
        beta_0to10 = ef$beta,
        abs_beta_0to10 = abs(ef$beta),
        alpha_global = tuning$selected_alpha,
        lambda_glmnet = ef$lambda_glmnet,
        ridge_unscaled = tuning$ridge_unscaled,
        Vp_train_obs = tuning$Vp_obs,
        Ve_train_obs = tuning$Ve_obs,
        cluster_error = NA_character_
      )
    }, error = function(e) {
      data.table(
        code = code,
        heldout_fold = fold,
        ranking_method = "cluster_enet",
        cluster_id = cid,
        cluster_size = meta$cluster_size,
        min_abs_r = meta$min_abs_r,
        mean_abs_r = meta$mean_abs_r,
        median_abs_r = if ("median_abs_r" %in% names(meta)) meta$median_abs_r else NA_real_,
        protein = proteins,
        beta_0to10 = NA_real_,
        abs_beta_0to10 = NA_real_,
        alpha_global = tuning$selected_alpha,
        lambda_glmnet = glmnet_lambda_fixed_l2(tuning$ridge_unscaled, nrow(X_res), tuning$selected_alpha),
        ridge_unscaled = tuning$ridge_unscaled,
        Vp_train_obs = tuning$Vp_obs,
        Ve_train_obs = tuning$Ve_obs,
        cluster_error = conditionMessage(e)
      )
    })

    exists_nonempty <- file.exists(checkpoint_file) && is.finite(file.info(checkpoint_file)$size) && file.info(checkpoint_file)$size > 0
    fwrite(rows, checkpoint_file, sep = "\t", append = exists_nonempty, col.names = !exists_nonempty)
    if (cid %% 25L == 0L || cid == max(cluster_ids)) {
      message("Fold ", fold, ": cluster-enet ", cid, "/", max(cluster_ids), " complete")
    }
  }

  R <- fread(checkpoint_file)
  if (any(!is.na(R$cluster_error) & nzchar(R$cluster_error))) {
    bad <- unique(R[!is.na(cluster_error) & nzchar(cluster_error), .(cluster_id, cluster_error)])
    stop(
      "One or more cluster_enet fits failed; see ", checkpoint_file,
      ". First failure: cluster ", bad$cluster_id[1], ": ", bad$cluster_error[1], call. = FALSE
    )
  }
  R <- R[, .SD[.N], by = protein]
  if (nrow(R) != ncol(X) || anyDuplicated(R$protein) || !setequal(R$protein, colnames(X))) {
    stop("cluster_enet did not produce exactly one coefficient per protein.", call. = FALSE)
  }
  setorder(R, -abs_beta_0to10, protein)
  R[, rank := seq_len(.N)]
  fwrite(R, out_file, sep = "\t")
  R[]
}

# ============================================================
# Protein ranking in 80% training sample
# ============================================================

rank_proteins_training_global_blup <- function(
  code,
  fold,
  Y,
  common,
  X,
  C_full,
  out_dir,
  maxit,
  overwrite = FALSE
) {

  out_file <- file.path(
    out_dir,
    paste0(
      "protein_ranking_fold",
      fold,
      ".tsv"
    )
  )

  if (
    file.exists(out_file) &&
    !overwrite
  ) {
    return(
      fread(out_file)
    )
  }

  cache <- load_training_cache(
    opt$out_root,
    fold
  )

  idx <- cache$idx_train

  ctx <- make_context(
    idx,
    common,
    X,
    C_full
  )

  Y_train <- Y[
    idx,
    ,
    drop = FALSE
  ]

  Y_res <- qr.resid(
    ctx$qrC,
    Y_train
  )

  XtY <- crossprod(
    ctx$X,
    Y_res
  )

  Z <- crossprod(
    cache$V,
    XtY
  )

  Z <- sweep(
    Z,
    1L,
    cache$s,
    "/"
  )

  Yperp <-
    crossprod(Y_res) -
    crossprod(Z)

  Yperp <- (
    Yperp +
    t(Yperp)
  ) / 2

  VY <-
    crossprod(Y_res) /
    ctx$n_eff

  fit <- fit_trivariate_spectral(
    Z = Z,
    Yperp = Yperp,
    lambda = cache$lambda,
    n_perp = cache$n_perp,
    n_eff = ctx$n_eff,
    VY = VY,
    maxit = maxit
  )

  spec <- list(
    V = cache$V,
    s = cache$s,
    lambda = cache$lambda,
    rank = cache$rank,
    denominator = cache$denominator
  )

  ranking <- protein_blups_from_fit(
    fit = fit,
    feature_spec = spec,
    Z = Z,
    protein_names = colnames(X)
  )

  ranking[
    ,
    `:=`(
      code = code,
      heldout_fold = fold
    )
  ]

  fwrite(
    ranking,
    out_file,
    sep = "\t"
  )

  ranking
}


# ============================================================
# Cluster-aware protein ranking in 80% training sample
# ============================================================
# For ranking only, each cluster is fit to the 0-10-year contrast using
# a univariate low-rank kernel REML. This is deliberate: tiny clusters
# cannot identify an unrestricted 3x3 protein covariance matrix, whereas
# the univariate fit directly targets the localization contrast and is
# defined even for singleton clusters. Protein coefficients are joint
# BLUPs within each cluster.
# ============================================================

rank_proteins_training_cluster_reml <- function(
  code,
  fold,
  Y,
  common,
  X,
  C_full,
  clusters,
  out_dir,
  maxit,
  rank_metric = "h2_obs",
  overwrite = FALSE
) {

  out_file <- file.path(out_dir, paste0("protein_ranking_fold", fold, ".tsv"))
  checkpoint_file <- file.path(out_dir, paste0("cluster_reml_training_effects_fold", fold, ".tsv"))

  if (file.exists(out_file) && !overwrite) return(fread(out_file))
  if (overwrite) {
    if (file.exists(out_file)) file.remove(out_file)
    if (file.exists(checkpoint_file)) file.remove(checkpoint_file)
  }

  idx <- which(FOLDS$fold != fold)
  ctx <- make_context(idx, common, X, C_full)
  y <- as.numeric(Y[idx, 3] - Y[idx, 1])
  y_res <- as.numeric(qr.resid(ctx$qrC, y))
  vy <- sum(y_res^2) / ctx$n_eff

  checkpoint <- if (file.exists(checkpoint_file)) fread(checkpoint_file) else NULL
  if (!is.null(checkpoint) && nrow(checkpoint)) {
    good_ids <- checkpoint[, .(n_rows = .N, expected = first(cluster_size)), by = cluster_id][n_rows == expected, cluster_id]
    checkpoint <- checkpoint[cluster_id %in% good_ids]
    fwrite(checkpoint, checkpoint_file, sep = "\t")
  }

  cluster_ids <- sort(unique(clusters$cluster_id))
  done <- if (is.null(checkpoint)) integer() else unique(checkpoint$cluster_id)

  for (cid in cluster_ids) {
    if (cid %in% done) next

    meta <- clusters[cluster_id == cid]
    proteins <- meta$protein
    j <- match(proteins, colnames(X))
    if (anyNA(j)) stop("Cluster proteins missing from X for cluster ", cid, call. = FALSE)
    Xc <- ctx$X[, j, drop = FALSE]

    rows <- tryCatch({
      spec <- positive_feature_eigensystem(
        X = Xc,
        qrC = ctx$qrC,
        denominator = ncol(Xc)
      )

      XtY <- as.numeric(crossprod(Xc, y_res))
      z <- as.numeric(crossprod(spec$V, XtY) / spec$s)
      yperp_ss <- max(0, sum(y_res^2) - sum(z^2))

      fit <- fit_univariate_spectral(
        z = z,
        yperp_ss = yperp_ss,
        lambda = spec$lambda,
        n_perp = ctx$n_eff - spec$rank,
        n_eff = ctx$n_eff,
        VY = vy,
        maxit = maxit
      )

      beta <- feature_blups_univariate(
        fit = fit,
        feature_spec = spec,
        z = z,
        feature_names = proteins
      )

      data.table(
        code = code,
        heldout_fold = fold,
        ranking_method = "cluster_reml",
        cluster_id = cid,
        cluster_size = meta$cluster_size,
        min_abs_r = meta$min_abs_r,
        mean_abs_r = meta$mean_abs_r,
        cluster_rank_metric = rank_metric,
        cluster_Vp_obs = fit$sigma_p2,
        cluster_Ve_obs = fit$sigma_e2,
        cluster_h2_obs = fit$h2_obs,
        cluster_nll = fit$nll,
        cluster_convergence = fit$convergence,
        cluster_error = NA_character_,
        protein = proteins,
        beta_0to10 = as.numeric(beta[proteins]),
        abs_beta_0to10 = abs(as.numeric(beta[proteins]))
      )
    }, error = function(e) {
      data.table(
        code = code,
        heldout_fold = fold,
        ranking_method = "cluster_reml",
        cluster_id = cid,
        cluster_size = meta$cluster_size,
        min_abs_r = meta$min_abs_r,
        mean_abs_r = meta$mean_abs_r,
        cluster_rank_metric = rank_metric,
        cluster_Vp_obs = NA_real_,
        cluster_Ve_obs = NA_real_,
        cluster_h2_obs = NA_real_,
        cluster_nll = NA_real_,
        cluster_convergence = NA_integer_,
        cluster_error = conditionMessage(e),
        protein = proteins,
        beta_0to10 = NA_real_,
        abs_beta_0to10 = NA_real_
      )
    })

    exists_nonempty <- file.exists(checkpoint_file) && is.finite(file.info(checkpoint_file)$size) && file.info(checkpoint_file)$size > 0
    fwrite(rows, checkpoint_file, sep = "\t", append = exists_nonempty, col.names = !exists_nonempty)

    if (cid %% 100L == 0L || cid == max(cluster_ids)) {
      message("Fold ", fold, ": cluster ", cid, "/", max(cluster_ids), " complete")
    }
  }

  R <- fread(checkpoint_file)
  setorder(R, cluster_id)
  R <- R[, .SD[.N], by = protein]

  cluster_scores <- unique(R[, .(
    cluster_id,
    cluster_size,
    cluster_Vp_obs,
    cluster_Ve_obs,
    cluster_h2_obs,
    cluster_error
  )])
  cluster_scores[, cluster_score := if (rank_metric == "h2_obs") cluster_h2_obs else cluster_Vp_obs]
  cluster_scores[, cluster_sort_score := fifelse(is.finite(cluster_score), cluster_score, -Inf)]
  setorder(cluster_scores, -cluster_sort_score, cluster_id)
  cluster_scores[, cluster_rank := seq_len(.N)]
  cluster_scores[, cluster_sort_score := NULL]

  R <- merge(
    R,
    cluster_scores[, .(cluster_id, cluster_score, cluster_rank)],
    by = "cluster_id",
    all.x = TRUE,
    sort = FALSE
  )
  R[, beta_sort_score := fifelse(is.finite(abs_beta_0to10), abs_beta_0to10, -Inf)]
  setorder(R, cluster_rank, -beta_sort_score, protein)
  R[, beta_sort_score := NULL]
  R[, within_cluster_rank := seq_len(.N), by = cluster_id]
  R[, rank := seq_len(.N)]

  if (nrow(R) != ncol(X) || anyDuplicated(R$protein) || !setequal(R$protein, colnames(X))) {
    stop("Cluster ranking did not produce exactly one row for every protein.", call. = FALSE)
  }

  fwrite(R, out_file, sep = "\t")
  fwrite(cluster_scores, file.path(out_dir, paste0("cluster_ranking_fold", fold, ".tsv")), sep = "\t")
  R[]
}

rank_proteins_training <- function(
  ranking_method,
  code,
  fold,
  Y,
  common,
  X,
  C_full,
  out_dir,
  maxit,
  clusters = NULL,
  cluster_rank_metric = "h2_obs",
  alpha_grid = ENET_ALPHA_GRID,
  inner_folds = opt$enet_inner_folds,
  enet_seed = opt$enet_seed,
  enet_thresh = opt$enet_thresh,
  enet_maxit = opt$enet_maxit,
  overwrite = FALSE
) {
  if (ranking_method == "global_blup") {
    ans <- rank_proteins_training_global_blup(
      code = code, fold = fold, Y = Y, common = common, X = X,
      C_full = C_full, out_dir = out_dir, maxit = maxit, overwrite = overwrite
    )
    if (!("ranking_method" %in% names(ans))) ans[, ranking_method := "global_blup"]
    return(ans[])
  }

  if (ranking_method == "global_enet") {
    return(rank_proteins_training_global_enet(
      code = code, fold = fold, Y = Y, common = common, X = X,
      C_full = C_full, out_dir = out_dir, maxit = maxit,
      alpha_grid = alpha_grid, inner_folds = inner_folds,
      enet_seed = enet_seed, enet_thresh = enet_thresh, enet_maxit = enet_maxit,
      overwrite = overwrite
    ))
  }

  if (ranking_method == "cluster_enet") {
    if (is.null(clusters)) stop("cluster_enet requires a protein-cluster assignment.", call. = FALSE)
    return(rank_proteins_training_cluster_enet(
      code = code, fold = fold, Y = Y, common = common, X = X,
      C_full = C_full, clusters = clusters, out_dir = out_dir, maxit = maxit,
      alpha_grid = alpha_grid, inner_folds = inner_folds,
      enet_seed = enet_seed, enet_thresh = enet_thresh, enet_maxit = enet_maxit,
      overwrite = overwrite
    ))
  }

  rank_proteins_training_cluster_reml(
    code = code, fold = fold, Y = Y, common = common, X = X,
    C_full = C_full, clusters = clusters, out_dir = out_dir, maxit = maxit,
    rank_metric = cluster_rank_metric, overwrite = overwrite
  )
}

# ============================================================
# Full-proteome REML in held-out 20%
# ============================================================
#
# This fit is NOT used as an individual fold denominator.
# Across the five folds, their mean Vp provides the stable empirical
# REML scale appropriate to the 20% evaluation sample size.
# ============================================================

fit_full_heldout <- function(
  code,
  fold,
  Y,
  common,
  X,
  C_full,
  out_dir,
  maxit,
  overwrite = FALSE
) {

  out_file <- file.path(
    out_dir,
    paste0(
      "full_proteome_heldout_fold",
      fold,
      ".tsv"
    )
  )

  if (
    file.exists(out_file) &&
    !overwrite
  ) {
    return(
      fread(out_file)
    )
  }

  cache <- load_heldout_cache(
    opt$out_root,
    fold
  )

  idx <- cache$idx_test

  ctx <- make_context(
    idx,
    common,
    X,
    C_full
  )

  Y_test <- Y[
    idx,
    ,
    drop = FALSE
  ]

  Y_res <- qr.resid(
    ctx$qrC,
    Y_test
  )

  XtY <- crossprod(
    ctx$X,
    Y_res
  )

  Z <- crossprod(
    cache$V,
    XtY
  )

  Z <- sweep(
    Z,
    1L,
    cache$s,
    "/"
  )

  Yperp <-
    crossprod(Y_res) -
    crossprod(Z)

  Yperp <- (
    Yperp +
    t(Yperp)
  ) / 2

  VY <-
    crossprod(Y_res) /
    ctx$n_eff

  fit <- fit_trivariate_spectral(
    Z = Z,
    Yperp = Yperp,
    lambda = cache$lambda,
    n_perp = cache$n_perp,
    n_eff = ctx$n_eff,
    VY = VY,
    maxit = maxit
  )

  ans <- data.table(
    code = code,
    fold = fold,
    N_test = length(idx),
    Vp_full_heldout_obs =
      Vp_0to10(
        fit$Sigma_p
      ),
    convergence = fit$convergence,
    nll = fit$nll
  )

  fwrite(
    ans,
    out_file,
    sep = "\t"
  )

  ans
}


# ============================================================
# Top-K REML in held-out 20%
# ============================================================

fit_topK_heldout <- function(
  code,
  fold,
  K,
  proteins,
  Y,
  common,
  X,
  C_full,
  Vp_full,
  out_dir,
  maxit,
  overwrite = FALSE
) {

  cache_dir <- file.path(
    out_dir,
    "topK_fit_cache"
  )

  dir.create(
    cache_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  out_file <- file.path(
    cache_dir,
    paste0(
      "fold",
      fold,
      ".K",
      K,
      ".tsv"
    )
  )

  if (
    file.exists(out_file) &&
    !overwrite
  ) {
    return(
      fread(out_file)
    )
  }

  idx_test <- which(
    FOLDS$fold == fold
  )

  ctx <- make_context(
    idx_test,
    common,
    X,
    C_full
  )

  j <- match(
    proteins,
    colnames(X)
  )

  if (anyNA(j)) {
    stop(
      "Selected proteins missing from matrix.",
      call. = FALSE
    )
  }

  Xk <- ctx$X[
    ,
    j,
    drop = FALSE
  ]

  result <- tryCatch(
    {

      spec <- positive_feature_eigensystem(
        X = Xk,
        qrC = ctx$qrC,
        denominator = K
      )

      ph <- make_spectral_phenotype(
        Y = Y[
          idx_test,
          ,
          drop = FALSE
        ],
        X = Xk,
        qrC = ctx$qrC,
        feature_spec = spec
      )

      fit <- fit_trivariate_spectral(
        Z = ph$Z,
        Yperp = ph$Yperp,
        lambda = spec$lambda,
        n_perp = ctx$n_eff - spec$rank,
        n_eff = ctx$n_eff,
        VY = ph$VY,
        maxit = maxit
      )

      vp <- Vp_0to10(
        fit$Sigma_p
      )

      data.table(
        code = code,
        fold = fold,
        K = K,
        N_test = length(idx_test),
        Vp_topK_obs = vp,
        Vp_full_obs = Vp_full,
        localization_ratio = vp / Vp_full,
        convergence = fit$convergence,
        nll = fit$nll,
        error = NA_character_
      )
    },
    error = function(e) {

      data.table(
        code = code,
        fold = fold,
        K = K,
        N_test = length(idx_test),
        Vp_topK_obs = NA_real_,
        Vp_full_obs = Vp_full,
        localization_ratio = NA_real_,
        convergence = NA_integer_,
        nll = NA_real_,
        error = conditionMessage(e)
      )
    }
  )

  fwrite(
    result,
    out_file,
    sep = "\t"
  )

  result
}


# ============================================================
# Uncertainty-aware monotonic localization curve
# ============================================================

make_weighted_curve <- function(
  fold_results,
  P
) {

  S <- fold_results[
    is.finite(localization_ratio_calibrated),
    .(
      n_folds = .N,
      mean_ratio = mean(localization_ratio_calibrated),
      sd_ratio =
        if (.N > 1L) {
          sd(localization_ratio_calibrated)
        } else {
          NA_real_
        }
    ),
    by = K
  ]

  S[
    ,
    se_ratio :=
      sd_ratio /
      sqrt(n_folds)
  ]

  # Inverse-variance weights. If a particular K has zero/undefined
  # fold-to-fold SE, use the median finite weight rather than allowing
  # it to dominate the curve.
  positive_se <- S$se_ratio[
    is.finite(S$se_ratio) &
    S$se_ratio > 0
  ]

  fallback_se <-
    if (length(positive_se)) {
      median(positive_se)
    } else {
      1
    }

  S[
    ,
    weight :=
      1 /
      pmax(
        fifelse(
          is.finite(se_ratio) &
          se_ratio > 0,
          se_ratio,
          fallback_se
        ),
        1e-6
      )^2
  ]

  # Structural endpoints constrain the latent curve to [0,1].
  anchors <- data.table(
    K = c(0L, P),
    n_folds = NA_integer_,
    mean_ratio = c(0, 1),
    sd_ratio = 0,
    se_ratio = 0,
    weight = 1e12
  )

  W <- rbind(
    S[
      K > 0 &
      K < P
    ],
    anchors,
    fill = TRUE
  )

  setorder(
    W,
    K
  )

  W[
    ,
    isotonic_ratio :=
      weighted_pava_increasing(
        mean_ratio,
        weight
      )
  ]

  W[
    ,
    isotonic_ratio :=
      pmin(
        1,
        pmax(
          0,
          isotonic_ratio
        )
      )
  ]

  W
}


P_at_threshold <- function(
  curve,
  threshold
) {

  x <- curve[
    K > 0 &
    is.finite(isotonic_ratio)
  ]

  hit <- which(
    x$isotonic_ratio >= threshold
  )

  if (!length(hit)) {
    return(NA_integer_)
  }

  as.integer(
    x$K[min(hit)]
  )
}


# ============================================================
# Fold bootstrap for P25/P50/P75/P90
# ============================================================

bootstrap_thresholds <- function(
  fold_results,
  P,
  B,
  seed
) {

  if (B <= 0L) {
    return(NULL)
  }

  folds <- sort(
    unique(
      fold_results$fold
    )
  )

  set.seed(seed)

  ans <- vector(
    "list",
    B
  )

  for (b in seq_len(B)) {

    draw <- sample(
      folds,
      length(folds),
      replace = TRUE
    )

    z <- rbindlist(
      lapply(
        seq_along(draw),
        function(i) {

          q <- copy(
            fold_results[
              fold == draw[i]
            ]
          )

          q[
            ,
            fold_boot :=
              i
          ]

          q
        }
      )
    )

    # Re-estimate the calibration denominator in every bootstrap
    # replicate from the same resampled held-out folds.
    cal <- unique(
      z[
        ,
        .(
          fold_boot,
          Vp_full_heldout_obs
        )
      ]
    )[
      is.finite(Vp_full_heldout_obs),
      mean(Vp_full_heldout_obs)
    ]

    z[
      ,
      localization_ratio_calibrated :=
        Vp_topK_obs /
        cal
    ]

    z[
      ,
      fold :=
        fold_boot
    ]

    curve <- make_weighted_curve(
      z,
      P
    )

    ans[[b]] <- data.table(
      bootstrap = b,
      calibration_denominator = cal,
      P25 = P_at_threshold(curve, .25),
      P50 = P_at_threshold(curve, .50),
      P75 = P_at_threshold(curve, .75),
      P90 = P_at_threshold(curve, .90)
    )
  }

  rbindlist(ans)
}


# ============================================================
# Internal sanity checks
# ============================================================

.test_S <- matrix(
  c(
    1.0, 0.2, 0.1,
    0.2, 0.8, 0.15,
    0.1, 0.15, 0.7
  ),
  3,
  3,
  byrow = TRUE
)

.test_par <- pack_covariance3(.test_S)

if (
  !is.numeric(.test_par) ||
  length(.test_par) != 6L ||
  !is.null(dim(.test_par))
) {
  stop(
    "Internal error: pack_covariance3() must return a numeric vector of length 6.",
    call. = FALSE
  )
}

.test_S2 <- unpack_covariance3(.test_par)

if (
  !identical(dim(.test_S2), c(3L, 3L))
) {
  stop(
    "Internal error: unpack_covariance3() must return a 3x3 matrix.",
    call. = FALSE
  )
}

if (
  max(
    abs(
      .test_S -
      .test_S2
    )
  ) > 1e-6
) {
  stop(
    "Internal error: pack/unpack covariance round-trip failed.",
    call. = FALSE
  )
}

if (
  length(contrast_0to10) != 3L ||
  !identical(
    as.numeric(contrast_0to10),
    c(-1, 0, 1)
  )
) {
  stop(
    "Internal error: invalid 0-10-year contrast.",
    call. = FALSE
  )
}

rm(
  .test_S,
  .test_par,
  .test_S2
)


# ============================================================
# Main
# ============================================================

assert_file(
  opt$cache_file,
  "common protein spectral cache"
)

common <- readRDS(
  opt$cache_file
)

protein_obj <- extract_protein_matrix(
  common
)

X <- protein_obj$X
P <- ncol(X)

fixed <- reconstruct_fixed_effect_design(
  common
)

FOLDS <- make_folds(
  common$eid,
  opt$n_folds,
  opt$fold_seed
)

did_prepare <- FALSE

if (isTRUE(opt$prepare_cache)) {
  build_training_caches(
    common = common, X = X, C_full = fixed$C, folds = FOLDS,
    out_root = opt$out_root, overwrite = opt$overwrite
  )
  cat("\nShared five-fold spectral caches are ready under:\n",
      file.path(opt$out_root, "_common_5fold_cache"), "\n", sep = "")
  did_prepare <- TRUE
}

if (isTRUE(opt$prepare_clusters)) {
  thresholds <- split_csv_double(opt$cluster_corr_thresholds)
  if (!length(thresholds)) thresholds <- opt$cluster_corr_threshold
  thresholds <- unique(thresholds)
  if (any(!is.finite(thresholds) | thresholds <= 0 | thresholds > 1)) {
    stop("All --cluster_corr_thresholds values must lie in (0,1].", call. = FALSE)
  }

  cluster_summaries <- vector("list", length(thresholds))
  for (ii in seq_along(thresholds)) {
    tt <- thresholds[ii]
    build_protein_clusters(
      X = X,
      out_root = opt$out_root,
      threshold = tt,
      linkage = opt$cluster_linkage,
      max_n = opt$cluster_max_n,
      seed = opt$cluster_seed,
      overwrite = opt$overwrite
    )
    cluster_summaries[[ii]] <- fread(cluster_summary_path(opt$out_root, opt$cluster_linkage, tt))
  }

  comparison <- rbindlist(cluster_summaries, fill = TRUE)
  setorder(comparison, corr_threshold)
  comparison_file <- file.path(
    cluster_cache_dir(opt$out_root),
    paste0("protein_cluster_threshold_comparison_", opt$cluster_linkage, ".tsv")
  )
  fwrite(comparison, comparison_file, sep = "\t")
  cat("\nCluster-threshold comparison:\n")
  print(comparison)
  cat("\nProtein clusters are ready under:\n",
      cluster_cache_dir(opt$out_root), "\n",
      "Comparison table: ", comparison_file, "\n", sep = "")
  did_prepare <- TRUE
}

if (did_prepare) quit(save = "no", status = 0)


# Require all shared phenotype-independent caches before a disease job.
for (f in seq_len(opt$n_folds)) {

  if (opt$ranking_method %in% c("global_blup", "global_enet", "cluster_enet")) {
    assert_file(
      training_cache_path(
        opt$out_root,
        f
      ),
      paste0(
        "shared 80% training spectral cache for fold ",
        f
      )
    )
  }

  assert_file(
    heldout_cache_path(
      opt$out_root,
      f
    ),
    paste0(
      "shared 20% held-out full-proteome spectral cache for fold ",
      f
    )
  )
}


CLUSTERS <- NULL
if (opt$ranking_method %in% c("cluster_enet", "cluster_reml")) {
  CLUSTERS <- load_protein_clusters(
    X = X,
    out_root = opt$out_root,
    linkage = opt$cluster_linkage,
    threshold = opt$cluster_corr_threshold,
    cluster_file = opt$cluster_file
  )
}

if (opt$ranking_method %in% c("global_enet", "cluster_enet") && !requireNamespace("glmnet", quietly = TRUE)) {
  stop("Ranking method ", opt$ranking_method, " requires the R package 'glmnet'.", call. = FALSE)
}


disease_run_dir <- file.path(
  BASE,
  opt$code,
  paste0(
    opt$code,
    "_incident_whiteBritish_nonrel"
  )
)

if (!nzchar(opt$sample_table)) {
  opt$sample_table <- file.path(
    BASE,
    "complete_icd_audit",
    "per_icd",
    opt$code,
    "integrated_sample_information.tsv"
  )
}

out_dir <- file.path(
  opt$out_root,
  RUN_TAG,
  opt$code
)

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

if (!is.null(CLUSTERS)) {
  fwrite(CLUSTERS, file.path(out_dir, "cluster_assignment_used.tsv"), sep = "\t")
}

Y <- build_disease_Ycum(
  code = opt$code,
  common_eid = as.character(common$eid),
  sample_table = opt$sample_table,
  phenotype_functions_file = opt$phenotype_functions_file,
  phecodex_map = opt$phecodex_map,
  first_occurrence_rds = opt$first_occurrence_rds,
  phenotype_out_dir = file.path(
    out_dir,
    "phenotype_cache"
  )
)


# One stable full-sample denominator.
full <- fit_full_sample(
  Y,
  common,
  opt$maxit
)

if (
  !is.finite(full$Vp_full) ||
  full$Vp_full <= 0
) {
  stop(
    "Full-sample Vp_0to10 is not positive: ",
    full$Vp_full,
    call. = FALSE
  )
}

fwrite(
  data.table(
    code = opt$code,
    ranking_method = opt$ranking_method,
    run_tag = RUN_TAG,
    N_full = common$N,
    P_total = P,
    Vp_full_0to10_obs = full$Vp_full,
    phenotype_definition = "target_prevalent_only",
    convergence = full$fit$convergence,
    nll = full$fit$nll
  ),
  file.path(
    out_dir,
    "full_sample_denominator.tsv"
  ),
  sep = "\t"
)


# ------------------------------------------------------------
# Five held-out full-proteome fits: small-sample calibration
# ------------------------------------------------------------

FULL_HELDOUT <- rbindlist(
  lapply(
    seq_len(opt$n_folds),
    function(f) {

      fit_full_heldout(
        code = opt$code,
        fold = f,
        Y = Y,
        common = common,
        X = X,
        C_full = fixed$C,
        out_dir = out_dir,
        maxit = opt$maxit,
        overwrite = opt$overwrite
      )
    }
  ),
  fill = TRUE
)

FULL_HELDOUT[
  ,
  ratio_to_full_sample :=
    Vp_full_heldout_obs /
    full$Vp_full
]

calibration_denominator <- FULL_HELDOUT[
  is.finite(Vp_full_heldout_obs),
  mean(Vp_full_heldout_obs)
]

calibration_factor <- calibration_denominator /
  full$Vp_full

if (
  !is.finite(calibration_denominator) ||
  calibration_denominator <= 0
) {
  stop(
    "Held-out full-proteome calibration denominator is not positive.",
    call. = FALSE
  )
}

fwrite(
  FULL_HELDOUT,
  file.path(
    out_dir,
    "full_proteome_heldout_fits.tsv"
  ),
  sep = "\t"
)

fwrite(
  data.table(
    code = opt$code,
    ranking_method = opt$ranking_method,
    run_tag = RUN_TAG,
    phenotype_definition = "target_prevalent_only",
    Vp_full_sample_obs = full$Vp_full,
    mean_Vp_full_heldout_obs = calibration_denominator,
    calibration_factor_heldout_vs_full =
      calibration_factor,
    sd_Vp_full_heldout_obs =
      sd(
        FULL_HELDOUT$Vp_full_heldout_obs,
        na.rm = TRUE
      ),
    min_ratio_to_full_sample =
      min(
        FULL_HELDOUT$ratio_to_full_sample,
        na.rm = TRUE
      ),
    max_ratio_to_full_sample =
      max(
        FULL_HELDOUT$ratio_to_full_sample,
        na.rm = TRUE
      )
  ),
  file.path(
    out_dir,
    "localization_calibration.tsv"
  ),
  sep = "\t"
)


K_values <- sort(
  unique(
    split_csv_integer(
      opt$K_values
    )
  )
)

K_values <- K_values[
  K_values < P
]


rows <- list()
rr <- 0L

for (f in seq_len(opt$n_folds)) {

  message(
    "\n===== Fold ",
    f,
    "/",
    opt$n_folds,
    ": 80% ranking -> 20% evaluation ====="
  )

  ranking <- rank_proteins_training(
    ranking_method = opt$ranking_method,
    code = opt$code,
    fold = f,
    Y = Y,
    common = common,
    X = X,
    C_full = fixed$C,
    out_dir = out_dir,
    maxit = opt$maxit,
    clusters = CLUSTERS,
    cluster_rank_metric = opt$cluster_rank_metric,
    alpha_grid = ENET_ALPHA_GRID,
    inner_folds = opt$enet_inner_folds,
    enet_seed = opt$enet_seed,
    enet_thresh = opt$enet_thresh,
    enet_maxit = opt$enet_maxit,
    overwrite = opt$overwrite
  )

  for (K in K_values) {

    selected <- ranking[
      rank <= K,
      protein
    ]

    z <- fit_topK_heldout(
      code = opt$code,
      fold = f,
      K = K,
      proteins = selected,
      Y = Y,
      common = common,
      X = X,
      C_full = fixed$C,
      Vp_full = full$Vp_full,
      out_dir = out_dir,
      maxit = opt$maxit,
      overwrite = opt$overwrite
    )

    rr <- rr + 1L
    rows[[rr]] <- z

    message(
      "Fold ",
      f,
      " K=",
      K,
      ": raw ratio=",
      signif(
        z$localization_ratio[1],
        4
      )
    )
  }
}


FOLD_RESULTS <- rbindlist(
  rows,
  fill = TRUE
)
FOLD_RESULTS[, `:=`(ranking_method = opt$ranking_method, run_tag = RUN_TAG)]

FOLD_RESULTS <- merge(
  FOLD_RESULTS,
  FULL_HELDOUT[
    ,
    .(
      fold,
      Vp_full_heldout_obs,
      ratio_full_heldout_to_full_sample =
        ratio_to_full_sample
    )
  ],
  by = "fold",
  all.x = TRUE,
  sort = FALSE
)

# Keep the former full-sample-normalized quantity for diagnostics.
FOLD_RESULTS[
  ,
  localization_ratio_full_sample :=
    Vp_topK_obs /
    full$Vp_full
]

# PRIMARY localization ratio: all folds share the mean 20%-sample
# full-proteome REML scale. This avoids noisy individual denominators
# while correcting the systematic small-sample REML scale shift.
FOLD_RESULTS[
  ,
  localization_ratio_calibrated :=
    Vp_topK_obs /
    calibration_denominator
]

fwrite(
  FOLD_RESULTS,
  file.path(
    out_dir,
    "localization_fold_results.tsv"
  ),
  sep = "\t"
)


CURVE <- make_weighted_curve(
  FOLD_RESULTS,
  P
)

CURVE[
  ,
  `:=`(
    code = opt$code,
    ranking_method = opt$ranking_method,
    run_tag = RUN_TAG,
    phenotype_definition = "target_prevalent_only",
    P_total = P,
    Vp_full_0to10_obs =
      full$Vp_full,
    Vp_full_heldout_mean_obs =
      calibration_denominator,
    calibration_factor =
      calibration_factor
  )
]

fwrite(
  CURVE,
  file.path(
    out_dir,
    "localization_curve.tsv"
  ),
  sep = "\t"
)


SUMMARY <- data.table(
  code = opt$code,
  ranking_method = opt$ranking_method,
  run_tag = RUN_TAG,
  cluster_linkage = if (opt$ranking_method %in% c("cluster_enet", "cluster_reml")) opt$cluster_linkage else NA_character_,
  cluster_corr_threshold = if (opt$ranking_method %in% c("cluster_enet", "cluster_reml")) opt$cluster_corr_threshold else NA_real_,
  cluster_rank_metric = if (opt$ranking_method == "cluster_reml") opt$cluster_rank_metric else NA_character_,
  phenotype_definition = "target_prevalent_only",
  P_total = P,
  Vp_full_0to10_obs = full$Vp_full,
  Vp_full_heldout_mean_obs = calibration_denominator,
  calibration_factor = calibration_factor,
  P25 = P_at_threshold(CURVE, .25),
  P50 = P_at_threshold(CURVE, .50),
  P75 = P_at_threshold(CURVE, .75),
  P90 = P_at_threshold(CURVE, .90)
)

if (opt$ranking_method %in% c("global_enet", "cluster_enet")) {
  tuning_files <- file.path(out_dir, paste0("enet_alpha_tuning_fold", seq_len(opt$n_folds), ".tsv"))
  tuning_tabs <- lapply(tuning_files, function(ff) if (file.exists(ff)) fread(ff) else NULL)
  tuning_tabs <- Filter(Negate(is.null), tuning_tabs)
  if (length(tuning_tabs)) {
    TT <- rbindlist(tuning_tabs, fill = TRUE)
    SEL <- TT[selected == TRUE]
    if (nrow(SEL)) {
      SUMMARY[, `:=`(
        alpha_global_mean = mean(SEL$alpha, na.rm = TRUE),
        alpha_global_median = median(SEL$alpha, na.rm = TRUE),
        ridge_unscaled_mean = mean(SEL$ridge_unscaled, na.rm = TRUE),
        Vp_train_obs_mean = mean(SEL$Vp_train_obs, na.rm = TRUE),
        Ve_train_obs_mean = mean(SEL$Ve_train_obs, na.rm = TRUE)
      )]
    }
  }
}

SUMMARY[
  ,
  `:=`(
    P25_fraction_total = P25 / P_total,
    P50_fraction_total = P50 / P_total,
    P75_fraction_total = P75 / P_total,
    P90_fraction_total = P90 / P_total
  )
]


BOOT <- bootstrap_thresholds(
  FOLD_RESULTS,
  P,
  opt$bootstrap_reps,
  opt$fold_seed +
    sum(
      utf8ToInt(
        opt$code
      )
    )
)

if (!is.null(BOOT)) {

  fwrite(
    BOOT,
    file.path(
      out_dir,
      "localization_fold_bootstrap.tsv"
    ),
    sep = "\t"
  )

  for (nm in c(
    "P25",
    "P50",
    "P75",
    "P90"
  )) {

    vals <- BOOT[[nm]]

    vals <- vals[
      is.finite(vals)
    ]

    SUMMARY[
      ,
      (paste0(
        nm,
        "_bootstrap_low"
      )) :=
        if (length(vals)) {
          as.numeric(
            quantile(
              vals,
              .025
            )
          )
        } else {
          NA_real_
        }
    ]

    SUMMARY[
      ,
      (paste0(
        nm,
        "_bootstrap_high"
      )) :=
        if (length(vals)) {
          as.numeric(
            quantile(
              vals,
              .975
            )
          )
        } else {
          NA_real_
        }
    ]
  }
}


fwrite(
  SUMMARY,
  file.path(
    out_dir,
    "localization_summary.tsv"
  ),
  sep = "\t"
)


cat(
  "\n============================================================\n",
  "5-FOLD PROTEOMIC LOCALIZATION COMPLETE [", RUN_TAG, "]: ",
  opt$code,
  "\n",
  "============================================================\n",
  sep = ""
)

cat(
  "Full-sample Vp_0to10 observed = ",
  signif(
    full$Vp_full,
    6
  ),
  "\n\n",
  sep = ""
)

print(
  SUMMARY
)

cat(
  "Mean held-out full-proteome Vp = ",
  signif(
    calibration_denominator,
    6
  ),
  "\nCalibration factor (held-out/full sample) = ",
  signif(
    calibration_factor,
    4
  ),
  "\n\n",
  sep = ""
)

cat(
  "\nCalibrated uncertainty-aware localization curve:\n"
)

print(
  CURVE[
    ,
    .(
      K,
      n_folds,
      mean_ratio,
      se_ratio,
      isotonic_ratio
    )
  ]
)
