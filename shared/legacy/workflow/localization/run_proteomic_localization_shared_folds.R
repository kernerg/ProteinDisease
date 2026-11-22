#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(optparse)
})

# NOTE: This is the historical target-prevalent-only localization model with
# one deliberately small I/O extension: --fold_map_file. The statistical
# model, ranking, held-out REML, isotonic regularization and bootstrap logic
# are unchanged.

# ============================================================
# 5-FOLD PROTEOMIC LOCALIZATION
# ============================================================
#
# Proteomic localization:
#   number of empirically prioritized measured proteins sufficient
#   to recapitulate a specified fraction of the prospective
#   protein-associated disease component captured by the full proteome.
#
# For each of five folds:
#   - rank proteins using trivariate protein BLUPs in the other 80%;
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

LEGACY_BASE <- Sys.getenv("PROTEINDISEASE_PAPER_LEGACY_GCTA_ROOT", unset=file.path(Sys.getenv("PD_AUXILIARY_RESULTS_ROOT"), "backup/reml/GCTA"))
RESULTS_BASE <- Sys.getenv("PROTEINDISEASE_PAPER_RESULTS_ROOT", unset=file.path(Sys.getenv("PD_AUXILIARY_RESULTS_ROOT"), "backup/ProteinDisease_Paper"))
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
        "--prepare_cache",
        action = "store_true",
        default = FALSE,
        help = "Build the five phenotype-independent 80% training spectral caches and exit."
      ),

      make_option(
        "--cache_file",
        type = "character",
        default = file.path(
          LEGACY_BASE,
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
          RESULTS_BASE,
          "Localization", "primary", "full_proteome"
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
        "--fold_map_file",
        type = "character",
        default = "",
        help = "Optional shared TSV with eid and fold columns. If provided, these folds are used exactly instead of regenerating them."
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

  # Scale mean likelihood and raw Cholesky off-diagonal steps to avoid
  # stopping at an unchanged start for small, correlated binary traits.
  parscale <- rep(c(1,sqrt(max(VY[2,2],1e-8)),1,
                    sqrt(max(VY[3,3],1e-8)),sqrt(max(VY[3,3],1e-8)),1),2)
  initial_nll <- vapply(starts,nll,numeric(1))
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
            maxit = maxit, parscale=parscale, fnscale=n_eff, ndeps=rep(1e-5,length(st))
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
  message("Trivariate fit: initial best NLL=",signif(min(initial_nll),8),
          "; final NLL=",signif(fit$value,8),"; convergence=",fit$convergence)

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
    all_start_nll = vals,
    initial_start_nll = initial_nll
  )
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
# Protein ranking in 80% training sample
# ============================================================

rank_proteins_training <- function(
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

if (nzchar(opt$fold_map_file)) {
  assert_file(opt$fold_map_file, "shared fold map")
  shared_folds <- fread(opt$fold_map_file, colClasses = list(character = "eid", integer = "fold"))
  if (!all(c("eid", "fold") %in% names(shared_folds))) {
    stop("Shared fold map must contain eid and fold columns.", call. = FALSE)
  }
  if (anyDuplicated(shared_folds$eid)) {
    stop("Shared fold map contains duplicate EIDs.", call. = FALSE)
  }
  jj <- match(as.character(common$eid), shared_folds$eid)
  if (anyNA(jj)) {
    stop("Some localization participants are absent from the shared fold map.", call. = FALSE)
  }
  FOLDS <- data.table(
    eid = as.character(common$eid),
    fold = as.integer(shared_folds$fold[jj])
  )
  if (!all(FOLDS$fold %in% seq_len(opt$n_folds))) {
    stop("Shared fold map contains fold labels outside 1..n_folds.", call. = FALSE)
  }
} else {
  FOLDS <- make_folds(
    common$eid,
    opt$n_folds,
    opt$fold_seed
  )
}

if (isTRUE(opt$prepare_cache)) {

  build_training_caches(
    common = common,
    X = X,
    C_full = fixed$C,
    folds = FOLDS,
    out_root = opt$out_root,
    overwrite = opt$overwrite
  )

  cat(
    "\nFive 80% training spectral caches are ready under:\n",
    file.path(
      opt$out_root,
      "_common_5fold_cache"
    ),
    "\n",
    sep = ""
  )

  quit(
    save = "no",
    status = 0
  )
}


# Require all shared phenotype-independent caches before a disease job.
for (f in seq_len(opt$n_folds)) {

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


disease_run_dir <- file.path(
  LEGACY_BASE,
  opt$code,
  paste0(
    opt$code,
    "_incident_whiteBritish_nonrel"
  )
)

if (!nzchar(opt$sample_table)) {
  opt$sample_table <- file.path(
    LEGACY_BASE,
    "complete_icd_audit",
    "per_icd",
    opt$code,
    "integrated_sample_information.tsv"
  )
}

out_dir <- file.path(
  opt$out_root,
  opt$code
)

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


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
  "5-FOLD PROTEOMIC LOCALIZATION COMPLETE: ",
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
