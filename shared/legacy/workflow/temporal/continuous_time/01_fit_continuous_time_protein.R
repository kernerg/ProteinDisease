#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(optparse)
})

# ============================================================
# Continuous-time random-regression REML for prospective
# protein-associated disease architecture
# ============================================================
#
# PURPOSE
# -------
# Test whether the protein effects associated with prospective
# disease change systematically with time to diagnosis.
#
# We retain the full-population construction of the existing
# temporal pipeline, but use several prospective incidence
# intervals only as observations along a continuous time axis.
#
# For interval k with midpoint t_k, the LIABILITY-SCALE effect
# of protein p is modeled as
#
#   beta_p(t_k) = beta_p,0 + t_k * beta_p,T
#
# with
#
#   [ beta_p,0 ]     1     [ sigma0^2   sigma0T ].
#   [ beta_p,T ] ~ N(- *   [ sigma0T   sigmaT^2 ])
#                    P
#
# Thus:
#
#   sigma0^2  = variance of the time-stable / midpoint effects
#   sigmaT^2  = variance of protein x time slopes
#   sigma0T   = covariance of midpoint effects and time slopes
#
# The formal temporal-remodeling test compares:
#
#   H0: beta_p(t) = beta_p,0
#
# against
#
#   H1: beta_p(t) = beta_p,0 + t beta_p,T.
#
# H1 has two additional protein covariance parameters
# (sigma0T and sigmaT^2). Because sigmaT^2 is on a boundary,
# the asymptotic LRT is non-standard. Following the requested
# conservative approach, the PRIMARY reported P value uses:
#
#   LRT ~ chi-square(df = 2).
#
# No bootstrap is required.
#
# IMPORTANT LIABILITY-SCALE DETAIL
# --------------------------------
# Interval-specific observed -> liability transformations have
# different scaling constants. A time trend fitted directly on
# observed-scale protein effects could therefore reflect only
# those changing scales.
#
# If
#
#   beta_L,k = sqrt(scale_k) * beta_obs,k,
#
# then
#
#   beta_obs,k =
#     (1 / sqrt(scale_k)) *
#     (beta_0 + t_k beta_T).
#
# Therefore the protein covariance fitted on the OBSERVED binary
# interval phenotypes is constrained as
#
#   Sigma_P,obs = B Omega_P B'
#
# where row k of B is
#
#   (1 / sqrt(scale_k)) * [1, t_k].
#
# Omega_P is consequently interpreted on the LIABILITY scale.
#
# The residual covariance across intervals is left unrestricted.
#
# DEFAULT INTERVALS
# -----------------
# Cumulative boundaries:
#
#   0, 2, 4, 6, 8, 10 years
#
# Prospective interval phenotypes:
#
#   C2-C0, C4-C2, C6-C4, C8-C6, C10-C8.
#
# The default time coordinate is midpoint-centered at 5 years
# and divided by 5:
#
#   midpoint years: 1, 3, 5, 7, 9
#   t:            -0.8,-0.4,0,0.4,0.8
#
# Hence beta_0 is the protein effect at 5 years and beta_T is
# the change per 5 prospective years.
#
# This script reuses the SAME common protein spectral cache and
# cohort/covariate projection as the existing trivariate model.
# ============================================================


# ============================================================
# 1. Arguments
# ============================================================

BASE <- Sys.getenv("PROTEINDISEASE_PAPER_LEGACY_GCTA_ROOT", unset=file.path(Sys.getenv("PD_AUXILIARY_RESULTS_ROOT"), "backup/reml/GCTA"))
UKB  <- Sys.getenv("PROTEINDISEASE_PAPER_LEGACY_UKB_ROOT", unset=Sys.getenv("PD_UKB_ROOT"))

opt <- parse_args(
  OptionParser(
    option_list = list(

      make_option(
        "--code",
        type = "character",
        default = "E11"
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
        "--sample_table",
        type = "character",
        default = ""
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
        "--functions_file",
        type = "character",
        default = file.path(
          UKB,
          "scripts/GCTA_pipeline_temporal",
          "01_simulation_functions.R"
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
        "--out_dir",
        type = "character",
        default = file.path(
          BASE,
          "temporal_continuous_time_protein_REML_target_prevalent_only"
        )
      ),

      make_option(
        "--boundaries",
        type = "character",
        default = "0,2,4,6,8,10",
        help =
          "Prospective cumulative boundaries in years; must start at 0 and end at 10"
      ),

      make_option(
        "--time_center",
        type = "double",
        default = 5,
        help =
          "Center, in years, for the continuous time coordinate"
      ),

      make_option(
        "--time_scale",
        type = "double",
        default = 5,
        help =
          "Scale, in years, for the continuous time coordinate"
      ),

      make_option(
        "--year_days",
        type = "double",
        default = 365.25
      ),

      make_option(
        "--maxit",
        type = "integer",
        default = 700L
      ),

      make_option(
        "--profile_slope_ratios",
        type = "character",
        default = "0.0005,0.002,0.005,0.01,0.02,0.05,0.1,0.2,0.4,0.8,1.5,3",
        help =
          "Comma-separated grid for sigmaT^2/sigma0^2 in the profile-likelihood search"
      ),

      make_option(
        "--profile_rhos",
        type = "character",
        default = "-0.95,-0.8,-0.6,-0.4,-0.2,0,0.2,0.4,0.6,0.8,0.95",
        help =
          "Comma-separated grid for correlation between midpoint and time-slope effects"
      ),

      make_option(
        "--n_refine",
        type = "integer",
        default = 8L,
        help =
          "Number of best profile-grid points used to initialize unrestricted nlminb refinements"
      ),

      make_option(
        "--profile_maxit",
        type = "integer",
        default = 1200L,
        help =
          "Maximum nlminb iterations for each fixed-(ratio,rho) profile fit"
      ),

      make_option(
        "--block_max_cycles",
        type = "integer",
        default = 30L,
        help =
          "Maximum alternating protein/nuisance optimization cycles per selected profile basin"
      ),

      make_option(
        "--block_tol",
        type = "double",
        default = 1e-7,
        help =
          "Stop block optimization when NLL improvement across a full cycle is smaller than this"
      )
    )
  )
)


# ============================================================
# 2. Helpers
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


safe_inverse <- function(x) {

  x <- (
    x +
    t(x)
  ) / 2

  tryCatch(
    solve(x),
    error = function(e) {

      ee <- eigen(
        x,
        symmetric = TRUE
      )

      tol <-
        max(abs(ee$values)) *
        length(ee$values) *
        .Machine$double.eps

      inv <- ifelse(
        ee$values > tol,
        1 / ee$values,
        0
      )

      ee$vectors %*%
        diag(inv) %*%
        t(ee$vectors)
    }
  )
}


parse_boundaries <- function(x) {

  b <- as.numeric(
    trimws(
      strsplit(
        x,
        ",",
        fixed = TRUE
      )[[1]]
    )
  )

  if (
    length(b) < 4L ||
    any(!is.finite(b)) ||
    any(diff(b) <= 0)
  ) {
    stop(
      "--boundaries must be an increasing numeric list with at least 4 values",
      call. = FALSE
    )
  }

  if (
    abs(b[1]) > 1e-12 ||
    abs(tail(b, 1) - 10) > 1e-12
  ) {
    stop(
      "For consistency with the present prospective design, ",
      "--boundaries must start at 0 and end at 10 years.",
      call. = FALSE
    )
  }

  b
}


parse_numeric_grid <- function(
  x,
  label,
  positive = FALSE,
  rho = FALSE
) {

  z <- as.numeric(
    trimws(
      strsplit(
        x,
        ",",
        fixed = TRUE
      )[[1]]
    )
  )

  if (
    !length(z) ||
    any(!is.finite(z))
  ) {
    stop(
      "Invalid ",
      label,
      " grid",
      call. = FALSE
    )
  }

  if (
    positive &&
    any(z <= 0)
  ) {
    stop(
      label,
      " values must all be > 0",
      call. = FALSE
    )
  }

  if (
    rho &&
    any(abs(z) >= 1)
  ) {
    stop(
      label,
      " values must all lie strictly between -1 and 1",
      call. = FALSE
    )
  }

  sort(
    unique(z)
  )
}


# Stable covariance parameterization for the unrestricted
# continuous-time protein component:
#
#   a = log(sigma0^2)
#   b = log(sigmaT^2 / sigma0^2)
#   z = atanh(rho)
#
# so:
#
#   sigma0^2 = exp(a)
#   sigmaT^2 = sigma0^2 * exp(b)
#   rho       = tanh(z)
#
# The lower Cholesky factor is constructed analytically, avoiding
# any numerical chol() call near the boundary.
omega_from_abrhoz <- function(
  a,
  b,
  z
) {

  sigma0_sq <- exp(a)

  ratio <- exp(b)

  sigmaT_sq <-
    sigma0_sq *
    ratio

  rho <- tanh(z)

  sigma0T <-
    rho *
    sqrt(
      sigma0_sq *
      sigmaT_sq
    )

  Omega <- matrix(
    c(
      sigma0_sq,
      sigma0T,
      sigma0T,
      sigmaT_sq
    ),
    2,
    2,
    byrow = TRUE
  )

  L <- matrix(
    c(
      sqrt(sigma0_sq),
      0,
      rho *
        sqrt(sigmaT_sq),
      sqrt(
        sigmaT_sq *
        pmax(
          1-rho^2,
          1e-14
        )
      )
    ),
    2,
    2,
    byrow = TRUE
  )

  list(
    Omega =
      Omega,

    L =
      L,

    sigma0_sq =
      sigma0_sq,

    sigma0T =
      sigma0T,

    sigmaT_sq =
      sigmaT_sq,

    ratio =
      ratio,

    rho =
      rho
  )
}


# General K x K covariance parameterized by a lower Cholesky.
#
# Diagonal parameters are stored on the log scale.
unpack_covariance_K <- function(
  par,
  K
) {

  L <- matrix(
    0,
    K,
    K
  )

  pos <- 1L

  for (i in seq_len(K)) {
    for (j in seq_len(i)) {

      if (i == j) {
        L[i,j] <- exp(
          par[pos]
        )
      } else {
        L[i,j] <- par[pos]
      }

      pos <- pos + 1L
    }
  }

  tcrossprod(L)
}


pack_covariance_K <- function(S) {

  S <- (
    S +
    t(S)
  ) / 2

  K <- nrow(S)

  ridge <-
    max(
      diag(S),
      1e-8
    ) *
    1e-8

  L <- t(
    chol(
      S +
        diag(
          ridge,
          K
        )
    )
  )

  out <- numeric(
    K *
      (K+1L) /
      2L
  )

  pos <- 1L

  for (i in seq_len(K)) {
    for (j in seq_len(i)) {

      out[pos] <-
        if (i == j) {
          log(
            pmax(
              L[i,j],
              1e-12
            )
          )
        } else {
          L[i,j]
        }

      pos <- pos + 1L
    }
  }

  out
}


unpack_omega2 <- function(par) {

  L <- matrix(
    c(
      exp(par[1]), 0,
      par[2], exp(par[3])
    ),
    2,
    2,
    byrow = TRUE
  )

  tcrossprod(L)
}


# Return the lower-Cholesky factor directly from the unconstrained
# parameterization. This is numerically safer than reconstructing
# Omega = L L' and then calling chol(Omega) again, especially near
# the boundary where sigmaT^2 can be extremely small.
unpack_omega2_chol <- function(par) {

  matrix(
    c(
      exp(par[1]), 0,
      par[2], exp(par[3])
    ),
    2,
    2,
    byrow = TRUE
  )
}


pack_omega2 <- function(S) {

  S <- (
    S +
    t(S)
  ) / 2

  ridge <-
    max(
      diag(S),
      1e-8
    ) *
    1e-8

  L <- t(
    chol(
      S +
        diag(
          ridge,
          2
        )
    )
  )

  c(
    log(
      pmax(
        L[1,1],
        1e-12
      )
    ),
    L[2,1],
    log(
      pmax(
        L[2,2],
        1e-12
      )
    )
  )
}


# ============================================================
# 3. Low-rank likelihood
# ============================================================
#
# In protein eigendirection j:
#
#   A_j = Sigma_E + lambda_j C C'
#
# where:
#
#   C = B L_Omega                  under H1
#   C = b0 sqrt(sigma0^2)          under H0.
#
# Because C has only 1 or 2 columns, the matrix determinant
# lemma and Woodbury identity reduce the repeated spectral
# calculations to 1 x 1 or 2 x 2 operations, even though the
# interval residual covariance is unrestricted K x K.
# ============================================================

spectral_nll_lowrank <- function(
  Y_res,
  Z,
  Yperp,
  lambda,
  n_perp,
  Sigma_e,
  C
) {

  K <- ncol(
    Y_res
  )

  detE <- determinant(
    Sigma_e,
    logarithm = TRUE
  )

  if (
    detE$sign <= 0 ||
    !is.finite(
      as.numeric(
        detE$modulus
      )
    )
  ) {
    return(1e100)
  }

  logdetE <- as.numeric(
    detE$modulus
  )

  Sei <- tryCatch(
    solve(
      Sigma_e
    ),
    error = function(e) NULL
  )

  if (is.null(Sei)) {
    return(1e100)
  }

  # Orthogonal residual space.
  quad_perp <- sum(
    Yperp *
    t(Sei)
  )

  # Protein-space base quadratic:
  # z_j' Sigma_e^-1 z_j.
  ZSei <- Z %*%
    Sei

  base_quad <- rowSums(
    ZSei *
    Z
  )

  q <- ncol(C)

  if (q == 1L) {

    h <- as.numeric(
      crossprod(
        C,
        Sei %*% C
      )
    )

    v <- as.numeric(
      ZSei %*% C
    )

    m <- 1 +
      lambda *
      h

    if (
      any(!is.finite(m)) ||
      any(m <= 0)
    ) {
      return(1e100)
    }

    logdet_spec <-
      logdetE +
      log(m)

    quad_spec <-
      base_quad -
      lambda *
      v^2 /
      m

  } else if (q == 2L) {

    H <- crossprod(
      C,
      Sei %*% C
    )

    H <- (
      H +
      t(H)
    ) / 2

    V <- ZSei %*%
      C

    m11 <- 1 +
      lambda *
      H[1,1]

    m12 <-
      lambda *
      H[1,2]

    m22 <- 1 +
      lambda *
      H[2,2]

    detM <-
      m11*m22 -
      m12^2

    if (
      any(!is.finite(detM)) ||
      any(detM <= 0)
    ) {
      return(1e100)
    }

    correction <-
      lambda *
      (
        m22 * V[,1]^2 -
        2*m12 * V[,1]*V[,2] +
        m11 * V[,2]^2
      ) /
      detM

    logdet_spec <-
      logdetE +
      log(detM)

    quad_spec <-
      base_quad -
      correction

  } else {
    stop(
      "Internal error: C must have 1 or 2 columns"
    )
  }

  value <- 0.5 * (
    n_perp * logdetE +
    sum(logdet_spec) +
    quad_perp +
    sum(quad_spec) +
    K *
      (
        n_perp +
        length(lambda)
      ) *
      log(2*pi)
  )

  if (!is.finite(value)) {
    return(1e100)
  }

  value
}


# ============================================================
# 4. Fit H0 and H1
# ============================================================

fit_null_model <- function(
  Y,
  common,
  B,
  maxit = 700L
) {

  K <- ncol(Y)

  Y_res <- qr.resid(
    common$qrC,
    Y
  )

  Z <- crossprod(
    common$U,
    Y_res
  )

  Yperp <- crossprod(
    Y_res
  ) -
    crossprod(
      Z
    )

  Yperp <- (
    Yperp +
    t(Yperp)
  ) / 2

  V <- crossprod(
    Y_res
  ) /
    common$n_eff

  V <- (
    V +
    t(V)
  ) / 2

  n_se <- K *
    (K+1L) /
    2L

  scale_vec <- 1 /
    B[,1]^2

  v_liab_typical <- median(
    pmax(
      diag(V) *
        scale_vec,
      1e-6
    ),
    na.rm = TRUE
  )


  nll <- function(par) {

    sigma0_sq <- exp(
      par[1]
    )

    Sigma_e <- unpack_covariance_K(
      par[
        2:(1+n_se)
      ],
      K
    )

    C <- matrix(
      B[,1] *
        sqrt(
          sigma0_sq
        ),
      ncol = 1
    )

    spectral_nll_lowrank(
      Y_res = Y_res,
      Z = Z,
      Yperp = Yperp,
      lambda = common$lambda,
      n_perp = common$n_perp,
      Sigma_e = Sigma_e,
      C = C
    )
  }


  lower_se <- numeric(
    n_se
  )

  upper_se <- numeric(
    n_se
  )

  pos <- 1L

  for (i in seq_len(K)) {
    for (j in seq_len(i)) {

      if (i == j) {
        lower_se[pos] <- -20
        upper_se[pos] <- 3
      } else {
        lower_se[pos] <- -5
        upper_se[pos] <- 5
      }

      pos <- pos + 1L
    }
  }

  lower <- c(
    -20,
    lower_se
  )

  upper <- c(
    3,
    upper_se
  )


  starts <- lapply(
    c(
      .01,
      .03,
      .10,
      .25,
      .50
    ),
    function(fp) {

      Sigma_e0 <-
        (
          1-fp
        ) *
        V

      diag(Sigma_e0) <-
        diag(Sigma_e0) +
        1e-6

      c(
        log(
          pmax(
            fp *
              v_liab_typical,
            1e-8
          )
        ),
        pack_covariance_K(
          Sigma_e0
        )
      )
    }
  )


  fits <- lapply(
    starts,
    function(s) {

      nlminb(
        start =
          pmin(
            pmax(
              s,
              lower
            ),
            upper
          ),

        objective =
          nll,

        lower =
          lower,

        upper =
          upper,

        control = list(
          iter.max =
            maxit,

          eval.max =
            max(
              5L*maxit,
              2000L
            ),

          rel.tol =
            1e-10,

          x.tol =
            1e-10
        )
      )
    }
  )


  vals <- vapply(
    fits,
    function(x) x$objective,
    numeric(1)
  )

  if (
    !any(
      is.finite(vals) &
      vals < 1e99
    )
  ) {
    stop(
      "All continuous-time null-model nlminb starts failed",
      call. = FALSE
    )
  }


  ibest <- which.min(
    vals
  )

  fit <- fits[[
    ibest
  ]]


  null_start_diagnostics <- rbindlist(
    lapply(
      seq_along(fits),
      function(ii) {

        data.table(
          start_id =
            ii,

          start_fraction =
            c(
              .01,
              .03,
              .10,
              .25,
              .50
            )[ii],

          nll_final =
            fits[[ii]]$objective,

          convergence =
            fits[[ii]]$convergence,

          iterations =
            fits[[ii]]$iterations,

          delta_nll_from_best =
            fits[[ii]]$objective -
            min(
              vals,
              na.rm = TRUE
            )
        )
      }
    )
  )


  list(
    sigma0_sq =
      exp(
        fit$par[1]
      ),

    Sigma_e =
      unpack_covariance_K(
        fit$par[
          2:(1+n_se)
        ],
        K
      ),

    nll =
      fit$objective,

    convergence =
      fit$convergence,

    message =
      fit$message,

    par =
      fit$par,

    best_start =
      ibest,

    start_diagnostics =
      null_start_diagnostics
  )
}


fit_linear_time_model <- function(
  Y,
  common,
  B,
  null_fit,
  slope_ratio_grid,
  rho_grid,
  n_refine = 8L,
  profile_maxit = 1200L,
  block_max_cycles = 30L,
  block_tol = 1e-7,
  maxit = 700L
) {

  K <- ncol(Y)

  Y_res <- qr.resid(
    common$qrC,
    Y
  )

  Z <- crossprod(
    common$U,
    Y_res
  )

  Yperp <- crossprod(
    Y_res
  ) -
    crossprod(
      Z
    )

  Yperp <- (
    Yperp +
    t(Yperp)
  ) / 2

  n_se <- K *
    (K+1L) /
    2L


  # ----------------------------------------------------------
  # Bounds for unrestricted residual covariance
  # ----------------------------------------------------------

  lower_se <- numeric(
    n_se
  )

  upper_se <- numeric(
    n_se
  )

  pos <- 1L

  for (i in seq_len(K)) {
    for (j in seq_len(i)) {

      if (i == j) {
        lower_se[pos] <- -20
        upper_se[pos] <- 3
      } else {
        lower_se[pos] <- -5
        upper_se[pos] <- 5
      }

      pos <- pos + 1L
    }
  }


  # ----------------------------------------------------------
  # Core likelihood evaluator
  # ----------------------------------------------------------

  nll_from_parts <- function(
    protein_par,
    residual_par
  ) {

    om <- omega_from_abrhoz(
      a =
        protein_par[1],

      b =
        protein_par[2],

      z =
        protein_par[3]
    )

    Sigma_e <- unpack_covariance_K(
      residual_par,
      K
    )

    C <- B %*%
      om$L

    spectral_nll_lowrank(
      Y_res = Y_res,
      Z = Z,
      Yperp = Yperp,
      lambda = common$lambda,
      n_perp = common$n_perp,
      Sigma_e = Sigma_e,
      C = C
    )
  }


  # ==========================================================
  # A. Profile likelihood over slope ratio and rho
  # ==========================================================
  #
  # At each fixed:
  #
  #   ratio = sigmaT^2 / sigma0^2
  #   rho   = cor(beta0, betaT)
  #
  # optimize:
  #
  #   log(sigma0^2)
  #   Sigma_e
  #
  # We use warm starts across neighboring profile points.
  # This is important: the previous implementation restarted
  # every profile point from the null model, which made the
  # nuisance optimization unnecessarily difficult.
  # ==========================================================

  profile_grid <- CJ(
    slope_ratio =
      slope_ratio_grid,

    rho =
      rho_grid
  )

  # Traverse ratio primarily, rho secondarily in a serpentine
  # path so consecutive points are close in parameter space.
  setorder(
    profile_grid,
    slope_ratio,
    rho
  )

  profile_grid[
    ,
    traversal_order :=
      seq_len(.N)
  ]


  profile_fits <- vector(
    "list",
    nrow(
      profile_grid
    )
  )

  profile_rows <- vector(
    "list",
    nrow(
      profile_grid
    )
  )


  nuisance_start <- c(
    log(
      pmax(
        null_fit$sigma0_sq,
        1e-12
      )
    ),
    pack_covariance_K(
      null_fit$Sigma_e
    )
  )


  profile_lower <- c(
    -20,
    lower_se
  )

  profile_upper <- c(
    3,
    upper_se
  )


  for (ii in seq_len(
    nrow(
      profile_grid
    )
  )) {

    ratio <- profile_grid$
      slope_ratio[ii]

    rho <- profile_grid$
      rho[ii]

    log_ratio <- log(
      ratio
    )

    z_rho <- atanh(
      rho
    )


    nll_profile <- function(par) {

      protein_par <- c(
        par[1],
        log_ratio,
        z_rho
      )

      residual_par <-
        par[
          2:(1+n_se)
        ]

      nll_from_parts(
        protein_par,
        residual_par
      )
    }


    fit <- tryCatch(
      nlminb(
        start =
          pmin(
            pmax(
              nuisance_start,
              profile_lower
            ),
            profile_upper
          ),

        objective =
          nll_profile,

        lower =
          profile_lower,

        upper =
          profile_upper,

        control = list(
          iter.max =
            profile_maxit,

          eval.max =
            max(
              8L*profile_maxit,
              6000L
            ),

          rel.tol =
            1e-10,

          x.tol =
            1e-10,

          abs.tol =
            0
        )
      ),
      error = function(e) NULL
    )


    if (is.null(fit)) {

      profile_rows[[ii]] <- data.table(
        profile_id =
          ii,

        slope_ratio =
          ratio,

        rho =
          rho,

        nll_profile =
          NA_real_,

        convergence =
          999L,

        iterations =
          NA_integer_,

        sigma0_sq_profile =
          NA_real_
      )

      next
    }


    # Warm-start the next profile point from the fitted nuisance
    # parameters at the current point.
    nuisance_start <-
      fit$par


    profile_fits[[ii]] <-
      fit

    profile_rows[[ii]] <- data.table(
      profile_id =
        ii,

      slope_ratio =
        ratio,

      rho =
        rho,

      nll_profile =
        fit$objective,

      convergence =
        fit$convergence,

      iterations =
        fit$iterations,

      sigma0_sq_profile =
        exp(
          fit$par[1]
        )
    )
  }


  profile_summary <- rbindlist(
    profile_rows,
    fill = TRUE
  )


  if (
    !any(
      is.finite(
        profile_summary$
          nll_profile
      )
    )
  ) {
    stop(
      "All profile-likelihood fits failed",
      call. = FALSE
    )
  }


  profile_summary[
    ,
    delta_nll_from_profile_best :=
      nll_profile -
      min(
        nll_profile,
        na.rm = TRUE
      )
  ]


  # ==========================================================
  # B. Alternating block optimization from best profile basins
  # ==========================================================
  #
  # For each of the best profile points:
  #
  #   1. optimize nuisance parameters:
  #        log(sigma0^2) + Sigma_e
  #      conditional on ratio and rho
  #
  #   2. optimize the THREE protein parameters:
  #        log(sigma0^2)
  #        log(sigmaT^2/sigma0^2)
  #        atanh(rho)
  #      conditional on Sigma_e
  #
  #   3. optimize Sigma_e conditional on all protein parameters
  #
  # Repeat 2-3 until the NLL stops improving.
  #
  # This directly traverses the biologically relevant
  # three-dimensional protein space while allowing the
  # 15-dimensional residual covariance to adapt.
  # ==========================================================

  profile_ranked <- profile_summary[
    is.finite(
      nll_profile
    )
  ][
    order(
      nll_profile
    )
  ]

  n_refine_use <- min(
    as.integer(
      n_refine
    ),
    nrow(
      profile_ranked
    )
  )

  refine_rows <- profile_ranked[
    seq_len(
      n_refine_use
    )
  ]


  lower_protein <- c(
    -20,
    log(1e-5),
    atanh(-0.999)
  )

  upper_protein <- c(
    3,
    log(20),
    atanh(0.999)
  )


  block_fit_one <- function(
    rr,
    basin_id
  ) {

    pf <- profile_fits[[
      rr$profile_id
    ]]

    if (is.null(pf)) {
      return(NULL)
    }


    # Initial protein parameters from this profile basin.
    protein_par <- c(
      pf$par[1],
      log(
        rr$slope_ratio
      ),
      atanh(
        rr$rho
      )
    )

    residual_par <-
      pf$par[
        2:(1+n_se)
      ]


    path <- list()
    path_i <- 1L


    current_nll <- nll_from_parts(
      protein_par,
      residual_par
    )


    path[[path_i]] <- data.table(
      basin_id =
        basin_id,

      cycle =
        0L,

      step =
        "profile_start",

      nll =
        current_nll,

      sigma0_sq =
        exp(
          protein_par[1]
        ),

      slope_ratio =
        exp(
          protein_par[2]
        ),

      rho =
        tanh(
          protein_par[3]
        ),

      convergence =
        pf$convergence
    )

    path_i <- path_i + 1L


    converged_block <- FALSE


    for (cycle in seq_len(
      block_max_cycles
    )) {

      nll_before_cycle <-
        current_nll


      # ------------------------------------------------------
      # Protein block: optimize all three protein parameters
      # while holding Sigma_e fixed.
      # ------------------------------------------------------

      protein_objective <- function(pp) {
        nll_from_parts(
          pp,
          residual_par
        )
      }


      fit_p <- tryCatch(
        nlminb(
          start =
            pmin(
              pmax(
                protein_par,
                lower_protein
              ),
              upper_protein
            ),

          objective =
            protein_objective,

          lower =
            lower_protein,

          upper =
            upper_protein,

          control = list(
            iter.max =
              max(
                500L,
                maxit
              ),

            eval.max =
              max(
                5000L,
                10L*maxit
              ),

            rel.tol =
              1e-12,

            x.tol =
              1e-12
          )
        ),
        error = function(e) NULL
      )


      if (!is.null(fit_p)) {

        protein_par <-
          fit_p$par

        current_nll <-
          fit_p$objective

        path[[path_i]] <- data.table(
          basin_id =
            basin_id,

          cycle =
            cycle,

          step =
            "protein",

          nll =
            current_nll,

          sigma0_sq =
            exp(
              protein_par[1]
            ),

          slope_ratio =
            exp(
              protein_par[2]
            ),

          rho =
            tanh(
              protein_par[3]
            ),

          convergence =
            fit_p$convergence
        )

        path_i <- path_i + 1L
      }


      # ------------------------------------------------------
      # Residual block: optimize Sigma_e while holding all
      # three protein parameters fixed.
      # ------------------------------------------------------

      residual_objective <- function(ep) {
        nll_from_parts(
          protein_par,
          ep
        )
      }


      fit_e <- tryCatch(
        nlminb(
          start =
            pmin(
              pmax(
                residual_par,
                lower_se
              ),
              upper_se
            ),

          objective =
            residual_objective,

          lower =
            lower_se,

          upper =
            upper_se,

          control = list(
            iter.max =
              max(
                1200L,
                profile_maxit
              ),

            eval.max =
              max(
                8000L,
                8L*profile_maxit
              ),

            rel.tol =
              1e-11,

            x.tol =
              1e-11
          )
        ),
        error = function(e) NULL
      )


      if (!is.null(fit_e)) {

        residual_par <-
          fit_e$par

        current_nll <-
          fit_e$objective

        path[[path_i]] <- data.table(
          basin_id =
            basin_id,

          cycle =
            cycle,

          step =
            "residual",

          nll =
            current_nll,

          sigma0_sq =
            exp(
              protein_par[1]
            ),

          slope_ratio =
            exp(
              protein_par[2]
            ),

          rho =
            tanh(
              protein_par[3]
            ),

          convergence =
            fit_e$convergence
        )

        path_i <- path_i + 1L
      }


      improvement <-
        nll_before_cycle -
        current_nll


      if (
        is.finite(
          improvement
        ) &&
        improvement >= 0 &&
        improvement <
          block_tol
      ) {

        converged_block <- TRUE
        break
      }
    }


    # --------------------------------------------------------
    # Final joint refinement from the blockwise solution.
    # --------------------------------------------------------

    joint_start <- c(
      protein_par,
      residual_par
    )


    joint_lower <- c(
      lower_protein,
      lower_se
    )

    joint_upper <- c(
      upper_protein,
      upper_se
    )


    nll_joint <- function(par) {

      nll_from_parts(
        protein_par =
          par[1:3],

        residual_par =
          par[
            4:(3+n_se)
          ]
      )
    }


    joint_fit <- tryCatch(
      nlminb(
        start =
          pmin(
            pmax(
              joint_start,
              joint_lower
            ),
            joint_upper
          ),

        objective =
          nll_joint,

        lower =
          joint_lower,

        upper =
          joint_upper,

        control = list(
          iter.max =
            max(
              1500L,
              2L*maxit
            ),

          eval.max =
            max(
              12000L,
              15L*maxit
            ),

          rel.tol =
            1e-12,

          x.tol =
            1e-12
        )
      ),
      error = function(e) NULL
    )


    if (
      !is.null(
        joint_fit
      ) &&
      is.finite(
        joint_fit$objective
      ) &&
      joint_fit$objective <=
        current_nll +
        1e-8
    ) {

      protein_par <-
        joint_fit$par[
          1:3
        ]

      residual_par <-
        joint_fit$par[
          4:(3+n_se)
        ]

      current_nll <-
        joint_fit$objective

      joint_convergence <-
        joint_fit$convergence

      joint_iterations <-
        joint_fit$iterations

    } else {

      joint_convergence <-
        NA_integer_

      joint_iterations <-
        NA_integer_
    }


    om <- omega_from_abrhoz(
      a =
        protein_par[1],

      b =
        protein_par[2],

      z =
        protein_par[3]
    )


    te <- -0.5
    tl <-  0.5

    ve <-
      om$sigma0_sq +
      2*te*om$sigma0T +
      te^2*om$sigmaT_sq

    vl <-
      om$sigma0_sq +
      2*tl*om$sigma0T +
      tl^2*om$sigmaT_sq

    cv <-
      om$sigma0_sq +
      (te+tl)*om$sigma0T +
      te*tl*om$sigmaT_sq

    rp <-
      cv /
      sqrt(
        pmax(
          ve*vl,
          1e-30
        )
      )


    list(
      protein_par =
        protein_par,

      residual_par =
        residual_par,

      Omega_p =
        om$Omega,

      Sigma_e =
        unpack_covariance_K(
          residual_par,
          K
        ),

      nll =
        current_nll,

      block_converged =
        converged_block,

      block_cycles =
        if (
          length(path)
        ) {
          max(
            vapply(
              path,
              function(x) x$cycle[1],
              integer(1)
            )
          )
        } else {
          0L
        },

      joint_convergence =
        joint_convergence,

      joint_iterations =
        joint_iterations,

      sigma0_sq =
        om$sigma0_sq,

      sigma0T =
        om$sigma0T,

      sigmaT_sq =
        om$sigmaT_sq,

      slope_ratio =
        om$ratio,

      rho =
        om$rho,

      rP_implied =
        rp,

      path =
        rbindlist(
          path,
          fill = TRUE
        )
    )
  }


  basin_fits <- vector(
    "list",
    n_refine_use
  )


  for (jj in seq_len(
    n_refine_use
  )) {

    basin_fits[[jj]] <-
      block_fit_one(
        rr =
          refine_rows[jj],

        basin_id =
          jj
      )
  }


  basin_summary <- rbindlist(
    lapply(
      seq_along(
        basin_fits
      ),
      function(jj) {

        bf <- basin_fits[[
          jj
        ]]

        rr <- refine_rows[jj]

        if (is.null(bf)) {

          return(
            data.table(
              basin_id =
                jj,

              profile_id =
                rr$profile_id,

              start_slope_ratio =
                rr$slope_ratio,

              start_rho =
                rr$rho,

              start_profile_nll =
                rr$nll_profile,

              nll_final =
                NA_real_,

              block_converged =
                FALSE,

              block_cycles =
                NA_integer_,

              joint_convergence =
                NA_integer_,

              joint_iterations =
                NA_integer_,

              sigma0_sq_final =
                NA_real_,

              sigma0T_final =
                NA_real_,

              sigmaT_sq_final =
                NA_real_,

              slope_ratio_final =
                NA_real_,

              rho_final =
                NA_real_,

              rP_implied_final =
                NA_real_
            )
          )
        }


        data.table(
          basin_id =
            jj,

          profile_id =
            rr$profile_id,

          start_slope_ratio =
            rr$slope_ratio,

          start_rho =
            rr$rho,

          start_profile_nll =
            rr$nll_profile,

          nll_final =
            bf$nll,

          block_converged =
            bf$block_converged,

          block_cycles =
            bf$block_cycles,

          joint_convergence =
            bf$joint_convergence,

          joint_iterations =
            bf$joint_iterations,

          sigma0_sq_final =
            bf$sigma0_sq,

          sigma0T_final =
            bf$sigma0T,

          sigmaT_sq_final =
            bf$sigmaT_sq,

          slope_ratio_final =
            bf$slope_ratio,

          rho_final =
            bf$rho,

          rP_implied_final =
            bf$rP_implied
        )
      }
    ),
    fill = TRUE
  )


  if (
    !any(
      is.finite(
        basin_summary$
          nll_final
      )
    )
  ) {
    stop(
      "All blockwise alternative fits failed",
      call. = FALSE
    )
  }


  basin_summary[
    ,
    delta_nll_from_best :=
      nll_final -
      min(
        nll_final,
        na.rm = TRUE
      )
  ]


  best_basin <- which.min(
    basin_summary$
      nll_final
  )

  best_fit <- basin_fits[[
    best_basin
  ]]


  block_path <- rbindlist(
    lapply(
      basin_fits,
      function(x) {
        if (is.null(x)) {
          NULL
        } else {
          x$path
        }
      }
    ),
    fill = TRUE
  )


  # ==========================================================
  # C. Final return
  # ==========================================================

  list(
    Omega_p =
      best_fit$Omega_p,

    Sigma_e =
      best_fit$Sigma_e,

    nll =
      best_fit$nll,

    convergence =
      ifelse(
        is.na(
          best_fit$
            joint_convergence
        ),
        as.integer(
          !best_fit$
            block_converged
        ),
        best_fit$
          joint_convergence
      ),

    message =
      if (
        best_fit$
          block_converged
      ) {
        "Block optimization converged"
      } else {
        "Block optimization reached maximum cycles"
      },

    par =
      c(
        best_fit$
          protein_par,

        best_fit$
          residual_par
      ),

    profile_summary =
      profile_summary,

    basin_summary =
      basin_summary,

    block_path =
      block_path,

    best_profile_slope_ratio =
      basin_summary$
        start_slope_ratio[
          best_basin
        ],

    best_profile_rho =
      basin_summary$
        start_rho[
          best_basin
        ],

    n_profile_points =
      nrow(
        profile_summary
      ),

    n_refinements =
      n_refine_use,

    best_basin =
      best_basin
  )
}


# ============================================================
# 5. Paths / existing pipeline functions
# ============================================================

run_dir <- file.path(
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

opt$out_dir <- file.path(
  opt$out_dir,
  opt$code
)

dir.create(
  opt$out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Target-only primary temporal phenotypes do not use same-parent PhecodeX
# promotion, so the PhecodeX map and first-occurrence matrix are not required
# by this fitter itself.  They remain optional arguments for compatibility.
for (f in c(
  opt$cache_file,
  opt$sample_table,
  opt$phenotype_functions_file,
  opt$functions_file
)) {
  assert_file(
    f,
    "required input"
  )
}

source(
  opt$phenotype_functions_file
)

source(
  opt$functions_file
)


# ============================================================
# 6. Build the FINAL manuscript disease phenotype definition:
#    target-prevalent-only cumulative status
# ============================================================

message(
  "Building prospective phenotype for ",
  opt$code
)

pheno <- define_temporal_cumulative_traits(
  sample_info_file =
    opt$sample_table,

  icd10 =
    opt$code,

  out_dir =
    opt$out_dir,

  year_days =
    opt$year_days,

  require_base_qc =
    TRUE,

  apply_related_prevalent =
    FALSE,

  phecodex_map =
    opt$phecodex_map,

  first_occurrence_rds =
    opt$first_occurrence_rds,

  related_prevalent_within_days =
    183L,

  verbose =
    TRUE
)


# Match the final target-only trivariate definition exactly:
# target diagnoses during the first 183 days are treated as
# prevalent/early and therefore contribute zero prospective
# incidence. Related ICDs do not contribute to C0.
target_early <-
  !is.na(
    pheno$days_to_event
  ) &
  pheno$days_to_event <= 183

# FINAL MANUSCRIPT PHENOTYPE DEFINITION:
#
# Baseline cumulative disease status is defined from the TARGET ICD only.
# Related / same-parent prevalent ICDs do not make a participant prevalent
# for the target disease. Everyone remains in the common population, so the
# same phenotype-independent protein spectral cache can be reused.
pheno[
  ,
  C0 := as.integer(
    target_early
  )
]

pheno[
  ,
  eid :=
    as.character(
      eid
    )
]


# ============================================================
# 7. Align to the existing common low-rank protein cohort
# ============================================================

common <- readRDS(
  opt$cache_file
)

idx <- match(
  as.character(
    common$eid
  ),
  pheno$eid
)

if (anyNA(idx)) {
  stop(
    sum(is.na(idx)),
    " cached participants are missing from the phenotype table",
    call. = FALSE
  )
}

dt <- pheno[
  idx
]

dt[
  ,
  AGE :=
    as.numeric(
      common$age
    )
]


# ============================================================
# 8. Construct cumulative phenotypes at arbitrary fixed
#    prospective boundaries
# ============================================================

boundaries <- parse_boundaries(
  opt$boundaries
)

K_intervals <-
  length(boundaries) -
  1L

if (
  !is.finite(opt$time_scale) ||
  opt$time_scale <= 0
) {
  stop(
    "--time_scale must be > 0",
    call. = FALSE
  )
}


# C0 is the same early/prevalent definition as the existing
# temporal model. For later boundaries, target incidence is
# accumulated through the requested time, while C0 cases remain
# carried forward.
CUM <- matrix(
  0,
  nrow = nrow(dt),
  ncol = length(boundaries)
)

colnames(CUM) <- paste0(
  "C",
  boundaries
)

CUM[,1] <- dt$C0

has_event <- !is.na(
  dt$days_to_event
)

for (j in 2:length(boundaries)) {

  cutoff_days <-
    boundaries[j] *
    opt$year_days

  target_by_boundary <-
    as.integer(
      has_event &
      dt$days_to_event <=
        cutoff_days
    )

  CUM[,j] <- pmax(
    dt$C0,
    target_by_boundary
  )
}


# Ensure cumulative nesting.
for (j in 2:ncol(CUM)) {
  if (
    any(
      CUM[,j] <
      CUM[,j-1]
    )
  ) {
    stop(
      "Invalid non-nested cumulative phenotypes",
      call. = FALSE
    )
  }
}


# Prospective interval phenotypes.
Y <- CUM[
  ,
  -1,
  drop = FALSE
] -
  CUM[
    ,
    -ncol(CUM),
    drop = FALSE
  ]

storage.mode(Y) <-
  "double"

interval_start <-
  head(
    boundaries,
    -1
  )

interval_end <-
  tail(
    boundaries,
    -1
  )

interval_mid <-
  (
    interval_start +
    interval_end
  ) /
  2

time_coordinate <-
  (
    interval_mid -
    opt$time_center
  ) /
  opt$time_scale

interval_labels <- paste0(
  interval_start,
  "-",
  interval_end,
  " years"
)

colnames(Y) <-
  interval_labels


# ============================================================
# 9. Fit the SAME age-linear liability model used by the
#    current trivariate pipeline
# ============================================================
#
# We deliberately estimate gamma and T from C0, C5 and C10,
# exactly as in the current primary analysis, then use that
# fitted liability model to derive transformation constants for
# the finer prospective intervals.
# ============================================================

# Locate C5 and C10 from exact event times, independent of the
# chosen finer boundaries.
C5 <- pmax(
  dt$C0,
  as.integer(
    has_event &
    dt$days_to_event <=
      5 *
      opt$year_days
  )
)

C10 <- pmax(
  dt$C0,
  as.integer(
    has_event &
    dt$days_to_event <=
      10 *
      opt$year_days
  )
)

age_fit <-
  fit_age_linear_temporal_model(
    C0 = dt$C0,
    C5 = C5,
    C10 = C10,
    age = dt$AGE
  )

message(
  sprintf(
    "Age-linear liability model: gamma=%.6f; T=%.6f",
    age_fit$gamma,
    age_fit$T
  )
)


age_linear_scale_interval <- function(
  start,
  end,
  P_sample
) {

  bs <-
    age_fit$T -
    age_fit$gamma *
    (
      dt$AGE +
      start
    )

  be <-
    age_fit$T -
    age_fit$gamma *
    (
      dt$AGE +
      end
    )

  K_pop <- mean(
    pnorm(bs) -
    pnorm(be)
  )

  D <- mean(
    dnorm(be) -
    dnorm(bs)
  )

  scale <-
    K_pop^2 *
    (1-K_pop)^2 /
    (
      P_sample *
      (1-P_sample) *
      D^2
    )

  list(
    K = K_pop,
    D = D,
    scale = scale
  )
}


scale_info <- rbindlist(
  lapply(
    seq_len(K_intervals),
    function(k) {

      P_sample <- mean(
        Y[,k]
      )

      if (
        !is.finite(P_sample) ||
        P_sample <= 0 ||
        P_sample >= 1
      ) {
        return(
          data.table(
            interval = interval_labels[k],
            start = interval_start[k],
            end = interval_end[k],
            midpoint = interval_mid[k],
            time_coordinate = time_coordinate[k],
            n_cases = sum(Y[,k]),
            P_sample = P_sample,
            K_population = NA_real_,
            D = NA_real_,
            liability_variance_scale = NA_real_
          )
        )
      }

      s <- age_linear_scale_interval(
        interval_start[k],
        interval_end[k],
        P_sample
      )

      data.table(
        interval = interval_labels[k],
        start = interval_start[k],
        end = interval_end[k],
        midpoint = interval_mid[k],
        time_coordinate = time_coordinate[k],
        n_cases = sum(Y[,k]),
        P_sample = P_sample,
        K_population = s$K,
        D = s$D,
        liability_variance_scale = s$scale
      )
    }
  )
)


if (
  any(
    !is.finite(
      scale_info$liability_variance_scale
    )
  ) ||
  any(
    scale_info$liability_variance_scale <= 0
  )
) {
  print(
    scale_info
  )

  stop(
    "At least one interval has an invalid liability-scale transformation. ",
    "This usually means too few/no cases in a narrow interval.",
    call. = FALSE
  )
}


message(
  "\nContinuous-time intervals:"
)

print(
  scale_info
)


# ============================================================
# 10. Liability-aware continuous-time protein design
# ============================================================
#
# beta_L(t) = beta_0 + t beta_T
#
# beta_obs,k =
#   beta_L(t_k) / sqrt(scale_k)
#
# Therefore:
#
# B[k,] =
#   [1, t_k] / sqrt(scale_k).
# ============================================================

sqrt_scale <-
  sqrt(
    scale_info$liability_variance_scale
  )

B <- cbind(
  intercept =
    1 /
    sqrt_scale,

  time =
    time_coordinate /
    sqrt_scale
)


# ============================================================
# 11. Fit null and linear protein x time models
# ============================================================

profile_slope_ratios <- parse_numeric_grid(
  opt$profile_slope_ratios,
  "--profile_slope_ratios",
  positive = TRUE
)

profile_rhos <- parse_numeric_grid(
  opt$profile_rhos,
  "--profile_rhos",
  rho = TRUE
)

message(
  "\nFitting temporally constant protein-effect model..."
)

fit0 <- fit_null_model(
  Y = Y,
  common = common,
  B = B,
  maxit = opt$maxit
)


message(
  "\nFitting linear protein x time model..."
)

fit1 <- fit_linear_time_model(
  Y = Y,
  common = common,
  B = B,
  null_fit = fit0,
  slope_ratio_grid = profile_slope_ratios,
  rho_grid = profile_rhos,
  n_refine = opt$n_refine,
  profile_maxit = opt$profile_maxit,
  block_max_cycles = opt$block_max_cycles,
  block_tol = opt$block_tol,
  maxit = opt$maxit
)


# ============================================================
# 11B. Cross-basin solution-stability diagnostics
# ============================================================
#
# nlminb's raw convergence code is not, by itself, a good
# summary of whether the biological solution is trustworthy.
# We therefore assess whether independent profile basins arrive
# at essentially the same likelihood and the same protein-time
# parameters.
#
# We save diagnostics at several Delta-NLL thresholds rather
# than relying on one arbitrary cutoff.
#
# The recommended "stable_solution" flag requires:
#   - at least 2 independent basins within Delta NLL <= 0.01;
#   - implied rP range <= 0.01;
#   - slope-ratio range <= 0.10;
#   - rho range <= 0.05.
#
# The raw quantities are always retained so that this rule can
# be changed later without rerunning REML.
# ============================================================

basin_diag <- copy(
  fit1$basin_summary
)

basin_diag <- basin_diag[
  is.finite(nll_final) &
  is.finite(delta_nll_from_best)
]

summarize_basin_tolerance <- function(
  tol
) {

  z <- basin_diag[
    delta_nll_from_best <= tol
  ]

  if (!nrow(z)) {
    return(
      list(
        n = 0L,
        rP_range = NA_real_,
        slope_ratio_range = NA_real_,
        rho_range = NA_real_
      )
    )
  }

  finite_range <- function(x) {
    x <- x[is.finite(x)]
    if (!length(x)) return(NA_real_)
    max(x) - min(x)
  }

  list(
    n =
      nrow(z),

    rP_range =
      finite_range(
        z$rP_implied_final
      ),

    slope_ratio_range =
      finite_range(
        z$slope_ratio_final
      ),

    rho_range =
      finite_range(
        z$rho_final
      )
  )
}

stab_1e4 <- summarize_basin_tolerance(
  1e-4
)

stab_1e3 <- summarize_basin_tolerance(
  1e-3
)

stab_1e2 <- summarize_basin_tolerance(
  1e-2
)

ordered_nll <- sort(
  basin_diag$nll_final[
    is.finite(
      basin_diag$nll_final
    )
  ]
)

second_best_nll_gap <-
  if (length(ordered_nll) >= 2L) {
    ordered_nll[2] -
      ordered_nll[1]
  } else {
    NA_real_
  }

stable_solution <-
  isTRUE(
    stab_1e2$n >= 2L &&
    is.finite(stab_1e2$rP_range) &&
    stab_1e2$rP_range <= 0.01 &&
    is.finite(stab_1e2$slope_ratio_range) &&
    stab_1e2$slope_ratio_range <= 0.10 &&
    is.finite(stab_1e2$rho_range) &&
    stab_1e2$rho_range <= 0.05
  )


# ============================================================
# 12. LRT: temporal remodeling
# ============================================================
#
# Alternative has two additional protein parameters:
#
#   sigma0T
#   sigmaT^2
#
# Primary conservative reference:
#
#   chi-square(df=2).
# ============================================================

LRT <-
  pmax(
    0,
    2 *
      (
        fit0$nll -
        fit1$nll
      )
  )

p_chisq2 <-
  pchisq(
    LRT,
    df = 2,
    lower.tail = FALSE
  )

# Saved only as a diagnostic comparison; not primary.
p_chisq1 <-
  pchisq(
    LRT,
    df = 1,
    lower.tail = FALSE
  )


Omega <- fit1$Omega_p

sigma0_sq <- Omega[1,1]
sigma0T   <- Omega[1,2]
sigmaT_sq <- Omega[2,2]

r_intercept_slope <-
  sigma0T /
  sqrt(
    pmax(
      sigma0_sq *
      sigmaT_sq,
      1e-30
    )
  )

# ============================================================
# Implied protein-effect correlation:
# average 0-5 versus average 5-10 years
# ============================================================

Omega <- fit1$Omega_p

sigma0_sq <- Omega[1, 1]
sigma0T   <- Omega[1, 2]
sigmaT_sq <- Omega[2, 2]

# With:
#
#   t = (years - 5) / 5
#
# the mean time coordinate within 0-5 years is -0.5
# and within 5-10 years is +0.5.

t_early <- -0.5
t_late  <-  0.5


# Protein-effect variance at a given time:
#
#   V(t) =
#     sigma0^2 +
#     2 t sigma0T +
#     t^2 sigmaT^2

Vp_early <-
  sigma0_sq +
  2 * t_early * sigma0T +
  t_early^2 * sigmaT_sq

Vp_late <-
  sigma0_sq +
  2 * t_late * sigma0T +
  t_late^2 * sigmaT_sq


# Protein-effect covariance between the two times:
#
#   Cov(t1,t2) =
#     sigma0^2 +
#     (t1+t2) sigma0T +
#     t1 t2 sigmaT^2

Cov_early_late <-
  sigma0_sq +
  (t_early + t_late) * sigma0T +
  t_early * t_late * sigmaT_sq


# Implied correlation

rP_implied_0to5_5to10 <-
  Cov_early_late /
  sqrt(
    Vp_early *
    Vp_late
  )


cat(
  "\n============================================\n",
  "Implied continuous-time protein correlation\n",
  "average effects 0-5 vs 5-10 years\n",
  "============================================\n",
  "Vp early:   ", Vp_early, "\n",
  "Vp late:    ", Vp_late, "\n",
  "Covariance: ", Cov_early_late, "\n",
  "rP implied: ", rP_implied_0to5_5to10, "\n",
  "============================================\n",
  sep = ""
)

# ============================================================
# 13. Continuous liability-scale variance and correlation
#     implied by the fitted model
# ============================================================

Vp_liability_at_t <-
  sigma0_sq +
  2 *
    time_coordinate *
    sigma0T +
  time_coordinate^2 *
    sigmaT_sq

Vp_liability_at_t <-
  pmax(
    Vp_liability_at_t,
    0
  )


continuous_curve <- data.table(
  interval =
    interval_labels,

  midpoint_years =
    interval_mid,

  time_coordinate =
    time_coordinate,

  Vp_liability =
    Vp_liability_at_t
)


# Pairwise liability-scale protein-effect correlations implied
# by the random regression.
pairwise_r <- list()
ii <- 1L

for (a in seq_len(K_intervals)) {
  for (b in a:K_intervals) {

    ta <- time_coordinate[a]
    tb <- time_coordinate[b]

    cov_ab <-
      sigma0_sq +
      (
        ta +
        tb
      ) *
      sigma0T +
      ta *
      tb *
      sigmaT_sq

    va <-
      sigma0_sq +
      2*ta*sigma0T +
      ta^2*sigmaT_sq

    vb <-
      sigma0_sq +
      2*tb*sigma0T +
      tb^2*sigmaT_sq

    r_ab <-
      cov_ab /
      sqrt(
        pmax(
          va*vb,
          1e-30
        )
      )

    pairwise_r[[ii]] <- data.table(
      interval_1 = interval_labels[a],
      interval_2 = interval_labels[b],
      midpoint_1 = interval_mid[a],
      midpoint_2 = interval_mid[b],
      rP_continuous = r_ab
    )

    ii <- ii + 1L
  }
}

pairwise_r <- rbindlist(
  pairwise_r
)


# ============================================================
# 14. Outputs
# ============================================================

result <- data.table(

  code =
    opt$code,

  phenotype_definition =
    "target_prevalent_only",

  n =
    nrow(Y),

  n_intervals =
    K_intervals,

  boundaries =
    paste(
      boundaries,
      collapse = ","
    ),

  time_center_years =
    opt$time_center,

  time_scale_years =
    opt$time_scale,

  gamma =
    age_fit$gamma,

  threshold_T =
    age_fit$T,


  # Null / alternative likelihoods.
  nll_constant =
    fit0$nll,

  nll_linear_time =
    fit1$nll,

  convergence_constant =
    fit0$convergence,

  convergence_linear_time =
    fit1$convergence,

  # Raw optimizer code is retained above. The fields below are
  # the preferred diagnostics of cross-basin solution stability.
  stable_solution =
    stable_solution,

  second_best_nll_gap =
    second_best_nll_gap,

  n_basin_within_1e4 =
    stab_1e4$n,

  rP_range_within_1e4 =
    stab_1e4$rP_range,

  slope_ratio_range_within_1e4 =
    stab_1e4$slope_ratio_range,

  rho_range_within_1e4 =
    stab_1e4$rho_range,

  n_basin_within_1e3 =
    stab_1e3$n,

  rP_range_within_1e3 =
    stab_1e3$rP_range,

  slope_ratio_range_within_1e3 =
    stab_1e3$slope_ratio_range,

  rho_range_within_1e3 =
    stab_1e3$rho_range,

  n_basin_within_1e2 =
    stab_1e2$n,

  rP_range_within_1e2 =
    stab_1e2$rP_range,

  slope_ratio_range_within_1e2 =
    stab_1e2$slope_ratio_range,

  rho_range_within_1e2 =
    stab_1e2$rho_range,

  n_profile_points =
    fit1$n_profile_points,

  n_unrestricted_refinements =
    fit1$n_refinements,

  best_profile_slope_ratio =
    fit1$best_profile_slope_ratio,

  best_profile_rho =
    fit1$best_profile_rho,

  n_near_equivalent_refinements_1e4 =
    fit1$basin_summary[
      is.finite(delta_nll_from_best) &
      delta_nll_from_best < 1e-4,
      .N
    ],

  range_rP_near_equivalent_1e4 =
    {
      z <- fit1$basin_summary[
        is.finite(delta_nll_from_best) &
        delta_nll_from_best < 1e-4 &
        is.finite(rP_implied_final),
        rP_implied_final
      ]

      if (length(z)) {
        max(z)-min(z)
      } else {
        NA_real_
      }
    },


  # Formal test.
  LRT_protein_x_time =
    LRT,

  p_protein_x_time_chisq2 =
    p_chisq2,

  p_protein_x_time_chisq1_diagnostic =
    p_chisq1,


  # Liability-scale random-regression covariance.
  sigma0_sq_liability =
    sigma0_sq,

  sigma0T_liability =
    sigma0T,

  sigmaT_sq_liability =
    sigmaT_sq,

  r_intercept_slope =
    r_intercept_slope,

  # Implied correlation between the average protein effects
  # over years 0-5 and 5-10 under the fitted continuous-time
  # random-regression model.

  Vp_early_0to5_liability =
    Vp_early,

  Vp_late_5to10_liability =
    Vp_late,

  Cov_early_late_liability =
    Cov_early_late,

  rP_implied_0to5_5to10 =
    rP_implied_0to5_5to10
)


profile_diagnostics_out <- copy(
  fit1$profile_summary
)

profile_diagnostics_out[
  ,
  code := opt$code
]

setcolorder(
  profile_diagnostics_out,
  c(
    "code",
    setdiff(
      names(profile_diagnostics_out),
      "code"
    )
  )
)

fwrite(
  profile_diagnostics_out,
  file.path(
    opt$out_dir,
    "continuous_time_profile_likelihood.tsv"
  ),
  sep = "\t"
)


refinement_diagnostics_out <- copy(
  fit1$basin_summary
)

refinement_diagnostics_out[
  ,
  code := opt$code
]

setcolorder(
  refinement_diagnostics_out,
  c(
    "code",
    setdiff(
      names(refinement_diagnostics_out),
      "code"
    )
  )
)

fwrite(
  refinement_diagnostics_out,
  file.path(
    opt$out_dir,
    "continuous_time_blockwise_basin_summary.tsv"
  ),
  sep = "\t"
)


block_path_out <- copy(
  fit1$block_path
)

block_path_out[
  ,
  code := opt$code
]

setcolorder(
  block_path_out,
  c(
    "code",
    setdiff(
      names(block_path_out),
      "code"
    )
  )
)

fwrite(
  block_path_out,
  file.path(
    opt$out_dir,
    "continuous_time_blockwise_optimization_path.tsv"
  ),
  sep = "\t"
)


null_diagnostics_out <- copy(
  fit0$start_diagnostics
)

null_diagnostics_out[
  ,
  code := opt$code
]

setcolorder(
  null_diagnostics_out,
  c(
    "code",
    setdiff(
      names(null_diagnostics_out),
      "code"
    )
  )
)

fwrite(
  null_diagnostics_out,
  file.path(
    opt$out_dir,
    "continuous_time_null_start_diagnostics.tsv"
  ),
  sep = "\t"
)

stability_summary <- data.table(
  code =
    opt$code,

  phenotype_definition =
    "target_prevalent_only",

  stable_solution =
    stable_solution,

  best_nll =
    min(
      basin_diag$nll_final,
      na.rm = TRUE
    ),

  second_best_nll_gap =
    second_best_nll_gap,

  n_basin_within_1e4 =
    stab_1e4$n,

  rP_range_within_1e4 =
    stab_1e4$rP_range,

  slope_ratio_range_within_1e4 =
    stab_1e4$slope_ratio_range,

  rho_range_within_1e4 =
    stab_1e4$rho_range,

  n_basin_within_1e3 =
    stab_1e3$n,

  rP_range_within_1e3 =
    stab_1e3$rP_range,

  slope_ratio_range_within_1e3 =
    stab_1e3$slope_ratio_range,

  rho_range_within_1e3 =
    stab_1e3$rho_range,

  n_basin_within_1e2 =
    stab_1e2$n,

  rP_range_within_1e2 =
    stab_1e2$rP_range,

  slope_ratio_range_within_1e2 =
    stab_1e2$slope_ratio_range,

  rho_range_within_1e2 =
    stab_1e2$rho_range
)

fwrite(
  stability_summary,
  file.path(
    opt$out_dir,
    "continuous_time_solution_stability.tsv"
  ),
  sep = "\t"
)


fwrite(
  result,
  file.path(
    opt$out_dir,
    "continuous_time_protein_interaction_test.tsv"
  ),
  sep = "\t"
)

fwrite(
  scale_info,
  file.path(
    opt$out_dir,
    "continuous_time_interval_scaling.tsv"
  ),
  sep = "\t"
)

fwrite(
  continuous_curve,
  file.path(
    opt$out_dir,
    "continuous_time_protein_variance_curve.tsv"
  ),
  sep = "\t"
)

fwrite(
  pairwise_r,
  file.path(
    opt$out_dir,
    "continuous_time_protein_correlation_matrix_long.tsv"
  ),
  sep = "\t"
)

saveRDS(
  list(
    code =
      opt$code,

    boundaries =
      boundaries,

    interval_mid =
      interval_mid,

    time_coordinate =
      time_coordinate,

    B =
      B,

    liability_scaling =
      scale_info,

    null_fit =
      fit0,

    linear_time_fit =
      fit1,

    profile_diagnostics =
      profile_diagnostics_out,

    refinement_diagnostics =
      refinement_diagnostics_out,

    block_path =
      block_path_out,

    null_diagnostics =
      null_diagnostics_out,

    solution_stability =
      stability_summary,

    result =
      result,

    pairwise_r =
      pairwise_r,
    
        implied_0to5_5to10 =
      list(
        t_early =
          t_early,

        t_late =
          t_late,

        Vp_early =
          Vp_early,

        Vp_late =
          Vp_late,

        Cov_early_late =
          Cov_early_late,

        rP =
          rP_implied_0to5_5to10
      )
  ),
  file.path(
    opt$out_dir,
    "continuous_time_protein_model.rds"
  )
)


message(
  "\n============================================"
)

message(
  "Continuous protein x time REML completed for ",
  opt$code
)

message(
  sprintf(
    "LRT = %.4f; conservative chi-square(2) P = %.6g",
    LRT,
    p_chisq2
  )
)

message(
  sprintf(
    "sigma0^2 = %.6g; sigma0T = %.6g; sigmaT^2 = %.6g",
    sigma0_sq,
    sigma0T,
    sigmaT_sq
  )
)

message(
  sprintf(
    "Implied rP(0-5,5-10) = %.6f",
    rP_implied_0to5_5to10
  )
)

message(
  sprintf(
    paste0(
      "Profile points = %d; unrestricted refinements = %d; ",
      "best profile ratio = %.6g; best profile rho = %.3f"
    ),
    fit1$n_profile_points,
    fit1$n_refinements,
    fit1$best_profile_slope_ratio,
    fit1$best_profile_rho
  )
)

message(
  sprintf(
    paste0(
      "Near-equivalent unrestricted refinements ",
      "(delta NLL < 1e-4) = %d; rP range = %.6g"
    ),
    result$n_near_equivalent_refinements_1e4,
    result$range_rP_near_equivalent_1e4
  )
)

message(
  sprintf(
    paste0(
      "Solution stability: %s; within delta NLL <= 0.01: ",
      "n basins = %d, rP range = %.6g, slope-ratio range = %.6g, ",
      "rho range = %.6g"
    ),
    ifelse(stable_solution, "STABLE", "NOT STABLE"),
    stab_1e2$n,
    stab_1e2$rP_range,
    stab_1e2$slope_ratio_range,
    stab_1e2$rho_range
  )
)

message(
  "Output: ",
  opt$out_dir
)

message(
  "============================================\n"
)


# Example:
# Use temporal/continuous_time/run_one_disease.sh through the package master launcher.