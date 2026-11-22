#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

`%||%` <- function(x, y) if (is.null(x)) y else x

clamp <- function(x, lo, hi) pmin(pmax(x, lo), hi)

safe_var <- function(x) {
  v <- stats::var(x)
  if (!is.finite(v) || v <= 0) stop("Non-positive variance", call. = FALSE)
  v
}

rescale_to_variance <- function(x, target) {
  x <- x - mean(x)
  if (target == 0) return(rep(0, length(x)))
  x * sqrt(target / safe_var(x))
}

orthogonalize_against <- function(y, X = NULL) {
  y <- as.numeric(y)
  if (is.null(X) || ncol(as.matrix(X)) == 0L) return(y - mean(y))
  X <- cbind(`(Intercept)` = 1, as.matrix(X))
  as.numeric(qr.resid(qr(X), y))
}

load_simulation_inputs <- function(common_cache_file, protein_matrix_file = "") {
  common <- readRDS(common_cache_file)
  required <- c("eid", "age", "qrC", "U", "lambda", "N", "P", "rankX", "n_eff", "n_perp")
  missing <- setdiff(required, names(common))
  if (length(missing)) stop("Common cache missing: ", paste(missing, collapse = ", "), call. = FALSE)

  if (!nzchar(protein_matrix_file)) protein_matrix_file <- common$protein_matrix %||% ""
  if (!nzchar(protein_matrix_file) || !file.exists(protein_matrix_file)) {
    stop("A readable PPC1-adjusted protein matrix RDS is required", call. = FALSE)
  }

  x_obj <- readRDS(protein_matrix_file)
  if (!"X_global_pc1adj" %in% names(x_obj)) stop("Expected X_global_pc1adj", call. = FALSE)
  X_all <- x_obj$X_global_pc1adj
  if (is.null(rownames(X_all))) stop("Protein matrix has no row names", call. = FALSE)
  idx <- match(as.character(common$eid), as.character(rownames(X_all)))
  if (anyNA(idx)) stop(sum(is.na(idx)), " cached participants missing from protein matrix", call. = FALSE)

  proteins <- common$protein_names %||% colnames(X_all)
  jdx <- match(proteins, colnames(X_all))
  if (anyNA(jdx)) stop(sum(is.na(jdx)), " cached proteins missing from protein matrix", call. = FALSE)
  X <- X_all[idx, jdx, drop = FALSE]
  storage.mode(X) <- "double"
  X[!is.finite(X)] <- 0
  X_res <- qr.resid(common$qrC, X)

  list(common = common, X_res = X_res, protein_names = colnames(X))
}

simulate_components <- function(X_res, qrC, h2, architecture = "dense_kernel_matched", n_causal = NA_integer_, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  N <- nrow(X_res); P <- ncol(X_res)
  if (h2 < 0 || h2 >= 1) stop("h2 must be in [0,1)", call. = FALSE)

  b <- numeric(P)
  causal <- seq_len(P)
  if (architecture == "dense_kernel_matched") {
    b <- rnorm(P, sd = 1 / sqrt(P))
  } else if (architecture == "sparse") {
    if (!is.finite(n_causal) || n_causal < 1 || n_causal > P) stop("Invalid n_causal", call. = FALSE)
    causal <- sample.int(P, n_causal)
    b[causal] <- rnorm(n_causal, sd = 1 / sqrt(n_causal))
  } else {
    stop("Unknown architecture: ", architecture, call. = FALSE)
  }

  G_raw <- as.numeric(X_res %*% b)
  G <- rescale_to_variance(G_raw, h2)

  E_raw <- qr.resid(qrC, rnorm(N))
  E_raw <- orthogonalize_against(E_raw, G)
  E <- rescale_to_variance(E_raw, 1 - h2)

  list(
    G = G,
    E = E,
    R = G + E,
    effects = b,
    causal_index = causal,
    truth = list(
      var_G = var(G), var_E = var(E), cov_GE = cov(G, E),
      h2 = var(G) / (var(G) + var(E))
    )
  )
}

calibrate_age_threshold <- function(age, gamma, K0) {
  f <- function(T) mean(pnorm(gamma * age - T)) - K0
  uniroot(f, interval = c(-15, 15), tol = 1e-12)$root
}

simulate_age_linear_traits <- function(R, age, gamma, K0) {
  T <- calibrate_age_threshold(age, gamma, K0)
  event_age <- (T - R) / gamma
  C0 <- as.integer(event_age <= age)
  C5 <- as.integer(event_age <= age + 5)
  C10 <- as.integer(event_age <= age + 10)
  list(C0 = C0, C5 = C5, C10 = C10, T = T, gamma = gamma, age = age)
}

simulate_classical_traits <- function(R, K0, K5, K10) {
  if (!(0 < K0 && K0 < K5 && K5 < K10 && K10 < 1)) stop("Require 0<K0<K5<K10<1", call. = FALSE)
  T0 <- qnorm(1 - K0); T5 <- qnorm(1 - K5); T10 <- qnorm(1 - K10)
  list(
    C0 = as.integer(R >= T0),
    C5 = as.integer(R >= T5),
    C10 = as.integer(R >= T10),
    T0 = T0, T5 = T5, T10 = T10,
    K0 = K0, K5 = K5, K10 = K10
  )
}

unpack_covariance <- function(par) {
  L <- matrix(c(exp(par[1]), 0, par[2], exp(par[3])), 2, 2, byrow = TRUE)
  tcrossprod(L)
}

fit_univariate_spectral <- function(
  y_res,
  U,
  lambda,
  n_eff,
  maxit = 500L,
  compute_hessian = FALSE
) {
  y_res <- as.numeric(y_res)

  z <- as.numeric(
    crossprod(
      U,
      y_res
    )
  )

  y_perp_ss <- max(
    sum(y_res^2) -
      sum(z^2),
    0
  )

  n_perp <- n_eff -
    length(lambda)

  vy <- max(
    sum(y_res^2) /
      max(n_eff, 1),
    1e-8
  )

  nll <- function(par) {
    Vg <- exp(par[1])
    Ve <- exp(par[2])

    d <- Ve +
      lambda * Vg

    if (
      any(!is.finite(d)) ||
        any(d <= 0) ||
        !is.finite(Ve) ||
        Ve <= 0
    ) {
      return(1e100)
    }

    0.5 * (
      sum(
        log(d) +
          z^2 / d
      ) +
        n_perp *
        log(Ve) +
        y_perp_ss / Ve +
        n_eff *
        log(2 * pi)
    )
  }

  starts <- rbind(
    log(c(vy * 0.20, vy * 0.80)),
    log(c(vy * 0.05, vy * 0.95)),
    log(c(vy * 0.50, vy * 0.50))
  )

  fits <- lapply(
    seq_len(nrow(starts)),
    function(i) {
      optim(
        par = starts[i, ],
        fn = nll,
        method = "BFGS",
        control = list(
          maxit = maxit
        )
      )
    }
  )

  values <- vapply(
    fits,
    function(x) x$value,
    numeric(1)
  )

  best_start <- which.min(values)
  fit <- fits[[best_start]]

  Vg <- exp(fit$par[1])
  Ve <- exp(fit$par[2])

  H <- if (compute_hessian) {
    optimHess(
      par = fit$par,
      fn = nll
    )
  } else {
    NULL
  }

  list(
    Vg = Vg,
    Ve = Ve,

    h2_obs =
      Vg / (Vg + Ve),

    nll =
      fit$value,

    convergence =
      fit$convergence,

    par =
      fit$par,

    hessian =
      H,

    best_start =
      best_start,

    start_nll_20 =
      values[1],

    start_nll_05 =
      values[2],

    start_nll_50 =
      values[3],

    empirical_variance =
      sum(y_res^2) / n_eff
  )
}

fit_univariate_full <- function(
  y,
  common,
  maxit = 500L,
  compute_hessian = FALSE
) {
  y_res <- qr.resid(
    common$qrC,
    as.numeric(y)
  )

  fit_univariate_spectral(
    y_res = y_res,
    U = common$U,
    lambda = common$lambda,
    n_eff = common$n_eff,
    maxit = maxit,
    compute_hessian = compute_hessian
  )
}

build_selected_spectral <- function(index, common) {
  index <- which(index)
  if (length(index) < 20L) stop("Selected sample too small", call. = FALSE)
  Us <- common$U[index, , drop = FALSE]
  B <- crossprod(Us * rep(sqrt(common$lambda), each = nrow(Us)))
  eig <- eigen(B, symmetric = TRUE)
  tol <- max(eig$values) * max(dim(Us)) * .Machine$double.eps
  use <- is.finite(eig$values) & eig$values > tol
  vals <- eig$values[use]
  Q <- eig$vectors[, use, drop = FALSE]
  # Left eigenvectors for K_s = U_s diag(lambda) U_s'.
  W <- sweep(Us * rep(sqrt(common$lambda), each = nrow(Us)), 2, 1, "*") %*% Q
  W <- sweep(W, 2, sqrt(vals), "/")
  # Intercept-only residualization in the selected sample.
  W <- scale(W, center = TRUE, scale = FALSE)
  B2 <- crossprod(W * rep(sqrt(vals), each = nrow(W)))
  eig2 <- eigen(B2, symmetric = TRUE)
  tol2 <- max(eig2$values) * max(dim(W)) * .Machine$double.eps
  use2 <- is.finite(eig2$values) & eig2$values > tol2
  vals2 <- eig2$values[use2]
  Q2 <- eig2$vectors[, use2, drop = FALSE]
  W2 <- (W * rep(sqrt(vals), each = nrow(W))) %*% Q2
  W2 <- sweep(W2, 2, sqrt(vals2), "/")
  list(index = index, U = W2, lambda = vals2, n_eff = length(index) - 1L)
}

fit_univariate_selected <- function(y, eligible, common, maxit = 500L) {
  sp <- build_selected_spectral(eligible, common)
  ys <- as.numeric(y[sp$index])
  y_res <- ys - mean(ys)
  fit <- fit_univariate_spectral(y_res, sp$U, sp$lambda, sp$n_eff, maxit)
  fit$n_analyzed <- length(ys)
  fit$n_cases <- sum(ys)
  fit$sample_prevalence <- mean(ys)
  fit
}

fit_bivariate_full <- function(y1, y2, common, maxit = 700L) {
  Y_res <- qr.resid(common$qrC, cbind(y1, y2))
  Z <- crossprod(common$U, Y_res)
  Yperp <- crossprod(Y_res) - crossprod(Z)
  Yperp <- (Yperp + t(Yperp)) / 2
  lambda <- common$lambda
  n_perp <- common$n_perp

  # The cumulative traits are strongly nested, so the optimizer can visit
  # covariance matrices extremely close to the positive-semidefinite boundary.
  # Evaluate the 2x2 inverse analytically and reject numerically singular trial
  # values instead of calling solve(), which otherwise aborts the optimization.
  nll <- function(par) {
    out <- tryCatch({
      Sp <- unpack_covariance(par[1:3])
      Se <- unpack_covariance(par[4:6])

      if (any(!is.finite(Sp)) || any(!is.finite(Se))) return(1e100)

      e11 <- Se[1, 1]
      e12 <- Se[1, 2]
      e22 <- Se[2, 2]
      detE <- e11 * e22 - e12^2
      scaleE <- max(abs(c(e11, e12, e22)), 1)

      # Relative determinant guard. A merely positive determinant may still be
      # far too small for stable inversion in floating-point arithmetic.
      if (!is.finite(detE) || detE <= 1e-12 * scaleE^2) return(1e100)

      a11 <- e11 + lambda * Sp[1, 1]
      a12 <- e12 + lambda * Sp[1, 2]
      a22 <- e22 + lambda * Sp[2, 2]
      detA <- a11 * a22 - a12^2
      scaleA <- pmax(abs(a11), abs(a12), abs(a22), 1)

      if (
        any(!is.finite(detA)) ||
        any(detA <= 1e-12 * scaleA^2)
      ) return(1e100)

      quad_spec <- sum(
        (a22 * Z[, 1]^2 - 2 * a12 * Z[, 1] * Z[, 2] + a11 * Z[, 2]^2) /
          detA
      )

      # Analytic inverse of a symmetric 2x2 matrix.
      quad_perp <- (
        e22 * Yperp[1, 1] -
          2 * e12 * Yperp[1, 2] +
          e11 * Yperp[2, 2]
      ) / detE

      value <- 0.5 * (
        sum(log(detA)) +
          quad_spec +
          n_perp * log(detE) +
          quad_perp +
          2 * common$n_eff * log(2 * pi)
      )

      if (!is.finite(value)) 1e100 else value
    }, error = function(e) 1e100)

    out
  }

  V <- crossprod(Y_res) / common$n_eff
  V <- (V + t(V)) / 2
  v1 <- max(V[1, 1], 1e-6)
  v2 <- max(V[2, 2], 1e-6)

  starts <- list(
    c(
      log(sqrt(v1 * .20)), 0, log(sqrt(v2 * .20)),
      log(sqrt(v1 * .80)), 0, log(sqrt(v2 * .80))
    ),
    c(
      log(sqrt(v1 * .05)), 0, log(sqrt(v2 * .05)),
      log(sqrt(v1 * .95)), 0, log(sqrt(v2 * .95))
    ),
    c(
      log(sqrt(v1 * .40)), 0, log(sqrt(v2 * .40)),
      log(sqrt(v1 * .60)), 0, log(sqrt(v2 * .60))
    )
  )

  # Bounds stop the optimizer from proposing variances that underflow or
  # overflow. They are intentionally broad relative to binary-trait variance.
  lower <- c(-15, -5, -15, -15, -5, -15)
  upper <- c(  3,  5,   3,   3,  5,   3)

  fits <- lapply(starts, function(s) {
    optim(
      par = pmin(pmax(s, lower), upper),
      fn = nll,
      method = "L-BFGS-B",
      lower = lower,
      upper = upper,
      control = list(maxit = maxit)
    )
  })

  vals <- vapply(fits, function(x) x$value, numeric(1))
  if (!any(is.finite(vals) & vals < 1e99)) {
    stop("All bivariate REML starts failed", call. = FALSE)
  }

  fit <- fits[[which.min(vals)]]
  Sp <- unpack_covariance(fit$par[1:3])
  Se <- unpack_covariance(fit$par[4:6])

  list(
    Sigma_p = Sp,
    Sigma_e = Se,
    nll = fit$value,
    convergence = fit$convergence,
    message = fit$message %||% "",
    par = fit$par,
    det_Sigma_p = det(Sp),
    det_Sigma_e = det(Se),
    cor_protein = Sp[1, 2] / sqrt(Sp[1, 1] * Sp[2, 2]),
    cor_residual = Se[1, 2] / sqrt(Se[1, 1] * Se[2, 2])
  )
}

reconstruct_interval <- function(fit) {
  cvec <- c(-1, 1)
  Vg <- as.numeric(t(cvec) %*% fit$Sigma_p %*% cvec)
  Ve <- as.numeric(t(cvec) %*% fit$Sigma_e %*% cvec)
  list(Vg = Vg, Ve = Ve, h2_obs = Vg / (Vg + Ve))
}

estimate_bivariate_interval <- function(
  y1,
  y2,
  C0,
  C5,
  C10,
  age,
  common,
  start_year,
  end_year,
  maxit = 700L,
  temporal_fit = NULL
) {
  # Bivariate REML on the two cumulative traits.
  fit <- fit_bivariate_full(
    y1 = y1,
    y2 = y2,
    common = common,
    maxit = maxit
  )

  interval <- reconstruct_interval(
    fit
  )

  # Estimate gamma and T from the same observed temporal traits,
  # exactly as in the real-data univariate pipeline.
  if (is.null(temporal_fit)) {
    temporal_fit <- fit_age_linear_temporal_model(
      C0 = C0,
      C5 = C5,
      C10 = C10,
      age = age
    )
  }

  y_interval <- as.numeric(
    y2 - y1
  )

  P_sample <- mean(
    y_interval
  )

  interval_quantities <- age_interval_quantities(
    age = age,
    gamma = temporal_fit$gamma,
    T = temporal_fit$T,
    s = start_year,
    e = end_year,
    P_sample = P_sample
  )

  list(
    fit = fit,

    Vg = interval$Vg,
    Ve = interval$Ve,
    h2_obs = interval$h2_obs,

    P_sample = P_sample,

    K = interval_quantities$K,
    D = interval_quantities$D,
    scale = interval_quantities$scale,

    h2_liability =
      interval$h2_obs *
      interval_quantities$scale,

    gamma_hat =
      temporal_fit$gamma,

    threshold_hat =
      temporal_fit$T,

    temporal_convergence =
      temporal_fit$convergence,

    transform =
      "estimated_interval"
  )
}

age_interval_quantities <- function(age, gamma, T, s, e, P_sample) {
  upper <- T - gamma * (age + s)
  lower <- T - gamma * (age + e)
  K <- mean(pnorm(upper) - pnorm(lower))
  D <- mean(dnorm(lower) - dnorm(upper))
  scale <- K^2 * (1-K)^2 / (P_sample * (1-P_sample) * D^2)
  list(K = K, D = D, scale = scale)
}

classical_interval_quantities <- function(Ts, Te, P_sample) {
  K <- pnorm(Ts) - pnorm(Te)
  D <- dnorm(Te) - dnorm(Ts)
  scale <- K^2 * (1-K)^2 / (P_sample * (1-P_sample) * D^2)
  list(K = K, D = D, scale = scale)
}

lee_quantities <- function(K, P_sample) {
  z <- dnorm(qnorm(1-K))
  list(K = K, D = z, scale = K^2 * (1-K)^2 / (P_sample * (1-P_sample) * z^2))
}

selected_diagnostics <- function(G, E, eligible) {
  i <- which(eligible)
  data.table(
    n_selected = length(i),
    var_G_selected = var(G[i]),
    var_E_selected = var(E[i]),
    cov_GE_selected = cov(G[i], E[i]),
    cor_GE_selected = cor(G[i], E[i]),
    h2_selected_no_cov = var(G[i]) / (var(G[i]) + var(E[i])),
    h2_selected_total = var(G[i]) / var(G[i] + E[i])
  )
}

fit_age_linear_temporal_model <- function(
  C0,
  C5,
  C10,
  age,
  maxit = 1000L
) {
  C0 <- as.integer(C0)
  C5 <- as.integer(C5)
  C10 <- as.integer(C10)
  age <- as.numeric(age)

  event_category <- fifelse(
    C0 == 1L,
    1L,
    fifelse(
      C5 == 1L,
      2L,
      fifelse(
        C10 == 1L,
        3L,
        4L
      )
    )
  )

  nll <- function(par) {
    gamma <- exp(par[1])
    T <- par[2]

    b0 <- T - gamma * age
    b5 <- T - gamma * (age + 5)
    b10 <- T - gamma * (age + 10)

    probability <- numeric(
      length(age)
    )

    i <- event_category == 1L
    probability[i] <- pnorm(
      b0[i],
      lower.tail = FALSE
    )

    i <- event_category == 2L
    probability[i] <-
      pnorm(b0[i]) -
      pnorm(b5[i])

    i <- event_category == 3L
    probability[i] <-
      pnorm(b5[i]) -
      pnorm(b10[i])

    i <- event_category == 4L
    probability[i] <- pnorm(
      b10[i]
    )

    -sum(
      log(
        pmax(
          probability,
          .Machine$double.xmin
        )
      )
    )
  }

  initial_fit <- glm(
    C0 ~ age,
    family = binomial(
      link = "probit"
    )
  )

  gamma_init <- unname(
    coef(initial_fit)["age"]
  )

  T_init <- -unname(
    coef(initial_fit)["(Intercept)"]
  )

  if (
    !is.finite(gamma_init) ||
      gamma_init <= 0
  ) {
    gamma_init <- 0.04
  }

  if (!is.finite(T_init)) {
    T_init <- 4
  }

  fit <- optim(
    par = c(
      log(gamma_init),
      T_init
    ),
    fn = nll,
    method = "BFGS",
    control = list(
      maxit = maxit,
      reltol = 1e-12
    )
  )

  H <- optimHess(
    fit$par,
    nll
  )

  list(
    gamma = exp(fit$par[1]),
    T = fit$par[2],
    par = fit$par,
    hessian = H,
    nll = fit$value,
    convergence = fit$convergence
  )
}

# ============================================================
# Temporal threshold model with all canonical fixed effects
# ============================================================
# AGE remains the only time-varying covariate: AGE_i(t)=AGE_i+t.
# Every other fixed effect is held at its baseline value. The supplied X
# matrix must contain the canonical non-age fixed-effect design columns,
# without an intercept or AGE. X is standardized internally only for
# numerical optimization.
fit_all_fixed_effects_temporal_model <- function(
  C0, C5, C10, age, X, maxit = 2000L, age_fit = NULL
) {
  C0 <- as.integer(C0); C5 <- as.integer(C5); C10 <- as.integer(C10)
  age <- as.numeric(age)
  X <- as.matrix(X); storage.mode(X) <- "double"
  n <- length(age)
  if (length(C0)!=n || length(C5)!=n || length(C10)!=n || nrow(X)!=n)
    stop("All-fixed-effects temporal model inputs have inconsistent dimensions")
  if (!ncol(X)) stop("All-fixed-effects temporal model requires non-age covariates")
  if (anyNA(c(C0,C5,C10,age)) || anyNA(X))
    stop("All-fixed-effects temporal model inputs contain missing values")
  if (!all(C0<=C5) || !all(C5<=C10))
    stop("Cumulative temporal phenotypes are not nested")
  if (is.null(colnames(X))) colnames(X) <- paste0("X",seq_len(ncol(X)))

  x_center <- colMeans(X)
  x_scale <- apply(X,2,stats::sd)
  x_scale[!is.finite(x_scale) | x_scale<=1e-12] <- 1
  Xs <- sweep(sweep(X,2,x_center,"-"),2,x_scale,"/")

  event_category <- fifelse(C0==1L,1L,fifelse(C5==1L,2L,fifelse(C10==1L,3L,4L)))
  nll <- function(par) {
    gamma <- exp(par[1]); Tstd <- par[2]; beta <- par[-c(1,2)]
    xb <- as.vector(Xs %*% beta)
    b0 <- Tstd - gamma*age - xb
    b5 <- Tstd - gamma*(age+5) - xb
    b10 <- Tstd - gamma*(age+10) - xb
    pr <- numeric(n)
    i <- event_category==1L; pr[i] <- pnorm(b0[i],lower.tail=FALSE)
    i <- event_category==2L; pr[i] <- pnorm(b0[i])-pnorm(b5[i])
    i <- event_category==3L; pr[i] <- pnorm(b5[i])-pnorm(b10[i])
    i <- event_category==4L; pr[i] <- pnorm(b10[i])
    -sum(log(pmax(pr,.Machine$double.xmin)))
  }

  if (is.null(age_fit)) age_fit <- fit_age_linear_temporal_model(C0,C5,C10,age,maxit=maxit)
  par_age <- c(
    log(if(is.finite(age_fit$gamma)&&age_fit$gamma>0) age_fit$gamma else 0.04),
    if(is.finite(age_fit$T)) age_fit$T else 4, rep(0,ncol(Xs))
  )

  Xglm <- cbind(`(Intercept)`=1,AGE=age,Xs)
  gf <- tryCatch(glm.fit(x=Xglm,y=C0,family=binomial(link="probit")),error=function(e)NULL)
  par_glm <- par_age
  if (!is.null(gf)) {
    cc <- as.numeric(gf$coefficients)
    if (length(cc)==ncol(Xglm)) {
      gi <- cc[2]; if(!is.finite(gi)||gi<=0) gi <- exp(par_age[1])
      Ti <- -cc[1]; if(!is.finite(Ti)) Ti <- par_age[2]
      bi <- cc[-c(1,2)]; bi[!is.finite(bi)] <- 0
      par_glm <- c(log(gi),Ti,bi)
    }
  }

  starts <- list(age_only=par_age,baseline_probit=par_glm)
  fits <- lapply(starts,function(st) tryCatch(
    optim(par=st,fn=nll,method="BFGS",control=list(maxit=maxit,reltol=1e-12)),
    error=function(e)e
  ))
  ok <- vapply(fits,function(z)!inherits(z,"error")&&is.finite(z$value),logical(1))
  if(!any(ok)) stop("All-fixed-effects temporal model optimization failed")
  cv <- vapply(fits,function(z)if(inherits(z,"error"))999L else as.integer(z$convergence),integer(1))
  cand <- which(ok & cv==0L); if(!length(cand)) cand <- which(ok)
  vals <- vapply(fits[cand],function(z)z$value,numeric(1))
  win <- cand[which.min(vals)]; fit <- fits[[win]]

  beta_std <- fit$par[-c(1,2)]
  beta_raw <- beta_std/x_scale
  T_raw <- fit$par[2] + sum(x_center*beta_raw)
  H <- tryCatch(optimHess(fit$par,nll),error=function(e)NULL)
  list(
    gamma=exp(fit$par[1]), T=T_raw, T_standardized=fit$par[2],
    beta=stats::setNames(beta_raw,colnames(X)),
    beta_standardized=stats::setNames(beta_std,colnames(X)),
    x_center=stats::setNames(x_center,colnames(X)),
    x_scale=stats::setNames(x_scale,colnames(X)),
    covariate_names=colnames(X), par=fit$par, hessian=H, nll=fit$value,
    convergence=as.integer(fit$convergence), fit_ok=isTRUE(fit$convergence==0L),
    optimizer_start=names(starts)[win], model="all_fixed_effects_temporal_threshold"
  )
}

all_fixed_effects_threshold <- function(fit, age, time, X) {
  X <- as.matrix(X); storage.mode(X) <- "double"
  if(!identical(colnames(X),as.character(fit$covariate_names)))
    stop("All-fixed-effects design columns do not match fitted transform")
  Xs <- sweep(sweep(X,2,fit$x_center,"-"),2,fit$x_scale,"/")
  xb <- as.vector(Xs %*% fit$beta_standardized)
  fit$T_standardized - fit$gamma*(as.numeric(age)+time) - xb
}
