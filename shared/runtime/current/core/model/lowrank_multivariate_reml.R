# ============================================================
# Generic low-rank multivariate REML model (2 or 3 traits)
# ============================================================
#
# PURPOSE
# -------
# This file contains ONLY the statistical model. It knows nothing about UK
# Biobank paths, ICD codes, Olink proteins, PPC numbering, or follow-up windows.
#
# It fits m cumulative traits (m = 2 or 3 in this project) under
#
#   Cov(Y) = K_remainder \otimes Sigma_P + I \otimes Sigma_E,
#
# where
#
#   K_full      = U diag(lambda) U'
#   K_remainder = U [diag(lambda) - A_removed A_removed'] U'.
#
# Optional phenotype-specific fixed effects are represented by Q_fixed in the
# same spectral basis. The likelihood is evaluated exactly in the low-rank
# spectral space using a Woodbury downdate; no dense N x N kernel is formed.
#
# MODEL-READY INPUT CONTRACT
# --------------------------
# input is a list with:
#   Z         : r x m matrix, U'Y after ordinary covariate projection
#   Yperp     : m x m residual cross-product outside span(U)
#   lambda    : length-r positive eigenvalues of K_full
#   n_perp    : residual degrees of freedom outside span(U)
#   A_removed : r x q matrix; q=0 gives the full protein kernel
#   Q_fixed   : r x f matrix; f=0 means no additional fixed directions
#   metadata  : optional descriptive information, ignored by the likelihood
#
# The same function therefore fits:
#   * bivariate C0/C10 models (m=2), and
#   * trivariate C0/C5/C10 models (m=3).
#
# Liability conversion and temporal contrasts are deliberately handled by
# separate post-processing code.

symm <- function(x) (x + t(x)) / 2

.n_cov_par <- function(m) m * (m + 1L) / 2L

# Parameterization: lower-triangular Cholesky factor. Diagonal entries are
# exponentiated so Sigma is positive definite; off-diagonals are unconstrained.
unpack_cov <- function(p, m) {
  if (length(p) != .n_cov_par(m)) stop("Wrong number of covariance parameters")
  L <- matrix(0, m, m)
  z <- 1L
  for (i in seq_len(m)) {
    for (j in seq_len(i)) {
      L[i,j] <- if (i == j) exp(p[z]) else p[z]
      z <- z + 1L
    }
  }
  tcrossprod(L)
}

pack_cov <- function(S) {
  S <- symm(as.matrix(S))
  m <- nrow(S)
  if (ncol(S) != m) stop("Covariance matrix must be square")
  ridge <- max(diag(S), 1e-8) * 1e-8
  L <- t(chol(S + diag(ridge, m)))
  out <- numeric(.n_cov_par(m))
  z <- 1L
  for (i in seq_len(m)) {
    for (j in seq_len(i)) {
      out[z] <- if (i == j) log(L[i,j]) else L[i,j]
      z <- z + 1L
    }
  }
  out
}

validate_multivariate_input <- function(x, allowed_m=c(2L,3L)) {
  need <- c("Z", "Yperp", "lambda", "n_perp", "A_removed", "Q_fixed")
  miss <- setdiff(need, names(x))
  if (length(miss)) stop("Model input is missing: ", paste(miss, collapse=", "))

  Z <- as.matrix(x$Z)
  Yperp <- as.matrix(x$Yperp)
  lambda <- as.numeric(x$lambda)
  A <- as.matrix(x$A_removed)
  Q <- as.matrix(x$Q_fixed)
  m <- ncol(Z)

  if (!m %in% allowed_m) stop("This pipeline expects 2 or 3 trait columns; found ", m)
  if (!all(dim(Yperp) == c(m,m))) stop("Yperp must be m x m")
  if (nrow(Z) != length(lambda)) stop("nrow(Z) must equal length(lambda)")
  if (nrow(A) != length(lambda)) stop("A_removed has wrong number of rows")
  if (nrow(Q) != length(lambda)) stop("Q_fixed has wrong number of rows")
  if (length(x$n_perp) != 1L || x$n_perp < 0) stop("n_perp must be one non-negative scalar")
  if (any(!is.finite(Z)) || any(!is.finite(Yperp)) || any(!is.finite(lambda)))
    stop("Non-finite phenotype/spectral values")
  if (any(lambda <= 0)) stop("All lambda values must be positive")

  invisible(TRUE)
}

# Exact inverse/log-determinant machinery for the spectral covariance
#
#   blockdiag_j(Sigma_E + lambda_j Sigma_P)
#       - (A_removed A_removed') \otimes Sigma_P.
#
# The second term is a low-rank downdate, handled with Woodbury identities.
make_lowrank_remainder_operator <- function(Sigma_P, Sigma_E, lambda, A_removed) {
  r <- length(lambda)
  m <- nrow(Sigma_P)
  q <- ncol(A_removed)

  # Simultaneously diagonalize the small trait covariance pair. This is
  # exactly the same block inverse, with only one m-by-m eigendecomposition
  # per likelihood evaluation instead of r separate Cholesky operations.
  Re <- tryCatch(chol(symm(Sigma_E)),error=function(e) NULL)
  if (is.null(Re)) return(NULL)
  W0 <- forwardsolve(t(Re),diag(m))
  ee <- eigen(symm(W0 %*% Sigma_P %*% t(W0)),symmetric=TRUE)
  if (any(!is.finite(ee$values)) || min(ee$values)< -1e-8*max(1,abs(ee$values))) return(NULL)
  d <- pmax(ee$values,0)
  T0 <- t(W0) %*% ee$vectors
  ld <- outer(lambda,d)
  invscale <- 1/(1+ld)
  logdet_D <- r*2*sum(log(diag(Re)))+sum(log1p(ld))
  Dinv <- array(0,dim=c(m,m,r))
  for (i in seq_len(m)) for (j in seq_len(m))
    Dinv[i,j,] <- as.numeric(invscale %*% (T0[i,]*T0[j,]))

  apply_Dinv <- function(B) {
    if (is.null(dim(B))) B <- matrix(B,ncol=1L)
    out <- matrix(0,nrow(B),ncol(B))
    for (i in seq_len(m)) {
      ii <- seq.int(i,r*m,by=m)
      for (j in seq_len(m)) {
        jj <- seq.int(j,r*m,by=m)
        out[ii,] <- out[ii,,drop=FALSE]+sweep(B[jj,,drop=FALSE],1,Dinv[i,j,],"*")
      }
    }
    out
  }

  if (q == 0L) {
    return(list(logdet=logdet_D, apply_inv=apply_Dinv, correction_rank=0L))
  }

  Lp <- tryCatch(t(chol(symm(Sigma_P))), error=function(e) NULL)
  if (is.null(Lp)) return(NULL)

  # Uc Uc' = (A_removed A_removed') \otimes Sigma_P.
  Uc <- kronecker(A_removed, Lp)
  W <- apply_Dinv(Uc)
  H <- symm(diag(ncol(Uc)) - crossprod(Uc, W))
  Rh <- tryCatch(chol(H), error=function(e) NULL)
  if (is.null(Rh)) return(NULL)
  Hinv <- chol2inv(Rh)

  apply_inv <- function(B) {
    if (is.null(dim(B))) B <- matrix(B, ncol=1L)
    DB <- apply_Dinv(B)
    DB + W %*% (Hinv %*% crossprod(Uc, DB))
  }

  list(
    logdet = logdet_D + 2*sum(log(diag(Rh))),
    apply_inv = apply_inv,
    correction_rank = ncol(Uc)
  )
}

fit_multivariate_lowrank_reml <- function(input, maxit=4000L) {
  validate_multivariate_input(input)

  Z <- as.matrix(input$Z)
  Yperp <- symm(as.matrix(input$Yperp))
  lambda <- as.numeric(input$lambda)
  n_perp <- as.integer(input$n_perp)
  A_removed <- as.matrix(input$A_removed)
  Q_fixed <- as.matrix(input$Q_fixed)

  r <- length(lambda)
  m <- ncol(Z)
  n_eff <- r + n_perp
  npar_cov <- .n_cov_par(m)

  # as.vector(t(Z)) gives one m-trait block per spectral direction.
  y <- as.vector(t(Z))

  # Each fixed spectral direction gets a separate coefficient for every trait.
  X <- if (ncol(Q_fixed)) kronecker(Q_fixed, diag(m)) else matrix(numeric(0), r*m, 0L)
  pfix <- ncol(X)

  Ycross <- symm(Yperp + crossprod(Z))
  S0 <- Ycross / n_eff

  starts <- list(
    c(pack_cov(0.20*S0), pack_cov(0.80*S0)),
    c(pack_cov(0.50*S0), pack_cov(0.50*S0)),
    c(pack_cov(0.05*S0), pack_cov(0.95*S0))
  )

  # Diagonal Cholesky parameters use log-scale bounds; off-diagonals use broad
  # symmetric bounds, matching the bivariate implementation's conventions.
  one_cov_lower <- numeric(npar_cov)
  one_cov_upper <- numeric(npar_cov)
  z <- 1L
  for (i in seq_len(m)) {
    for (j in seq_len(i)) {
      if (i == j) {
        one_cov_lower[z] <- -15
        one_cov_upper[z] <- 3
      } else {
        one_cov_lower[z] <- -5
        one_cov_upper[z] <- 5
      }
      z <- z + 1L
    }
  }
  lower <- c(one_cov_lower, one_cov_lower)
  upper <- c(one_cov_upper, one_cov_upper)

  nll <- function(par) {
    Sigma_P <- unpack_cov(par[seq_len(npar_cov)], m)
    Sigma_E <- unpack_cov(par[npar_cov + seq_len(npar_cov)], m)

    Re <- tryCatch(chol(Sigma_E), error=function(e) NULL)
    if (is.null(Re)) return(1e100)
    Sigma_E_inv <- chol2inv(Re)

    # Protein-orthogonal directions contain residual covariance only.
    perp <- n_perp * 2*sum(log(diag(Re))) + sum(Yperp * t(Sigma_E_inv))

    op <- make_lowrank_remainder_operator(Sigma_P, Sigma_E, lambda, A_removed)
    if (is.null(op) || !is.finite(op$logdet)) return(1e100)

    Vy <- op$apply_inv(y)
    quad <- as.numeric(crossprod(y, Vy))
    logdet_fixed <- 0

    if (pfix) {
      VX <- op$apply_inv(X)
      M <- symm(crossprod(X, VX))
      Rm <- tryCatch(chol(M), error=function(e) NULL)
      if (is.null(Rm)) return(1e100)
      Minv <- chol2inv(Rm)
      b <- as.numeric(crossprod(X, Vy))
      quad <- quad - as.numeric(crossprod(b, Minv %*% b))
      logdet_fixed <- 2*sum(log(diag(Rm)))
    }

    value <- 0.5 * (
      perp + op$logdet + logdet_fixed + quad +
      (n_eff*m - pfix)*log(2*pi)
    )
    if (!is.finite(value)) 1e100 else value
  }

  # Standardize optimizer step sizes: log diagonals are order one, while
  # raw Cholesky off-diagonals scale with phenotype SD. Optimize mean NLL
  # to avoid false convergence after a huge trial step hits the penalty.
  covariance_parscale <- numeric(npar_cov)
  zi <- 1L
  for (ii in seq_len(m)) for (jj in seq_len(ii)) {
    covariance_parscale[zi] <- if (ii == jj) 1 else sqrt(max(S0[ii,ii],1e-8))
    zi <- zi+1L
  }
  parscale <- rep(covariance_parscale,2L)
  initial_nll <- vapply(starts,nll,numeric(1))
  fits <- lapply(starts, function(s) {
    tryCatch(
      optim(
        par=pmin(pmax(s, lower), upper),
        fn=nll,
        method="L-BFGS-B",
        lower=lower,
        upper=upper,
        control=list(maxit=maxit, parscale=parscale, fnscale=n_eff, ndeps=rep(1e-5,length(s)))
      ),
      error=function(e) e
    )
  })

  ok <- which(vapply(
    fits,
    function(z) !inherits(z,"error") && is.finite(z$value) && z$value < 1e99,
    logical(1)
  ))
  if (!length(ok)) stop("All multivariate REML starts failed")

  vals <- vapply(fits[ok], function(z) z$value, numeric(1))
  best <- fits[[ok[which.min(vals)]]]
  Sigma_P <- unpack_cov(best$par[seq_len(npar_cov)], m)
  Sigma_E <- unpack_cov(best$par[npar_cov + seq_len(npar_cov)], m)

  op <- make_lowrank_remainder_operator(Sigma_P, Sigma_E, lambda, A_removed)
  beta <- numeric(0)
  vcov_beta <- matrix(numeric(0),0L,0L)
  if (pfix) {
    VX <- op$apply_inv(X)
    M <- symm(crossprod(X,VX))
    vcov_beta <- solve(M)
    beta <- as.numeric(vcov_beta %*% crossprod(X, op$apply_inv(y)))
  }

  list(
    Sigma_P=Sigma_P,
    Sigma_E=Sigma_E,
    par=best$par,
    covariance_parameterization="lower_cholesky_log_diagonal",
    beta=beta,
    vcov_beta=vcov_beta,
    n_traits=m,
    trait_names=colnames(Z),
    nll=best$value,
    convergence=best$convergence,
    message=if (is.null(best$message)) "" else as.character(best$message),
    fit_ok=isTRUE(best$convergence==0L) && is.finite(best$value) && best$value < 1e99,
    n_eff=n_eff,
    spectral_rank=r,
    removed_rank=ncol(A_removed),
    fixed_rank=ncol(Q_fixed),
    optimizer_starts=data.frame(
      start=seq_along(fits),
      initial_nll=initial_nll,
      valid=vapply(fits, function(z) !inherits(z,"error") && is.finite(z$value), logical(1)),
      nll=vapply(fits, function(z) if (inherits(z,"error")) NA_real_ else z$value, numeric(1)),
      convergence=vapply(fits, function(z) if (inherits(z,"error")) 999L else as.integer(z$convergence), integer(1))
    )
  )
}

# Generic variance/covariance of arbitrary linear trait contrasts.
contrast_covariance <- function(fit, contrast1, contrast2=contrast1) {
  c1 <- as.numeric(contrast1)
  c2 <- as.numeric(contrast2)
  if (length(c1) != fit$n_traits || length(c2) != fit$n_traits)
    stop("Contrast length must equal the number of fitted traits")
  list(
    protein_kernel_scale=as.numeric(t(c1) %*% fit$Sigma_P %*% c2),
    residual=as.numeric(t(c1) %*% fit$Sigma_E %*% c2)
  )
}

# Fixed-effect variance/covariance for arbitrary contrasts. Coefficients are
# ordered by fixed direction, with m phenotype coefficients adjacent.
fixed_contrast_covariance <- function(fit, contrast1, contrast2=contrast1) {
  k <- fit$fixed_rank
  m <- fit$n_traits
  c1 <- as.numeric(contrast1)
  c2 <- as.numeric(contrast2)
  if (length(c1) != m || length(c2) != m)
    stop("Contrast length must equal the number of fitted traits")
  if (k == 0L) {
    return(list(raw=0, noise_correction=0, bias_corrected=0,
                coefficients1=numeric(0), coefficients2=numeric(0)))
  }

  B <- matrix(fit$beta, nrow=m, ncol=k)
  d1 <- as.numeric(c1 %*% B)
  d2 <- as.numeric(c2 %*% B)
  L1 <- kronecker(diag(k), matrix(c1, nrow=1L))
  L2 <- kronecker(diag(k), matrix(c2, nrow=1L))
  V12 <- L1 %*% fit$vcov_beta %*% t(L2)

  raw <- sum(d1*d2) / fit$n_eff
  noise <- sum(diag(V12)) / fit$n_eff
  list(
    raw=raw,
    noise_correction=noise,
    bias_corrected=raw-noise,
    coefficients1=d1,
    coefficients2=d2
  )
}
