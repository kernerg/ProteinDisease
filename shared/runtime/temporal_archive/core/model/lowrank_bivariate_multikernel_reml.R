# ============================================================
# Exact bivariate REML with multiple modality kernels
# ============================================================
#
# This engine extends the paper's exact low-rank C0/C10 REML logic to
# multiple random-effect kernels:
#
#   Cov(Y) = sum_m K_m x Sigma_m + I x Sigma_E,
#
# where every Sigma_m and Sigma_E is 2 x 2 and Y=(C0,C10).
#
# Computational strategy
# ----------------------
# For a given model, one modality is selected as the base kernel.  Its
# eigensystem K_b = U diag(lambda) U' is treated exactly as in the current
# single-kernel bivariate REML.  Every additional modality is represented by
# an exact low-rank factor B_m with K_m = B_m B_m'.  The additional kernels
# are integrated with a positive-definite Woodbury update.  No participant-
# level dense covariance matrix is formed during disease fits.
#
# The model-geometry builder precomputes, once for the common cohort,
#
#   A = U' [B_1 ... B_q]
#   S = [B_1 ... B_q]' [B_1 ... B_q],
#
# so disease fits only require the projected phenotypes and these sufficient
# geometry matrices.
#
# IMPORTANT: this file assumes model/lowrank_multivariate_reml.R has already
# been sourced, providing pack_cov(), unpack_cov(), and symm().

if (!exists("pack_cov", mode="function") ||
    !exists("unpack_cov", mode="function")) {
  stop("Source model/lowrank_multivariate_reml.R before lowrank_bivariate_multikernel_reml.R")
}

.mk_symm <- function(x) (x + t(x)) / 2

validate_bivariate_multikernel_problem <- function(x) {
  need <- c("components","base","updates","lambda_base","n_eff",
            "Ycross","Z_base","update_BY","A","S","update_blocks")
  miss <- setdiff(need, names(x))
  if (length(miss)) stop("Multi-kernel problem is missing: ", paste(miss, collapse=", "))
  if (length(x$components) < 1L) stop("At least one random component is required")
  if (!x$base %in% x$components) stop("Base component is not in components")
  if (!identical(as.character(x$updates), setdiff(as.character(x$components), as.character(x$base)))) {
    stop("updates must equal components excluding base, preserving order")
  }
  if (!all(dim(x$Ycross) == c(2L,2L))) stop("Ycross must be 2 x 2")
  if (ncol(x$Z_base) != 2L) stop("Z_base must have two trait columns")
  if (nrow(x$Z_base) != length(x$lambda_base)) stop("Z_base/lambda_base rank mismatch")
  if (any(!is.finite(x$lambda_base)) || any(x$lambda_base <= 0)) stop("Invalid base eigenvalues")
  if (length(x$n_eff) != 1L || !is.finite(x$n_eff) || x$n_eff <= 0) stop("Invalid n_eff")

  q <- nrow(x$update_BY)
  if (q == 0L) {
    if (length(x$updates)) stop("Update components present but update_BY has zero rows")
    if (length(x$A) || length(x$S)) {
      if (nrow(as.matrix(x$A)) != 0L || nrow(as.matrix(x$S)) != 0L)
        stop("Marginal model should have empty A/S")
    }
  } else {
    if (!all(dim(x$A) == c(length(x$lambda_base), q))) stop("A has wrong dimensions")
    if (!all(dim(x$S) == c(q,q))) stop("S has wrong dimensions")
    if (ncol(x$update_BY) != 2L) stop("update_BY must have two trait columns")
    if (sum(x$update_blocks$rank) != q) stop("update block ranks do not sum to q")
    if (!identical(as.character(x$update_blocks$component), as.character(x$updates)))
      stop("update block ordering differs from updates")
  }
  invisible(TRUE)
}

# Evaluate the exact restricted negative log likelihood for supplied covariance
# matrices. Ordinary fixed effects have already been projected out, so the
# likelihood is evaluated directly in the n_eff-dimensional REML residual
# space. Constants independent of covariance parameters are retained to match
# the current single-kernel implementation.
multikernel_bivariate_nll_from_cov <- function(problem, Sigma_components, Sigma_E) {
  validate_bivariate_multikernel_problem(problem)
  components <- as.character(problem$components)
  base <- as.character(problem$base)

  if (!identical(sort(names(Sigma_components)), sort(components)))
    stop("Sigma_components names do not match problem components")
  for (nm in components) {
    S <- as.matrix(Sigma_components[[nm]])
    if (!all(dim(S) == c(2L,2L)) || any(!is.finite(S))) return(1e100)
  }
  Sigma_E <- as.matrix(Sigma_E)
  if (!all(dim(Sigma_E) == c(2L,2L)) || any(!is.finite(Sigma_E))) return(1e100)

  # Base-kernel inverse in the same simultaneously diagonalized trait basis
  # used by model/lowrank_multivariate_reml.R.
  Re <- tryCatch(chol(.mk_symm(Sigma_E)), error=function(e) NULL)
  if (is.null(Re)) return(1e100)
  W0 <- forwardsolve(t(Re), diag(2L))
  ee <- eigen(.mk_symm(W0 %*% Sigma_components[[base]] %*% t(W0)), symmetric=TRUE)
  if (any(!is.finite(ee$values)) || min(ee$values) < -1e-8*max(1,abs(ee$values))) return(1e100)
  d <- pmax(ee$values, 0)
  T0 <- t(W0) %*% ee$vectors

  lambda <- as.numeric(problem$lambda_base)
  w <- 1 / (1 + outer(lambda, d))
  logdet0 <- problem$n_eff * 2*sum(log(diag(Re))) + sum(log1p(outer(lambda,d)))

  Ycross_t <- t(T0) %*% problem$Ycross %*% T0
  Zt <- problem$Z_base %*% T0
  quad0 <- sum(diag(Ycross_t)) + sum((w - 1) * Zt^2)

  q <- nrow(problem$update_BY)
  if (q == 0L) {
    value <- 0.5 * (logdet0 + quad0 + problem$n_eff*2*log(2*pi))
    return(if (is.finite(value)) value else 1e100)
  }

  # Weighted participant-space Gram matrices for the two diagonal trait
  # directions of the base inverse:
  #
  #   G_t = B' W_t B = S + A' diag(w_t-1) A.
  A <- problem$A
  Sgeom <- problem$S
  G <- vector("list",2L)
  for (tt in 1:2) {
    G[[tt]] <- .mk_symm(Sgeom + crossprod(A, sweep(A,1L,w[,tt]-1,"*")))
  }

  BYt <- problem$update_BY %*% T0
  h <- vector("list",2L)
  for (tt in 1:2) {
    h[[tt]] <- as.numeric(
      BYt[,tt] + crossprod(A, (w[,tt]-1) * Zt[,tt])
    )
  }

  # For each update modality Sigma_m=L_m L_m'.  In the base inverse trait
  # coordinates R_m=T0' L_m.  Repeat each 2x2 R_m over the feature columns of
  # that modality, then assemble the 2q x 2q Woodbury matrix from two q x q
  # weighted Gram matrices.  H is positive definite because all update
  # covariance terms are positive semidefinite.
  R1 <- matrix(0, q, 2L)
  R2 <- matrix(0, q, 2L)
  for (ii in seq_len(nrow(problem$update_blocks))) {
    b <- problem$update_blocks[ii,]
    nm <- as.character(b$component)
    rr <- seq.int(as.integer(b$start), as.integer(b$end))
    Lm <- tryCatch(t(chol(.mk_symm(Sigma_components[[nm]]))), error=function(e) NULL)
    if (is.null(Lm)) return(1e100)
    Rm <- t(T0) %*% Lm
    R1[rr,] <- matrix(rep(Rm[1,], each=length(rr)), nrow=length(rr), ncol=2L)
    R2[rr,] <- matrix(rep(Rm[2,], each=length(rr)), nrow=length(rr), ncol=2L)
  }

  scale_gram <- function(M, vr, vc) {
    sweep(sweep(M,1L,vr,"*"),2L,vc,"*")
  }

  H11 <- diag(q)
  H12 <- matrix(0,q,q)
  H22 <- diag(q)
  for (tt in 1:2) {
    Rt <- if (tt == 1L) R1 else R2
    H11 <- H11 + scale_gram(G[[tt]], Rt[,1], Rt[,1])
    H12 <- H12 + scale_gram(G[[tt]], Rt[,1], Rt[,2])
    H22 <- H22 + scale_gram(G[[tt]], Rt[,2], Rt[,2])
  }
  H <- rbind(cbind(H11,H12), cbind(t(H12),H22))
  H <- .mk_symm(H)
  Rh <- tryCatch(chol(H), error=function(e) NULL)
  if (is.null(Rh)) return(1e100)

  b1 <- R1[,1]*h[[1]] + R2[,1]*h[[2]]
  b2 <- R1[,2]*h[[1]] + R2[,2]*h[[2]]
  bb <- c(b1,b2)
  xx <- backsolve(Rh, forwardsolve(t(Rh), bb))
  correction <- sum(bb*xx)
  logdetH <- 2*sum(log(diag(Rh)))

  value <- 0.5 * (
    logdet0 + logdetH + quad0 - correction + problem$n_eff*2*log(2*pi)
  )
  if (is.finite(value)) value else 1e100
}

fit_bivariate_multikernel_reml <- function(problem, marginal_reference=NULL,
                                           maxit=1000L) {
  validate_bivariate_multikernel_problem(problem)
  components <- as.character(problem$components)
  nc <- length(components)
  npar_cov <- 3L
  S0 <- .mk_symm(problem$Ycross / problem$n_eff)

  unpack_all <- function(par) {
    sig <- setNames(vector("list",nc),components)
    pos <- 1L
    for (nm in components) {
      sig[[nm]] <- unpack_cov(par[pos:(pos+npar_cov-1L)],2L)
      pos <- pos+npar_cov
    }
    E <- unpack_cov(par[pos:(pos+npar_cov-1L)],2L)
    list(sigmas=sig, Sigma_E=E)
  }

  nll <- function(par) {
    z <- unpack_all(par)
    multikernel_bivariate_nll_from_cov(problem,z$sigmas,z$Sigma_E)
  }

  # Generic starts plus one start informed by already fitted marginal models.
  make_equal_start <- function(random_fraction) {
    Sr <- (random_fraction/nc) * S0
    c(unlist(rep(list(pack_cov(Sr)),nc),use.names=FALSE),
      pack_cov((1-random_fraction)*S0))
  }
  starts <- list(
    make_equal_start(0.20),
    make_equal_start(0.50),
    make_equal_start(0.05)
  )

  if (!is.null(marginal_reference)) {
    okref <- all(components %in% names(marginal_reference))
    if (okref) {
      sig0 <- lapply(components,function(nm) {
        S <- marginal_reference[[nm]]$Sigma
        if (is.null(S)) return((0.20/nc)*S0)
        .mk_symm(as.matrix(S))/max(1,nc)
      })
      E0s <- lapply(components,function(nm) marginal_reference[[nm]]$Sigma_E)
      E0s <- E0s[vapply(E0s,function(z)!is.null(z)&&all(is.finite(z)),logical(1))]
      E0 <- if (length(E0s)) Reduce("+",lapply(E0s,.mk_symm))/length(E0s) else 0.80*S0
      starts <- c(list(c(unlist(lapply(sig0,pack_cov),use.names=FALSE),pack_cov(E0))),starts)
    }
  }

  one_lower <- c(-15,-5,-15)
  one_upper <- c(  3, 5,  3)
  lower <- rep(one_lower,nc+1L)
  upper <- rep(one_upper,nc+1L)
  one_scale <- c(1,sqrt(max(S0[2,2],1e-8)),1)
  parscale <- rep(one_scale,nc+1L)

  initial_nll <- vapply(starts,nll,numeric(1))
  fits <- lapply(starts,function(s) {
    tryCatch(
      optim(
        par=pmin(pmax(s,lower),upper), fn=nll, method="L-BFGS-B",
        lower=lower, upper=upper,
        control=list(maxit=maxit, parscale=parscale, fnscale=problem$n_eff,
                     ndeps=rep(1e-5,length(s)))
      ),
      error=function(e)e
    )
  })
  valid <- vapply(fits,function(z)!inherits(z,"error")&&is.finite(z$value)&&z$value<1e99,logical(1))
  if (!any(valid)) stop("All multi-kernel bivariate REML starts failed")
  ii <- which(valid)
  vals <- vapply(fits[ii],function(z)z$value,numeric(1))
  best <- fits[[ii[which.min(vals)]]]
  z <- unpack_all(best$par)

  list(
    Sigmas=z$sigmas,
    Sigma_E=z$Sigma_E,
    components=components,
    base=problem$base,
    updates=problem$updates,
    n_traits=2L,
    n_eff=problem$n_eff,
    nll=best$value,
    convergence=best$convergence,
    message=if (is.null(best$message)) "" else as.character(best$message),
    fit_ok=isTRUE(best$convergence==0L)&&is.finite(best$value)&&best$value<1e99,
    optimizer_starts=data.frame(
      start=seq_along(fits),
      initial_nll=initial_nll,
      valid=vapply(fits,function(z)!inherits(z,"error")&&is.finite(z$value),logical(1)),
      nll=vapply(fits,function(z)if(inherits(z,"error"))NA_real_ else z$value,numeric(1)),
      convergence=vapply(fits,function(z)if(inherits(z,"error"))999L else as.integer(z$convergence),integer(1))
    )
  )
}

summarize_bivariate_multikernel <- function(fit, liability_scale,
                                            kernel_trace_mean=NULL,
                                            contrast=c(-1,1)) {
  components <- fit$components
  if (is.null(kernel_trace_mean)) {
    kernel_trace_mean <- setNames(rep(1,length(components)),components)
  }
  if (!all(components %in% names(kernel_trace_mean)))
    stop("Missing kernel trace means")
  cc <- as.numeric(contrast)
  V <- vapply(components,function(nm) {
    as.numeric(t(cc)%*%fit$Sigmas[[nm]]%*%cc) * as.numeric(kernel_trace_mean[[nm]])
  },numeric(1))
  Ve <- as.numeric(t(cc)%*%fit$Sigma_E%*%cc)
  total <- sum(V)+Ve
  frac <- if (is.finite(total)&&total>0) V/total else rep(NA_real_,length(V))
  data.frame(
    component=components,
    V_component_observed=as.numeric(V),
    V_residual_observed=Ve,
    V_total_observed=total,
    fraction_observed=as.numeric(frac),
    H=as.numeric(liability_scale)*as.numeric(frac),
    liability_scale=as.numeric(liability_scale),
    stringsAsFactors=FALSE
  )
}
