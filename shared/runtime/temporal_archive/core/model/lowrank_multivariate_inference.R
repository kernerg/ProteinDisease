# ============================================================
# Inference for primary full-K trivariate temporal REML
# ============================================================
#
# This module ports the covariance-aware temporal inference that was used in
# gcta_pipeline_cumulative/03_fit_temporal_protein_lowrank_trivariate_final.R
# into the current modular ProteinDisease_Paper package.
#
# It deliberately operates on the CURRENT model-ready sufficient statistics:
#   input$Z, input$Yperp, input$lambda, input$n_perp
# and on the CURRENT unrestricted full-K trivariate fit:
#   fit$Sigma_P, fit$Sigma_E, fit$nll.
#
# It provides:
#   * average-information covariance of raw cumulative covariance components;
#   * exact linear propagation to 0-5 / 5-10 interval covariance components;
#   * multivariate delta-method SEs for interval PDV, their difference, and rP;
#   * a constrained full-K REML fit under H0: rP(0-5,5-10)=+1;
#   * the parallel-versus-remodeling decomposition of continuous-time slopes.
#
# IMPORTANT: this inference layer is intended for the primary temporal model
# only: trivariate, k=0, mode=full, no removed/fixed PPC directions.

.inf_symm <- function(x) (x + t(x)) / 2

assert_primary_fullK_trivariate <- function(input, fit=NULL) {
  validate_multivariate_input(input)
  meta <- input$metadata
  if (is.null(meta)) stop("Model input is missing metadata")
  if (!identical(as.character(meta$model_type), "trivariate"))
    stop("Temporal inference requires metadata$model_type='trivariate'")
  if (!identical(as.integer(meta$k), 0L))
    stop("Temporal inference requires k=0")
  if (!identical(as.character(meta$mode), "full"))
    stop("Temporal inference requires mode='full'")
  if (ncol(as.matrix(input$A_removed)) != 0L)
    stop("Temporal inference requires no removed random directions")
  if (ncol(as.matrix(input$Q_fixed)) != 0L)
    stop("Temporal inference requires no additional fixed PPC directions")
  if (!is.null(fit)) {
    if (!identical(as.integer(fit$n_traits), 3L))
      stop("Temporal inference requires a 3-trait fit")
    if (!identical(as.integer(fit$removed_rank), 0L))
      stop("Saved fit has a non-zero removed rank")
    if (!identical(as.integer(fit$fixed_rank), 0L))
      stop("Saved fit has a non-zero fixed rank")
  }
  invisible(TRUE)
}

safe_information_inverse <- function(x) {
  x <- .inf_symm(as.matrix(x))
  ee <- eigen(x, symmetric=TRUE)
  vals <- as.numeric(ee$values)
  scale <- max(abs(vals), 1)
  tol <- scale * length(vals) * .Machine$double.eps
  keep <- vals > tol

  # Preserve the behavior of the previous cumulative pipeline: use the exact
  # inverse when available, otherwise fall back to an eigenvalue pseudoinverse.
  V <- tryCatch(
    solve(x),
    error=function(e) {
      inv <- ifelse(vals > tol, 1/vals, 0)
      ee$vectors %*% diag(inv,nrow=length(inv)) %*% t(ee$vectors)
    }
  )
  V <- .inf_symm(V)

  list(
    vcov=V,
    rank=sum(keep),
    condition_number=if(any(keep)) max(vals[keep])/min(vals[keep]) else Inf,
    min_eigenvalue=min(vals),
    max_eigenvalue=max(vals),
    tolerance=tol
  )
}

sym_basis3 <- function() {
  E <- vector("list", 6L)
  E[[1]] <- matrix(c(1,0,0, 0,0,0, 0,0,0),3,3,byrow=TRUE)
  E[[2]] <- matrix(c(0,1,0, 1,0,0, 0,0,0),3,3,byrow=TRUE)
  E[[3]] <- matrix(c(0,0,1, 0,0,0, 1,0,0),3,3,byrow=TRUE)
  E[[4]] <- matrix(c(0,0,0, 0,1,0, 0,0,0),3,3,byrow=TRUE)
  E[[5]] <- matrix(c(0,0,0, 0,0,1, 0,1,0),3,3,byrow=TRUE)
  E[[6]] <- matrix(c(0,0,0, 0,0,0, 0,0,1),3,3,byrow=TRUE)
  E
}

# Average-information covariance on the RAW unique elements of Sigma_P and
# Sigma_E. This is the sufficient-statistic version of trivariate_ai_vcov()
# from the previous cumulative pipeline.
trivariate_ai_vcov_sufficient <- function(input, fit) {
  assert_primary_fullK_trivariate(input, fit)

  Z <- as.matrix(input$Z)
  Yperp <- .inf_symm(as.matrix(input$Yperp))
  lambda <- as.numeric(input$lambda)
  Sp <- .inf_symm(as.matrix(fit$Sigma_P))
  Se <- .inf_symm(as.matrix(fit$Sigma_E))
  E <- sym_basis3()

  AI <- matrix(0, 12L, 12L)

  # Protein eigenspace contribution.
  for (j in seq_along(lambda)) {
    lam <- lambda[j]
    A <- .inf_symm(Se + lam * Sp)
    Ai <- tryCatch(solve(A), error=function(e) NULL)
    if (is.null(Ai) || any(!is.finite(Ai)))
      stop("Singular covariance in trivariate AI calculation at spectral direction ", j)

    q <- Ai %*% Z[j,]
    H0 <- vapply(E, function(B) as.numeric(B %*% q), numeric(3L))
    H <- cbind(lam * H0, H0)
    AI <- AI + 0.5 * crossprod(H, Ai %*% H)
  }

  # Protein-orthogonal residual-space contribution.
  Sei <- tryCatch(solve(Se), error=function(e) NULL)
  if (is.null(Sei) || any(!is.finite(Sei)))
    stop("Residual covariance is singular in trivariate AI calculation")
  Wperp <- Sei %*% Yperp %*% Sei

  for (a in 1:6) {
    for (b in a:6) {
      value <- 0.5 * sum(diag(E[[a]] %*% Sei %*% E[[b]] %*% Wperp))
      aa <- a + 6L
      bb <- b + 6L
      AI[aa,bb] <- AI[aa,bb] + value
      if (aa != bb) AI[bb,aa] <- AI[bb,aa] + value
    }
  }

  AI <- .inf_symm(AI)
  inv <- safe_information_inverse(AI)

  nm <- c(
    "Vp_C0","CovP_C0_C5","CovP_C0_C10","Vp_C5","CovP_C5_C10","Vp_C10",
    "Ve_C0","CovE_C0_C5","CovE_C0_C10","Ve_C5","CovE_C5_C10","Ve_C10"
  )
  dimnames(AI) <- list(nm,nm)
  dimnames(inv$vcov) <- list(nm,nm)

  c(list(AI=AI), inv)
}

interval_contrast_matrix <- function() {
  matrix(c(-1,1,0, 0,-1,1), 2, 3, byrow=TRUE,
         dimnames=list(c("0to5","5to10"),c("C0","C5","C10")))
}

extract_sym2 <- function(S) c(S[1,1], S[1,2], S[2,2])

interval_covariance_map <- function() {
  E <- sym_basis3()
  C <- interval_contrast_matrix()
  J3 <- sapply(E, function(B) extract_sym2(C %*% B %*% t(C)))
  J <- matrix(0, 6L, 12L)
  J[1:3,1:6] <- J3
  J[4:6,7:12] <- J3
  rownames(J) <- c("Vp_0to5","CovP","Vp_5to10","Ve_0to5","CovE","Ve_5to10")
  colnames(J) <- c(
    "Vp_C0","CovP_C0_C5","CovP_C0_C10","Vp_C5","CovP_C5_C10","Vp_C10",
    "Ve_C0","CovE_C0_C5","CovE_C0_C10","Ve_C5","CovE_C5_C10","Ve_C10"
  )
  J
}

interval_covariance_from_fit <- function(fit) {
  C <- interval_contrast_matrix()
  list(
    Sigma_P=.inf_symm(C %*% fit$Sigma_P %*% t(C)),
    Sigma_E=.inf_symm(C %*% fit$Sigma_E %*% t(C))
  )
}

select_liability_scale <- function(metadata, interval, liability_model) {
  tab <- .as_scale_table(metadata$liability_scales)
  hit <- tab[
    as.character(tab$interval) == as.character(interval) &
      as.character(tab$liability_model) == as.character(liability_model),
    ,drop=FALSE
  ]
  if (nrow(hit) != 1L)
    stop("Expected exactly one liability-scale row for interval=", interval,
         ", model=", liability_model, "; found ", nrow(hit))
  if (!isTRUE(as.logical(hit$scale_valid[1])) ||
      !is.finite(as.numeric(hit$scale[1])) || as.numeric(hit$scale[1]) <= 0)
    stop("Invalid liability-scale multiplier for interval=", interval,
         ", model=", liability_model)
  liability_scale_with_normalization(hit)
}

numeric_jacobian_safe <- function(f, x, rel_step=1e-5) {
  x_names <- names(x)
  x <- as.numeric(x)
  names(x) <- x_names
  y0 <- f(x)
  if (is.null(names(y0))) names(y0) <- paste0("metric",seq_along(y0))
  J <- matrix(NA_real_, length(y0), length(x),
              dimnames=list(names(y0), names(x)))

  for (j in seq_along(x)) {
    h <- max(abs(x[j]), 1e-6) * rel_step
    xp <- x; xm <- x
    xp[j] <- xp[j] + h
    xm[j] <- xm[j] - h
    yp <- suppressWarnings(f(xp))
    ym <- suppressWarnings(f(xm))

    if (all(is.finite(yp)) && all(is.finite(ym))) {
      J[,j] <- (yp - ym)/(2*h)
    } else if (all(is.finite(yp)) && all(is.finite(y0))) {
      J[,j] <- (yp - y0)/h
    } else if (all(is.finite(ym)) && all(is.finite(y0))) {
      J[,j] <- (y0 - ym)/h
    }
  }
  J
}

temporal_derived_metrics <- function(theta, scale_0to5, scale_5to10,
                                     kernel_trace_remainder=1) {
  p11 <- unname(theta[1]); p12 <- unname(theta[2]); p22 <- unname(theta[3])
  e11 <- unname(theta[4]); e12 <- unname(theta[5]); e22 <- unname(theta[6])
  kt <- as.numeric(kernel_trace_remainder)

  vp1 <- kt * p11
  vp12 <- kt * p12
  vp2 <- kt * p22

  den1 <- vp1 + e11
  den2 <- vp2 + e22
  H1 <- if (is.finite(den1) && den1 > 0) liability_variance_from_components(vp1,e11,scale_0to5) else NA_real_
  H2 <- if (is.finite(den2) && den2 > 0) liability_variance_from_components(vp2,e22,scale_5to10) else NA_real_
  rP <- if (is.finite(vp1) && is.finite(vp2) && vp1 > 0 && vp2 > 0)
    vp12/sqrt(vp1*vp2) else NA_real_
  covP_liability <- if (is.finite(rP) && is.finite(H1) && is.finite(H2) && H1 >= 0 && H2 >= 0)
    rP * sqrt(H1*H2) else NA_real_

  c(
    PDV_0to5=H1,
    PDV_5to10=H2,
    delta_H=H1-H2,
    CovP_liability=covP_liability,
    rP=rP
  )
}

temporal_delta_inference <- function(input, fit, ai_result,
                                     early_interval="0-5 years",
                                     late_interval="5-10 years",
                                     liability_model="age_linear") {
  assert_primary_fullK_trivariate(input, fit)
  meta <- input$metadata
  scale1 <- select_liability_scale(meta, early_interval, liability_model)
  scale2 <- select_liability_scale(meta, late_interval, liability_model)
  kt <- as.numeric(meta$kernel_trace_remainder)
  if (!is.finite(kt) || kt <= 0) stop("Invalid metadata$kernel_trace_remainder")

  ints <- interval_covariance_from_fit(fit)
  J_interval <- interval_covariance_map()
  Vinterval <- .inf_symm(J_interval %*% ai_result$vcov %*% t(J_interval))
  dimnames(Vinterval) <- list(rownames(J_interval),rownames(J_interval))

  theta <- c(
    ints$Sigma_P[1,1], ints$Sigma_P[1,2], ints$Sigma_P[2,2],
    ints$Sigma_E[1,1], ints$Sigma_E[1,2], ints$Sigma_E[2,2]
  )
  names(theta) <- rownames(J_interval)

  f <- function(z) temporal_derived_metrics(
    z, scale_0to5=scale1, scale_5to10=scale2,
    kernel_trace_remainder=kt
  )
  est <- f(theta)
  if (any(!is.finite(est)))
    stop("Non-finite temporal derived point estimate")
  J <- numeric_jacobian_safe(f, theta)
  if (any(!is.finite(J))) stop("Non-finite delta-method Jacobian")
  Vout <- .inf_symm(J %*% Vinterval %*% t(J))
  dimnames(Vout) <- list(names(est),names(est))
  se <- sqrt(pmax(diag(Vout),0))
  names(se) <- names(est)

  z_delta <- if (is.finite(se["delta_H"]) && se["delta_H"] > 0)
    est["delta_H"]/se["delta_H"] else NA_real_
  p_delta <- if (is.finite(z_delta)) 2*pnorm(-abs(z_delta)) else NA_real_

  row <- data.frame(
    PDV_0to5=unname(est["PDV_0to5"]),
    SE_0to5=unname(se["PDV_0to5"]),
    CI_low_0to5=unname(est["PDV_0to5"]-1.96*se["PDV_0to5"]),
    CI_high_0to5=unname(est["PDV_0to5"]+1.96*se["PDV_0to5"]),
    PDV_5to10=unname(est["PDV_5to10"]),
    SE_5to10=unname(se["PDV_5to10"]),
    CI_low_5to10=unname(est["PDV_5to10"]-1.96*se["PDV_5to10"]),
    CI_high_5to10=unname(est["PDV_5to10"]+1.96*se["PDV_5to10"]),
    cov_PDV_0to5_5to10=unname(Vout["PDV_0to5","PDV_5to10"]),
    delta_H=unname(est["delta_H"]),
    SE_delta_H=unname(se["delta_H"]),
    z_delta_H=unname(z_delta),
    p_delta_H=unname(p_delta),
    r_P_early_late=unname(est["rP"]),
    rP_se=unname(se["rP"]),
    rP_CI_low=unname(est["rP"]-1.96*se["rP"]),
    rP_CI_high=unname(est["rP"]+1.96*se["rP"]),
    CovP_liability=unname(est["CovP_liability"]),
    CovP_liability_se=unname(se["CovP_liability"]),
    liability_model=liability_model,
    scale_0to5=scale1,
    scale_5to10=scale2,
    stringsAsFactors=FALSE
  )

  list(
    row=row,
    interval_theta=theta,
    interval_jacobian=J_interval,
    interval_vcov=Vinterval,
    derived_jacobian=J,
    derived_vcov=Vout
  )
}

# Exact full-K spectral REML likelihood from the current sufficient statistics.
# There are no removed directions and no extra fixed PPC effects in this use.
fullK_nll_sufficient <- function(Sigma_P, Sigma_E, Z, Yperp, lambda, n_perp) {
  Sigma_P <- .inf_symm(as.matrix(Sigma_P))
  Sigma_E <- .inf_symm(as.matrix(Sigma_E))
  Z <- as.matrix(Z)
  Yperp <- .inf_symm(as.matrix(Yperp))
  lambda <- as.numeric(lambda)
  m <- ncol(Z)
  if (m != 3L) stop("fullK_nll_sufficient currently expects three traits")

  Re <- tryCatch(chol(Sigma_E), error=function(e) NULL)
  if (is.null(Re)) return(1e100)
  Sigma_E_inv <- chol2inv(Re)
  perp <- as.numeric(n_perp) * 2*sum(log(diag(Re))) +
    sum(Yperp * t(Sigma_E_inv))

  A0 <- matrix(numeric(0),nrow=length(lambda),ncol=0L)
  op <- make_lowrank_remainder_operator(Sigma_P,Sigma_E,lambda,A0)
  if (is.null(op) || !is.finite(op$logdet)) return(1e100)
  y <- as.vector(t(Z))
  Vy <- op$apply_inv(y)
  quad <- as.numeric(crossprod(y,Vy))
  n_eff <- length(lambda) + as.numeric(n_perp)
  value <- 0.5*(perp + op$logdet + quad + n_eff*m*log(2*pi))
  if (!is.finite(value)) 1e100 else value
}

# Constrained null covariance in the basis W=(C0, C5-C0, C10-C5).
make_rP1_protein_covariance <- function(par) {
  S01 <- unpack_cov(par[1:3],2L)
  a <- exp(par[4])
  v0 <- S01[1,1]; c01 <- S01[1,2]; v1 <- S01[2,2]
  matrix(c(
    v0,    c01,    a*c01,
    c01,   v1,     a*v1,
    a*c01, a*v1,   a^2*v1
  ),3,3,byrow=TRUE)
}

fit_trivariate_rP1_sufficient <- function(input, unrestricted_fit, maxit=1200L) {
  assert_primary_fullK_trivariate(input, unrestricted_fit)

  T_w <- matrix(c(1,0,0, -1,1,0, 0,-1,1),3,3,byrow=TRUE)
  Z_w <- as.matrix(input$Z) %*% t(T_w)
  Yperp_w <- .inf_symm(T_w %*% as.matrix(input$Yperp) %*% t(T_w))
  lambda <- as.numeric(input$lambda)
  n_perp <- as.numeric(input$n_perp)

  Sp_w <- .inf_symm(T_w %*% unrestricted_fit$Sigma_P %*% t(T_w))
  Se_w <- .inf_symm(T_w %*% unrestricted_fit$Sigma_E %*% t(T_w))

  S01_start <- Sp_w[1:2,1:2,drop=FALSE]
  a_start <- sqrt(pmax(Sp_w[3,3]/pmax(Sp_w[2,2],1e-12),1e-8))
  base_start <- c(pack_cov(S01_start), log(a_start), pack_cov(Se_w))
  starts <- list(
    base_start,
    replace(base_start,4,base_start[4]+log(.8)),
    replace(base_start,4,base_start[4]+log(1.2))
  )
  lower <- c(-15,-5,-15,-5, -15,-5,-15,-5,-5,-15)
  upper <- c(  3, 5,  3, 5,   3, 5,  3, 5, 5,  3)

  nll <- function(par) {
    Sp <- make_rP1_protein_covariance(par)
    Se <- unpack_cov(par[5:10],3L)
    fullK_nll_sufficient(Sp,Se,Z_w,Yperp_w,lambda,n_perp)
  }

  n_eff <- length(lambda)+n_perp
  fits <- lapply(starts,function(s) {
    tryCatch(
      optim(
        par=pmin(pmax(s,lower),upper), fn=nll, method="L-BFGS-B",
        lower=lower, upper=upper,
        control=list(maxit=maxit,fnscale=n_eff,ndeps=rep(1e-5,length(s)))
      ),
      error=function(e)e
    )
  })
  ok <- which(vapply(fits,function(z)!inherits(z,"error")&&is.finite(z$value)&&z$value<1e99,logical(1)))
  if (!length(ok)) stop("All constrained rP=1 REML starts failed")
  vals <- vapply(fits[ok],function(z)z$value,numeric(1))
  best_idx <- ok[which.min(vals)]
  best <- fits[[best_idx]]

  Sp_null <- make_rP1_protein_covariance(best$par)
  Se_null <- unpack_cov(best$par[5:10],3L)
  r_null <- Sp_null[2,3]/sqrt(Sp_null[2,2]*Sp_null[3,3])

  # Recompute the unrestricted likelihood in both bases as a strict port check.
  nll_unrestricted_original <- fullK_nll_sufficient(
    unrestricted_fit$Sigma_P,unrestricted_fit$Sigma_E,
    input$Z,input$Yperp,lambda,n_perp
  )
  nll_unrestricted_W <- fullK_nll_sufficient(
    Sp_w,Se_w,Z_w,Yperp_w,lambda,n_perp
  )

  list(
    Sigma_P_interval_basis=Sp_null,
    Sigma_E_interval_basis=Se_null,
    nll=best$value,
    convergence=best$convergence,
    message=if(is.null(best$message))"" else as.character(best$message),
    par=best$par,
    best_start=best_idx,
    fit_ok=isTRUE(best$convergence==0L)&&is.finite(best$value)&&best$value<1e99,
    rP_null=r_null,
    nll_unrestricted_original=nll_unrestricted_original,
    nll_unrestricted_interval_basis=nll_unrestricted_W,
    nll_saved=as.numeric(unrestricted_fit$nll),
    nll_saved_minus_recomputed=as.numeric(unrestricted_fit$nll)-nll_unrestricted_original,
    nll_basis_difference=nll_unrestricted_W-nll_unrestricted_original,
    optimizer_starts=data.frame(
      start=seq_along(fits),
      valid=vapply(fits,function(z)!inherits(z,"error")&&is.finite(z$value),logical(1)),
      nll=vapply(fits,function(z)if(inherits(z,"error"))NA_real_ else z$value,numeric(1)),
      convergence=vapply(fits,function(z)if(inherits(z,"error"))999L else as.integer(z$convergence),integer(1))
    )
  )
}

# Decompose the temporal-slope variance into the part parallel to the midpoint
# effect vector and the orthogonal remodeling part.
temporal_parallel_remodeling <- function(sigma0_sq, sigma0T, sigmaT_sq) {
  if (!all(is.finite(c(sigma0_sq,sigma0T,sigmaT_sq))) ||
      sigma0_sq <= 0 || sigmaT_sq <= 0) {
    return(list(
      r_intercept_slope=NA_real_,
      parallel_fraction=NA_real_,
      remodeling_fraction=NA_real_,
      parallel_variance=NA_real_,
      remodeling_variance=NA_real_,
      direction=NA_character_
    ))
  }
  r <- sigma0T/sqrt(sigma0_sq*sigmaT_sq)
  r <- max(-1,min(1,r))
  fp <- r^2
  parallel_var <- sigma0T^2/sigma0_sq
  remodeling_var <- max(0,sigmaT_sq-parallel_var)
  list(
    r_intercept_slope=r,
    parallel_fraction=fp,
    remodeling_fraction=1-fp,
    parallel_variance=parallel_var,
    remodeling_variance=remodeling_var,
    direction=if(r<0)"attenuation" else if(r>0)"amplification" else "none"
  )
}

# ============================================================
# Disease-specific inference for the primary full-K bivariate PDV
# ============================================================
# These functions use the same average-information construction as the
# trivariate temporal inference above, but for the primary C0/C10 fit.  They
# therefore provide a model-based SE for the exact PDV point estimate plotted
# in Fig. 2a, rather than borrowing the SE from the direct-incidence GCTA
# sensitivity analysis.

assert_primary_fullK_bivariate <- function(input, fit=NULL) {
  validate_multivariate_input(input)
  meta <- input$metadata
  if (is.null(meta)) stop("Model input is missing metadata")
  if (!identical(as.character(meta$model_type), "bivariate"))
    stop("Primary PDV inference requires metadata$model_type='bivariate'")
  if (!identical(as.integer(meta$k), 0L)) stop("Primary PDV inference requires k=0")
  if (!identical(as.character(meta$mode), "full")) stop("Primary PDV inference requires mode='full'")
  if (ncol(as.matrix(input$A_removed)) != 0L) stop("Primary PDV inference requires no removed random directions")
  if (ncol(as.matrix(input$Q_fixed)) != 0L) stop("Primary PDV inference requires no additional fixed PPC directions")
  if (!is.null(fit)) {
    if (!identical(as.integer(fit$n_traits), 2L)) stop("Primary PDV inference requires a 2-trait fit")
    if (!identical(as.integer(fit$removed_rank), 0L)) stop("Saved fit has a non-zero removed rank")
    if (!identical(as.integer(fit$fixed_rank), 0L)) stop("Saved fit has a non-zero fixed rank")
  }
  invisible(TRUE)
}

sym_basis2 <- function() {
  list(
    matrix(c(1,0,0,0),2,2,byrow=TRUE),
    matrix(c(0,1,1,0),2,2,byrow=TRUE),
    matrix(c(0,0,0,1),2,2,byrow=TRUE)
  )
}

bivariate_ai_vcov_sufficient <- function(input, fit) {
  assert_primary_fullK_bivariate(input, fit)
  Z <- as.matrix(input$Z)
  Yperp <- .inf_symm(as.matrix(input$Yperp))
  lambda <- as.numeric(input$lambda)
  Sp <- .inf_symm(as.matrix(fit$Sigma_P))
  Se <- .inf_symm(as.matrix(fit$Sigma_E))
  E <- sym_basis2()
  AI <- matrix(0, 6L, 6L)

  # Protein eigenspace contribution.
  for (j in seq_along(lambda)) {
    lam <- lambda[j]
    A <- .inf_symm(Se + lam * Sp)
    Ai <- tryCatch(solve(A), error=function(e) NULL)
    if (is.null(Ai) || any(!is.finite(Ai)))
      stop("Singular covariance in bivariate AI calculation at spectral direction ", j)
    q <- Ai %*% Z[j,]
    H0 <- vapply(E, function(B) as.numeric(B %*% q), numeric(2L))
    H <- cbind(lam * H0, H0)
    AI <- AI + 0.5 * crossprod(H, Ai %*% H)
  }

  # Protein-orthogonal residual-space contribution.
  Sei <- tryCatch(solve(Se), error=function(e) NULL)
  if (is.null(Sei) || any(!is.finite(Sei)))
    stop("Residual covariance is singular in bivariate AI calculation")
  Wperp <- Sei %*% Yperp %*% Sei
  for (a in 1:3) {
    for (b in a:3) {
      value <- 0.5 * sum(diag(E[[a]] %*% Sei %*% E[[b]] %*% Wperp))
      aa <- a + 3L; bb <- b + 3L
      AI[aa,bb] <- AI[aa,bb] + value
      if (aa != bb) AI[bb,aa] <- AI[bb,aa] + value
    }
  }

  AI <- .inf_symm(AI)
  inv <- safe_information_inverse(AI)
  nm <- c("Vp_C0","CovP_C0_C10","Vp_C10","Ve_C0","CovE_C0_C10","Ve_C10")
  dimnames(AI) <- list(nm,nm)
  dimnames(inv$vcov) <- list(nm,nm)
  c(list(AI=AI), inv)
}

bivariate_pdv_inference <- function(input, fit,
                                    interval=NULL,
                                    liability_model=NULL) {
  assert_primary_fullK_bivariate(input, fit)
  meta <- input$metadata
  if (is.null(interval)) interval <- meta$primary_interval
  if (is.null(liability_model)) liability_model <- meta$primary_liability_model
  if (is.null(meta$contrasts$incident_0to10)) stop("Missing incident_0to10 contrast")
  cvec <- as.numeric(meta$contrasts$incident_0to10)
  if (length(cvec) != 2L) stop("incident_0to10 contrast must have length 2")
  kt <- as.numeric(meta$kernel_trace_remainder)
  if (!is.finite(kt) || kt <= 0) stop("Invalid metadata$kernel_trace_remainder")
  scl <- select_liability_scale(meta, interval, liability_model)

  ai <- bivariate_ai_vcov_sufficient(input, fit)
  E <- sym_basis2()
  dvar <- vapply(E, function(B) as.numeric(t(cvec) %*% B %*% cvec), numeric(1L))
  vp_kernel <- as.numeric(t(cvec) %*% fit$Sigma_P %*% cvec)
  ve <- as.numeric(t(cvec) %*% fit$Sigma_E %*% cvec)
  vp <- kt * vp_kernel
  den <- vp + ve
  if (!is.finite(den) || den <= 0) stop("Non-positive incident variance denominator")
  pdv_obs <- vp / den
  pdv_liab <- liability_variance_from_components(vp,ve,scl)

  # Delta method for the selected normalization, using the raw covariance-element
  # AI covariance.  The liability multiplier is treated as fixed, matching the
  # uncertainty convention used elsewhere in the manuscript.
  dh <- liability_variance_gradient(vp,ve,scl)
  dH_dVp <- unname(dh["vp"])
  dH_dVe <- unname(dh["ve"])
  grad <- c(dH_dVp * kt * dvar, dH_dVe * dvar)
  names(grad) <- colnames(ai$vcov)
  var_pdv <- as.numeric(t(grad) %*% ai$vcov %*% grad)
  se_pdv <- if (is.finite(var_pdv) && var_pdv >= 0) sqrt(var_pdv) else NA_real_
  z <- if (is.finite(se_pdv) && se_pdv > 0) pdv_liab / se_pdv else NA_real_
  p <- if (is.finite(z)) 2 * pnorm(-abs(z)) else NA_real_

  list(
    PDV_liability=pdv_liab,
    SE_PDV_liability=se_pdv,
    z_PDV=z,
    p_PDV=p,
    PDV_observed=pdv_obs,
    scale=scl,
    gradient=grad,
    ai=ai
  )
}
