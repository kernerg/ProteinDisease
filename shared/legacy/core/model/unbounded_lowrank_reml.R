# ============================================================
# Unbounded low-rank REML: interval-basis full-K multivariate REML
# ============================================================
#
# PURPOSE
# -------
# Production implementation of the interval-basis model validated in the
# temporal diagnostics.  unbounded low-rank REML is the SAME Gaussian multivariate likelihood
# as the cumulative-trait model, but it is optimized in coordinates where the
# incident interval variance component is represented directly.
#
# Bivariate:
#   (C0, C10) -> (D0_10, C0),  D0_10 = C10 - C0
#
# Trivariate:
#   (C0, C5, C10) -> (D0_5, D5_10, C0)
#
# The random/kernel component Sigma_K is an arbitrary symmetric matrix.  It is
# NOT required to be positive semidefinite.  Sigma_E remains positive definite,
# and every total spectral covariance
#
#   Sigma_E + lambda_j Sigma_K
#
# must be positive definite.  This is the multivariate analogue of allowing an
# unconstrained scalar variance component while retaining a valid total
# covariance model.
#
# CURRENT SCOPE
# -------------
# This module handles the single full kernel (K=0) model only.  That covers the
# PDV and temporal full-proteome/full-SNP analyses.  PPC-removal and multi-kernel
# cross-modality models require separate operators and are intentionally not
# silently approximated here.
#
# DEPENDENCY
# ----------
# Source model/lowrank_multivariate_reml.R before this file.  We reuse its
# validated input contract plus residual-covariance Cholesky parameterization.

.unbounded_reml_require_base <- function() {
  need <- c("validate_multivariate_input", "unpack_cov", "contrast_covariance",
            "fixed_contrast_covariance")
  miss <- need[!vapply(need, exists, logical(1), mode="function", inherits=TRUE)]
  if (length(miss)) {
    stop("unbounded low-rank REML requires model/lowrank_multivariate_reml.R first; missing: ",
         paste(miss, collapse=", "))
  }
  invisible(TRUE)
}


unbounded_reml_or <- function(x,y) {
  if (is.null(x) || !length(x)) y else x
}

unbounded_reml_symm <- function(x) (as.matrix(x) + t(as.matrix(x))) / 2

unbounded_reml_sym_pairs <- function(m) {
  out <- vector("list", m*(m+1L)/2L)
  z <- 1L
  for (i in seq_len(m)) {
    for (j in i:m) {
      out[[z]] <- c(i,j)
      z <- z + 1L
    }
  }
  out
}

unbounded_reml_pack_raw_sym <- function(S) {
  S <- unbounded_reml_symm(S)
  vapply(unbounded_reml_sym_pairs(nrow(S)), function(ij) S[ij[1],ij[2]], numeric(1))
}

unbounded_reml_unpack_raw_sym <- function(v, m) {
  pairs <- unbounded_reml_sym_pairs(m)
  if (length(v) != length(pairs)) stop("Wrong number of raw symmetric parameters")
  S <- matrix(0, m, m)
  for (k in seq_along(pairs)) {
    i <- pairs[[k]][1]
    j <- pairs[[k]][2]
    S[i,j] <- v[k]
    S[j,i] <- v[k]
  }
  S
}

# Exact inverse of the lower-Cholesky/log-diagonal packing used by
# lowrank_multivariate_reml.R.  Unlike pack_cov(), this does not add a ridge.
unbounded_reml_pack_cov_exact <- function(S) {
  S <- unbounded_reml_symm(S)
  m <- nrow(S)
  R <- tryCatch(chol(S), error=function(e) NULL)
  if (is.null(R)) stop("Residual covariance is not positive definite")
  L <- t(R)
  out <- numeric(m*(m+1L)/2L)
  z <- 1L
  for (i in seq_len(m)) {
    for (j in seq_len(i)) {
      out[z] <- if (i == j) log(L[i,j]) else L[i,j]
      z <- z + 1L
    }
  }
  out
}

unbounded_reml_pd_floor <- function(S, relative_floor=1e-10) {
  S <- unbounded_reml_symm(S)
  ee <- eigen(S, symmetric=TRUE)
  fl <- max(1e-12, max(abs(ee$values), 1) * relative_floor)
  out <- ee$vectors %*% diag(pmax(ee$values, fl), nrow=length(ee$values)) %*% t(ee$vectors)
  unbounded_reml_symm(out)
}

# ------------------------------------------------------------------
# Basis definitions and transformations
# ------------------------------------------------------------------

unbounded_reml_bivariate_basis <- function() {
  T <- cbind(
    D0_10 = c(-1, 1),
    C0    = c( 1, 0)
  )
  rownames(T) <- c("C0","C10")
  list(
    T=T,
    old_traits=c("C0","C10"),
    new_traits=c("D0_10","C0"),
    target_dims=1L,
    contrasts=list(incident_0to10=c(1,0))
  )
}

unbounded_reml_trivariate_basis <- function() {
  T <- cbind(
    D0_5  = c(-1, 1, 0),
    D5_10 = c( 0,-1, 1),
    C0    = c( 1, 0, 0)
  )
  rownames(T) <- c("C0","C5","C10")
  list(
    T=T,
    old_traits=c("C0","C5","C10"),
    new_traits=c("D0_5","D5_10","C0"),
    target_dims=c(1L,2L),
    contrasts=list(
      early_0to5=c(1,0,0),
      late_5to10=c(0,1,0),
      incident_0to10=c(1,1,0)
    )
  )
}

unbounded_reml_transform_covariance <- function(S, T) {
  T <- as.matrix(T)
  S <- as.matrix(S)
  if (nrow(S) != ncol(S) || nrow(S) != nrow(T))
    stop("Covariance and basis transformation dimensions do not match")
  unbounded_reml_symm(t(T) %*% S %*% T)
}

unbounded_reml_inverse_transform_covariance <- function(S_new, T) {
  T <- as.matrix(T)
  S_new <- as.matrix(S_new)
  if (nrow(S_new) != ncol(S_new) || nrow(S_new) != ncol(T))
    stop("Covariance and basis transformation dimensions do not match")
  Ti <- solve(T)
  unbounded_reml_symm(t(Ti) %*% S_new %*% Ti)
}

unbounded_reml_transform_input <- function(input, basis) {
  .unbounded_reml_require_base()
  validate_multivariate_input(input)

  T <- as.matrix(basis$T)
  if (abs(abs(det(T))-1) > 1e-10)
    stop("unbounded low-rank REML basis transformation must have |det(T)|=1")

  Z <- as.matrix(input$Z)
  traits <- colnames(Z)
  if (is.null(traits)) traits <- input$metadata$traits
  jj <- match(basis$old_traits, traits)
  if (anyNA(jj)) {
    stop("Could not identify unbounded low-rank REML source traits. Expected ",
         paste(basis$old_traits,collapse=","), "; found ", paste(traits,collapse=","))
  }

  Z0 <- Z[,jj,drop=FALSE]
  Y0 <- as.matrix(input$Yperp)[jj,jj,drop=FALSE]

  out <- input
  out$Z <- Z0 %*% T
  out$Yperp <- unbounded_reml_symm(t(T) %*% Y0 %*% T)
  colnames(out$Z) <- basis$new_traits
  dimnames(out$Yperp) <- list(basis$new_traits,basis$new_traits)

  if (is.null(out$metadata)) out$metadata <- list()
  out$metadata$traits_original <- basis$old_traits
  out$metadata$traits <- basis$new_traits
  out$metadata$contrasts_original <- out$metadata$contrasts
  out$metadata$contrasts <- basis$contrasts
  out$metadata$unbounded_lowrank_reml <- TRUE
  out$metadata$unbounded_reml_basis <- "interval"
  out$metadata$unbounded_reml_transform <- T
  out$metadata$unbounded_reml_target_dims <- basis$target_dims
  out$metadata$unbounded_reml_covariance_constraint <-
    "component symmetric unconstrained; residual and total covariance positive definite"
  out
}

unbounded_reml_transform_fit <- function(fit, T, new_trait_names=NULL) {
  out <- fit
  out$Sigma_P <- unbounded_reml_transform_covariance(fit$Sigma_P, T)
  out$Sigma_E <- unbounded_reml_transform_covariance(fit$Sigma_E, T)
  out$n_traits <- ncol(T)
  if (!is.null(new_trait_names)) out$trait_names <- new_trait_names
  out
}

unbounded_reml_inverse_transform_fit <- function(fit, T, old_trait_names=NULL) {
  out <- fit
  out$Sigma_P <- unbounded_reml_inverse_transform_covariance(fit$Sigma_P, T)
  out$Sigma_E <- unbounded_reml_inverse_transform_covariance(fit$Sigma_E, T)
  out$n_traits <- nrow(T)
  if (!is.null(old_trait_names)) out$trait_names <- old_trait_names
  out
}

# Construct an optional optimizer seed by replacing selected diagonal component
# entries in a reference fit.  This is useful when a matched scalar estimate is
# available (for example, the temporal SNP diagnostics).  Values are starts
# only; they are never fixed during unbounded low-rank REML optimization.
unbounded_reml_make_diagonal_seed <- function(reference_fit, target_dims, values,
                                       label="external_diagonal_seed",
                                       zero_target_offdiagonals=FALSE) {
  Sp <- unbounded_reml_symm(reference_fit$Sigma_P)
  target_dims <- as.integer(target_dims)
  values <- as.numeric(values)
  if (length(target_dims)!=length(values))
    stop("target_dims and values must have the same length")
  if (any(target_dims<1L | target_dims>nrow(Sp))) stop("Invalid target_dims")
  for (j in seq_along(target_dims)) {
    ii <- target_dims[j]
    if (is.finite(values[j])) Sp[ii,ii] <- values[j]
  }
  if (isTRUE(zero_target_offdiagonals)) {
    for (ii in target_dims) {
      Sp[ii,-ii] <- 0
      Sp[-ii,ii] <- 0
    }
    for (j in seq_along(target_dims)) {
      ii <- target_dims[j]
      if (is.finite(values[j])) Sp[ii,ii] <- values[j]
    }
  }
  list(label=label,Sigma_P=unbounded_reml_symm(Sp))
}

# ------------------------------------------------------------------
# Exact full-K likelihood for arbitrary symmetric kernel component
# ------------------------------------------------------------------

unbounded_reml_validate_fullK_input <- function(input) {
  .unbounded_reml_require_base()
  validate_multivariate_input(input)
  if (ncol(as.matrix(input$A_removed)) != 0L)
    stop("unbounded low-rank REML production engine currently requires full K (A_removed empty)")
  if (ncol(as.matrix(input$Q_fixed)) != 0L)
    stop("unbounded low-rank REML production engine currently requires no spectral fixed add-back (Q_fixed empty)")
  invisible(TRUE)
}

unbounded_reml_fullK_nll_from_covariances <- function(input, Sigma_P, Sigma_E,
                                               return_diagnostics=FALSE) {
  unbounded_reml_validate_fullK_input(input)

  Z <- as.matrix(input$Z)
  Yperp <- unbounded_reml_symm(input$Yperp)
  lambda <- as.numeric(input$lambda)
  n_perp <- as.integer(input$n_perp)
  m <- ncol(Z)
  r <- length(lambda)
  n_eff <- r+n_perp

  Sigma_P <- unbounded_reml_symm(Sigma_P)
  Sigma_E <- unbounded_reml_symm(Sigma_E)
  if (!all(dim(Sigma_P)==c(m,m)) || !all(dim(Sigma_E)==c(m,m)))
    stop("Sigma_P/Sigma_E dimensions do not match trait count")

  Re <- tryCatch(chol(Sigma_E),error=function(e) NULL)
  if (is.null(Re)) {
    if (return_diagnostics) return(list(nll=Inf,min_total_factor=-Inf,
                                        min_eig_component=min(eigen(Sigma_P,symmetric=TRUE,only.values=TRUE)$values),
                                        min_eig_residual=NA_real_))
    return(Inf)
  }

  # Whiten by Sigma_E and diagonalize the generalized kernel component.
  W0 <- forwardsolve(t(Re),diag(m))
  B <- unbounded_reml_symm(W0 %*% Sigma_P %*% t(W0))
  ee <- tryCatch(eigen(B,symmetric=TRUE),error=function(e) NULL)
  if (is.null(ee) || any(!is.finite(ee$values))) {
    if (return_diagnostics) return(list(nll=Inf,min_total_factor=-Inf,
                                        min_eig_component=NA_real_,min_eig_residual=min(eigen(Sigma_E,symmetric=TRUE,only.values=TRUE)$values)))
    return(Inf)
  }

  d <- as.numeric(ee$values)
  scales <- 1+outer(lambda,d)
  min_total_factor <- min(scales)
  if (any(!is.finite(scales)) || min_total_factor <= 1e-10) {
    if (return_diagnostics) return(list(
      nll=Inf,
      min_total_factor=min_total_factor,
      min_eig_component=min(eigen(Sigma_P,symmetric=TRUE,only.values=TRUE)$values),
      min_eig_residual=min(eigen(Sigma_E,symmetric=TRUE,only.values=TRUE)$values)
    ))
    return(Inf)
  }

  T0 <- t(W0) %*% ee$vectors
  Zt <- Z %*% T0
  logdet_spec <- r*2*sum(log(diag(Re))) + sum(log(scales))
  quad_spec <- sum(Zt^2/scales)

  Sei <- chol2inv(Re)
  logdet_perp <- n_perp*2*sum(log(diag(Re)))
  quad_perp <- sum(Yperp*t(Sei))

  value <- 0.5*(logdet_spec+quad_spec+logdet_perp+quad_perp+n_eff*m*log(2*pi))
  if (!is.finite(value)) value <- Inf

  if (!return_diagnostics) return(value)
  list(
    nll=value,
    min_total_factor=min_total_factor,
    min_eig_component=min(eigen(Sigma_P,symmetric=TRUE,only.values=TRUE)$values),
    min_eig_residual=min(eigen(Sigma_E,symmetric=TRUE,only.values=TRUE)$values)
  )
}

unbounded_reml_make_zero_reference <- function(input) {
  unbounded_reml_validate_fullK_input(input)
  Z <- as.matrix(input$Z)
  n_eff <- length(input$lambda)+as.integer(input$n_perp)
  S0 <- unbounded_reml_symm((as.matrix(input$Yperp)+crossprod(Z))/n_eff)
  Se <- unbounded_reml_pd_floor(S0)
  list(
    Sigma_P=matrix(0,ncol(Z),ncol(Z)),
    Sigma_E=Se,
    n_traits=ncol(Z),
    trait_names=colnames(Z),
    nll=unbounded_reml_fullK_nll_from_covariances(input,matrix(0,ncol(Z),ncol(Z)),Se),
    convergence=0L,
    fit_ok=TRUE,
    reference_type="zero_component"
  )
}

# ------------------------------------------------------------------
# unbounded low-rank REML optimizer
# ------------------------------------------------------------------

fit_unbounded_reml_fullK <- function(input, reference_fit=NULL, target_dims=NULL,
                              extra_component_starts=list(), maxit=4000L,
                              total_pd_floor=1e-10) {
  unbounded_reml_validate_fullK_input(input)

  Z <- as.matrix(input$Z)
  Yperp <- unbounded_reml_symm(input$Yperp)
  lambda <- as.numeric(input$lambda)
  n_perp <- as.integer(input$n_perp)
  r <- length(lambda)
  m <- ncol(Z)
  q <- m*(m+1L)/2L
  n_eff <- r+n_perp

  if (is.null(target_dims)) target_dims <- seq_len(m)
  target_dims <- as.integer(target_dims)
  if (!length(target_dims) || any(target_dims<1L | target_dims>m))
    stop("target_dims must index fitted traits")

  Ycross <- unbounded_reml_symm(Yperp+crossprod(Z))
  S0 <- Ycross/n_eff
  kernel_trace <- as.numeric(unbounded_reml_or(input$metadata$kernel_trace_remainder, (sum(lambda)/n_eff)))
  if (!is.finite(kernel_trace) || kernel_trace<=0) kernel_trace <- sum(lambda)/n_eff

  nll_par <- function(par) {
    Sp <- unbounded_reml_unpack_raw_sym(par[seq_len(q)],m)
    Se <- unpack_cov(par[q+seq_len(q)],m)
    val <- unbounded_reml_fullK_nll_from_covariances(input,Sp,Se)
    if (!is.finite(val)) 1e100 else val
  }

  if (is.null(reference_fit)) reference_fit <- unbounded_reml_make_zero_reference(input)
  if (is.null(reference_fit$Sigma_P) || is.null(reference_fit$Sigma_E))
    stop("reference_fit must contain Sigma_P and Sigma_E")
  reference_fit$Sigma_P <- unbounded_reml_symm(reference_fit$Sigma_P)
  reference_fit$Sigma_E <- unbounded_reml_symm(reference_fit$Sigma_E)

  ref_par <- c(unbounded_reml_pack_raw_sym(reference_fit$Sigma_P),
               unbounded_reml_pack_cov_exact(reference_fit$Sigma_E))
  ref_nll_recomputed <- nll_par(ref_par)
  ref_nll_stored <- as.numeric(unbounded_reml_or(reference_fit$nll, NA_real_))
  ref_nll_diff <- if (is.finite(ref_nll_stored)) ref_nll_recomputed-ref_nll_stored else NA_real_

  # Raw component bounds are deliberately symmetric; they impose no sign
  # restriction on diagonal variance-component estimates.
  extra_abs <- 0
  if (length(extra_component_starts)) {
    vals <- vapply(extra_component_starts,function(z) {
      if (is.null(z$Sigma_P)) return(0)
      max(abs(as.matrix(z$Sigma_P)),na.rm=TRUE)
    },numeric(1))
    extra_abs <- max(vals,0,na.rm=TRUE)
  }
  pbound <- max(1,20*max(abs(S0),abs(reference_fit$Sigma_P),extra_abs,na.rm=TRUE))
  lowerP <- rep(-pbound,q); upperP <- rep(pbound,q)

  lowerE <- upperE <- numeric(q)
  z <- 1L
  for (i in seq_len(m)) for (j in seq_len(i)) {
    if (i==j) { lowerE[z] <- -15; upperE[z] <- 3 }
    else      { lowerE[z] <-  -5; upperE[z] <- 5 }
    z <- z+1L
  }
  lower <- c(lowerP,lowerE); upper <- c(upperP,upperE)

  pscaleP <- rep(max(max(abs(S0)),1e-3),q)
  pscaleE <- numeric(q)
  z <- 1L
  for (i in seq_len(m)) for (j in seq_len(i)) {
    pscaleE[z] <- if (i==j) 1 else sqrt(max(S0[i,i],1e-8))
    z <- z+1L
  }
  parscale <- c(pscaleP,pscaleE)

  starts <- list(); labels <- character()
  add_start <- function(Sp,label,Se=NULL) {
    Sp <- unbounded_reml_symm(Sp)
    if (is.null(Se)) Se <- unbounded_reml_pd_floor(S0-kernel_trace*Sp)
    par <- tryCatch(c(unbounded_reml_pack_raw_sym(Sp),unbounded_reml_pack_cov_exact(Se)),error=function(e) NULL)
    if (is.null(par)) return(invisible(FALSE))
    par <- pmin(pmax(par,lower),upper)
    vv <- nll_par(par)
    if (is.finite(vv) && vv<1e99) {
      starts[[length(starts)+1L]] <<- par
      labels <<- c(labels,label)
      return(invisible(TRUE))
    }
    invisible(FALSE)
  }

  add_start(reference_fit$Sigma_P,"reference",reference_fit$Sigma_E)
  add_start(matrix(0,m,m),"zero_component",unbounded_reml_pd_floor(S0))

  if (length(extra_component_starts)) {
    for (kk in seq_along(extra_component_starts)) {
      st <- extra_component_starts[[kk]]
      if (is.null(st$Sigma_P)) next
      add_start(st$Sigma_P,unbounded_reml_or(st$label, paste0("extra_",kk)),unbounded_reml_or(st$Sigma_E, NULL))
    }
  }

  # Direct signed starts on the scientifically targeted interval variances.
  # The scale is based on empirical trait variance divided by mean kernel trace.
  base_diag <- diag(S0)/max(kernel_trace,1e-8)
  if (length(target_dims)==1L) {
    for (frac in c(-0.75,-0.50,-0.25,-0.10,0.10,0.25,0.50)) {
      Sp <- matrix(0,m,m)
      ii <- target_dims[1]
      Sp[ii,ii] <- frac*base_diag[ii]
      add_start(Sp,paste0("signed_",frac))
    }
  } else if (length(target_dims)==2L) {
    patterns <- rbind(
      c(-.50, 0), c(0,-.50), c(-.50,-.50), c(-.25,-.25), c(-.10,-.10),
      c(-.25,.10), c(.10,-.25), c(.10,.10), c(.25,.25), c(.50,.50)
    )
    for (kk in seq_len(nrow(patterns))) {
      Sp <- matrix(0,m,m)
      for (jj in seq_along(target_dims)) {
        ii <- target_dims[jj]
        Sp[ii,ii] <- patterns[kk,jj]*base_diag[ii]
      }
      add_start(Sp,paste0("signed_pattern_",kk))
    }
  }

  if (!length(starts)) stop("Could not construct any valid unbounded low-rank REML starts")
  keys <- vapply(starts,function(p) paste(signif(p,12),collapse="|"),character(1))
  keep <- !duplicated(keys)
  starts <- starts[keep]; labels <- labels[keep]
  initial_nll <- vapply(starts,nll_par,numeric(1))

  fits <- lapply(starts,function(st) {
    tryCatch(
      optim(par=st,fn=nll_par,method="L-BFGS-B",lower=lower,upper=upper,
            control=list(maxit=maxit,parscale=parscale,fnscale=n_eff,
                         ndeps=rep(1e-5,length(st)))),
      error=function(e) e
    )
  })

  # ----------------------------------------------------------------
  # Boundary-release fallback.
  #
  # The direct interval-basis PSD initializer can lie extremely close
  # to a component-covariance PSD boundary.  The unrestricted model
  # permits Sigma_P to cross that boundary provided the total spectral
  # covariance remains positive definite.  At such points the default
  # finite-difference step can sample an invalid side of the objective,
  # causing L-BFGS-B line-search failure before it discovers a very
  # nearby unrestricted solution.
  #
  # Only if optimization from the reference start fails, probe small
  # perturbations of each raw symmetric Sigma_P parameter around the
  # reference and optimize valid probes with a smaller derivative step.
  # This is a general numerical fallback, not a disease-specific rule.
  # ----------------------------------------------------------------
  ref_idx <- which(labels=="reference")

  reference_failed <- FALSE
  if (length(ref_idx)==1L) {
    ff_ref <- fits[[ref_idx]]
    reference_failed <-
      inherits(ff_ref,"error") ||
      !isTRUE(as.integer(ff_ref$convergence)==0L)
  }

  if (reference_failed) {
    ref_par_local <- starts[[ref_idx]]

    release_steps <- c(1e-5,3e-5,1e-4)
    release_starts <- list()
    release_labels <- character()

    for (kk in seq_len(q)) {
      for (ss in release_steps) {
        for (sgn in c(-1,1)) {
          pp <- ref_par_local

          # Step is expressed in the same scaled coordinates used by optim.
          pp[kk] <- pp[kk] + sgn*ss*parscale[kk]

          if (pp[kk] < lower[kk] || pp[kk] > upper[kk])
            next

          vv <- nll_par(pp)
          if (!is.finite(vv) || vv>=1e99)
            next

          release_starts[[length(release_starts)+1L]] <- pp
          release_labels <- c(
            release_labels,
            sprintf(
              "boundary_release_P%d_%s%.0e",
              kk,
              if (sgn<0) "minus_" else "plus_",
              ss
            )
          )
        }
      }
    }

    if (length(release_starts)) {
      release_fits <- lapply(release_starts,function(st) {
        tryCatch(
          optim(
            par=st,
            fn=nll_par,
            method="L-BFGS-B",
            lower=lower,
            upper=upper,
            control=list(
              maxit=maxit,
              parscale=parscale,
              fnscale=n_eff,
              ndeps=rep(3e-6,length(st))
            )
          ),
          error=function(e) e
        )
      })

      starts <- c(starts,release_starts)
      labels <- c(labels,release_labels)
      fits <- c(fits,release_fits)
      initial_nll <- c(
        initial_nll,
        vapply(release_starts,nll_par,numeric(1))
      )
    }
  }

  candidate_par <- starts
  candidate_label <- paste0(labels,"_initial")
  candidate_conv <- rep(NA_integer_,length(starts))
  candidate_is_optimized <- rep(FALSE,length(starts))

  for (kk in seq_along(fits)) {
    ff <- fits[[kk]]
    if (!inherits(ff,"error")) {
      vv <- nll_par(ff$par)
      if (is.finite(vv) && vv<1e99) {
        candidate_par[[length(candidate_par)+1L]] <- ff$par
        candidate_label <- c(candidate_label,paste0(labels[kk],"_optim"))
        candidate_conv <- c(candidate_conv,as.integer(ff$convergence))
        candidate_is_optimized <- c(candidate_is_optimized,TRUE)
      }
    }
  }

  candidate_nll <- vapply(candidate_par,nll_par,numeric(1))
  good <- is.finite(candidate_nll) & candidate_nll<1e99
  if (!any(good)) stop("All unbounded low-rank REML candidates failed")
  gidx <- which(good)
  best_value <- min(candidate_nll[good])

  # If an initial point and a converged optimized point are numerically tied,
  # prefer the converged optimized solution.  This avoids falsely marking a
  # valid boundary/tie solution as non-converged merely because the untouched
  # initial point differs by floating-point noise.
  winner_tolerance <- max(1e-8,1e-10*max(1,abs(best_value)))
  tied <- gidx[candidate_nll[gidx] <= best_value+winner_tolerance]
  tied_converged <- tied[candidate_is_optimized[tied] & !is.na(candidate_conv[tied]) & candidate_conv[tied]==0L]
  winner <- if (length(tied_converged)) {
    tied_converged[which.min(candidate_nll[tied_converged])]
  } else {
    tied[which.min(candidate_nll[tied])]
  }

  best_par <- candidate_par[[winner]]
  best_nll <- candidate_nll[winner]
  Sp <- unbounded_reml_unpack_raw_sym(best_par[seq_len(q)],m)
  Se <- unpack_cov(best_par[q+seq_len(q)],m)
  dg <- unbounded_reml_fullK_nll_from_covariances(input,Sp,Se,return_diagnostics=TRUE)

  winner_optimized <- candidate_is_optimized[winner]
  winner_convergence <- candidate_conv[winner]
  optimizer_converged <- isTRUE(winner_optimized) && isTRUE(winner_convergence==0L)

  starts_table <- data.frame(
    label=labels,
    initial_nll=initial_nll,
    optimized_nll=vapply(fits,function(ff) {
      if (inherits(ff,"error")) NA_real_ else nll_par(ff$par)
    },numeric(1)),
    convergence=vapply(fits,function(ff) {
      if (inherits(ff,"error")) 999L else as.integer(ff$convergence)
    },integer(1)),
    stringsAsFactors=FALSE
  )

  list(
    Sigma_P=unbounded_reml_symm(Sp),
    Sigma_E=unbounded_reml_symm(Se),
    par=best_par,
    covariance_parameterization="raw_symmetric_component__residual_lower_cholesky_log_diagonal",
    beta=numeric(0),
    vcov_beta=matrix(numeric(0),0L,0L),
    n_traits=m,
    trait_names=colnames(Z),
    nll=best_nll,
    convergence=winner_convergence,
    message="",
    fit_ok=is.finite(best_nll) && dg$min_total_factor>total_pd_floor && optimizer_converged,
    optimizer_converged=optimizer_converged,
    winner_is_optimized=winner_optimized,
    optimizer_winner=candidate_label[winner],
    winner_selection_tolerance=winner_tolerance,
    n_eff=n_eff,
    spectral_rank=r,
    removed_rank=0L,
    fixed_rank=0L,
    min_total_factor=dg$min_total_factor,
    min_eig_component=dg$min_eig_component,
    min_eig_residual=dg$min_eig_residual,
    reference_nll_stored=ref_nll_stored,
    reference_nll_recomputed=ref_nll_recomputed,
    reference_nll_difference=ref_nll_diff,
    nll_gain_vs_reference=ref_nll_recomputed-best_nll,
    optimizer_starts=starts_table,
    unbounded_lowrank_reml=TRUE,
    basis="interval"
  )
}

# ------------------------------------------------------------------
# Canonical production unbounded low-rank REML fitting sequence
# ------------------------------------------------------------------
#
# IMPORTANT: unbounded low-rank REML must be initialized from a PSD REML fit performed
# DIRECTLY in the interval-difference basis.  A covariance matrix obtained by fitting
# in cumulative coordinates and then transforming it is likelihood-equivalent,
# but it is not guaranteed to be numerically identical to the direct interval-basis
# optimum.  J30 exposed that distinction: the transformed point caused an
# L-BFGS-B convergence-code failure at the direct interval-basis PSD boundary.
# Production therefore uses the direct interval-basis PSD initializer together with
# a local unrestricted boundary-release fallback when optimization from that point fails.
#
# Keep this as the single shared production sequence used by the main
# bivariate/trivariate scripts and by any secondary analysis that calls them.
# The low-level unrestricted optimizer fit_unbounded_reml_fullK() remains unchanged.
fit_unbounded_reml_direct_psd <- function(input, target_dims=NULL,
                                   extra_component_starts=list(),
                                   maxit=4000L, total_pd_floor=1e-10) {
  unbounded_reml_validate_fullK_input(input)
  if (!exists("fit_multivariate_lowrank_reml", mode="function", inherits=TRUE)) {
    stop("fit_unbounded_reml_direct_psd requires model/lowrank_multivariate_reml.R")
  }

  psd_fit <- fit_multivariate_lowrank_reml(input, maxit=maxit)
  if (!isTRUE(psd_fit$fit_ok) || !is.finite(psd_fit$nll)) {
    stop("Direct interval-basis PSD REML fit failed; convergence=",
         unbounded_reml_or(psd_fit$convergence, NA_integer_),
         ", nll=", unbounded_reml_or(psd_fit$nll, NA_real_))
  }

  fit <- fit_unbounded_reml_fullK(
    input=input,
    reference_fit=psd_fit,
    target_dims=target_dims,
    extra_component_starts=extra_component_starts,
    maxit=maxit,
    total_pd_floor=total_pd_floor
  )

  # Explicit provenance fields make it impossible to confuse this with the
  # historical transformed-cumulative initializer.
  fit$initialization <- "direct_interval_basis_PSD_REML"
  fit$direct_interval_PSD_nll <- as.numeric(psd_fit$nll)
  fit$direct_interval_PSD_convergence <- as.integer(psd_fit$convergence)
  fit$direct_interval_PSD_fit_ok <- isTRUE(psd_fit$fit_ok)

  list(psd_fit=psd_fit, fit=fit)
}

# ------------------------------------------------------------------
# Invariance checks
# ------------------------------------------------------------------

unbounded_reml_basis_invariance_check <- function(original_input, original_fit,
                                           transformed_input, basis,
                                           tolerance=1e-4) {
  transformed_reference <- unbounded_reml_transform_fit(
    original_fit,basis$T,basis$new_traits
  )
  nll_original_recomputed <- unbounded_reml_fullK_nll_from_covariances(
    original_input,original_fit$Sigma_P,original_fit$Sigma_E
  )
  nll_transformed_reference <- unbounded_reml_fullK_nll_from_covariances(
    transformed_input,transformed_reference$Sigma_P,transformed_reference$Sigma_E
  )
  stored <- as.numeric(unbounded_reml_or(original_fit$nll, NA_real_))
  diff_basis <- nll_transformed_reference-nll_original_recomputed
  diff_stored <- if (is.finite(stored)) nll_original_recomputed-stored else NA_real_
  data.frame(
    original_nll_stored=stored,
    original_nll_recomputed=nll_original_recomputed,
    transformed_reference_nll=nll_transformed_reference,
    transformed_minus_original=diff_basis,
    recomputed_minus_stored=diff_stored,
    tolerance=tolerance,
    basis_invariant=is.finite(diff_basis) && abs(diff_basis)<=tolerance,
    production_likelihood_reproduced=!is.finite(diff_stored) || abs(diff_stored)<=tolerance
  )
}

unbounded_reml_fitted_basis_roundtrip_check <- function(original_input, transformed_input,
                                                 fitted_D, basis,
                                                 tolerance=1e-6) {
  cumulative_fit <- unbounded_reml_inverse_transform_fit(fitted_D,basis$T,basis$old_traits)
  nll_D <- unbounded_reml_fullK_nll_from_covariances(
    transformed_input,fitted_D$Sigma_P,fitted_D$Sigma_E
  )
  nll_C <- unbounded_reml_fullK_nll_from_covariances(
    original_input,cumulative_fit$Sigma_P,cumulative_fit$Sigma_E
  )
  data.frame(
    nll_interval_basis=nll_D,
    nll_cumulative_basis=nll_C,
    cumulative_minus_interval=nll_C-nll_D,
    tolerance=tolerance,
    roundtrip_invariant=is.finite(nll_C) && is.finite(nll_D) && abs(nll_C-nll_D)<=tolerance
  )
}

# ------------------------------------------------------------------
# Canonical high-level estimators
# ------------------------------------------------------------------
# These are the public entry functions paper analyses should call.  They accept
# the standard cumulative-trait model input and own the complete numerical
# sequence: interval-basis transform, likelihood-invariance audit, direct
# interval-basis PSD refit, unbounded component fit, and round-trip audit.

.fit_canonical_unbounded_lowrank_reml <- function(input, basis, reference_fit=NULL,
                                                   maxit=4000L,
                                                   invariance_tolerance=1e-4,
                                                   roundtrip_tolerance=1e-6) {
  .unbounded_reml_require_base()
  validate_multivariate_input(input)

  input_interval <- unbounded_reml_transform_input(input,basis)
  transformed_reference <- NULL
  invariance <- NULL
  if (!is.null(reference_fit)) {
    transformed_reference <- unbounded_reml_transform_fit(
      reference_fit,basis$T,basis$new_traits
    )
    invariance <- unbounded_reml_basis_invariance_check(
      input,reference_fit,input_interval,basis,tolerance=invariance_tolerance
    )
    if (!isTRUE(invariance$basis_invariant[1]) ||
        !isTRUE(invariance$production_likelihood_reproduced[1])) {
      stop("Cumulative/interval likelihood invariance check failed")
    }
  }

  direct <- fit_unbounded_reml_direct_psd(
    input_interval,
    target_dims=basis$target_dims,
    maxit=maxit
  )
  fit <- direct$fit
  psd_fit <- direct$psd_fit

  roundtrip <- unbounded_reml_fitted_basis_roundtrip_check(
    input,input_interval,fit,basis,tolerance=roundtrip_tolerance
  )
  if (!isTRUE(roundtrip$roundtrip_invariant[1]))
    stop("Fitted interval/cumulative likelihood round-trip failed")

  list(
    input_interval=input_interval,
    psd_fit=psd_fit,
    fit=fit,
    fit_cumulative=unbounded_reml_inverse_transform_fit(
      fit,basis$T,basis$old_traits
    ),
    basis=basis,
    transformed_reference=transformed_reference,
    reference_invariance=invariance,
    fitted_roundtrip=roundtrip,
    estimator="unbounded_lowrank_reml",
    covariance_constraint=paste(
      "random-component covariance arbitrary symmetric;",
      "residual covariance positive definite;",
      "total spectral covariance positive definite"
    )
  )
}

fit_bivariate_unbounded_lowrank_reml <- function(input, reference_fit=NULL,
                                                  maxit=4000L,
                                                  invariance_tolerance=1e-4,
                                                  roundtrip_tolerance=1e-6) {
  if (ncol(as.matrix(input$Z)) != 2L)
    stop("Bivariate unbounded low-rank REML requires two traits")
  .fit_canonical_unbounded_lowrank_reml(
    input=input,
    basis=unbounded_reml_bivariate_basis(),
    reference_fit=reference_fit,
    maxit=maxit,
    invariance_tolerance=invariance_tolerance,
    roundtrip_tolerance=roundtrip_tolerance
  )
}

fit_trivariate_unbounded_lowrank_reml <- function(input, reference_fit=NULL,
                                                   maxit=4000L,
                                                   invariance_tolerance=1e-4,
                                                   roundtrip_tolerance=1e-6) {
  if (ncol(as.matrix(input$Z)) != 3L)
    stop("Trivariate unbounded low-rank REML requires three traits")
  .fit_canonical_unbounded_lowrank_reml(
    input=input,
    basis=unbounded_reml_trivariate_basis(),
    reference_fit=reference_fit,
    maxit=maxit,
    invariance_tolerance=invariance_tolerance,
    roundtrip_tolerance=roundtrip_tolerance
  )
}
