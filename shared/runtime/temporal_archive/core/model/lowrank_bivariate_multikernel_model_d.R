# ============================================================
# Model D: exact bivariate REML with multiple modality kernels
# ============================================================
#
# Extends model/interval_basis_reml.R from one kernel to
#
#   V = I x Sigma_E + sum_m K_m x Sigma_m,
#
# with two traits in the interval basis (D0_10, C0).  Every modality-specific
# Sigma_m is an arbitrary symmetric 2 x 2 matrix.  Sigma_E is positive definite
# and the complete covariance V must remain positive definite.
#
# One modality is used as a spectral base.  Additional low-rank kernels are
# represented as signed Woodbury updates.  This is the direct multi-kernel
# analogue of fit_model_d_fullK() in interval_basis_reml.R.
#
# Dependencies: source lowrank_multivariate_reml.R and interval_basis_reml.R
# before this file.

.model_d_mk_require_base <- function() {
  need <- c(
    "model_d_symm", "model_d_unpack_raw_sym", "model_d_pack_raw_sym",
    "model_d_pack_cov_exact", "model_d_pd_floor", "fit_model_d_fullK",
    "unpack_cov"
  )
  miss <- need[!vapply(need, exists, logical(1), mode="function", inherits=TRUE)]
  if (length(miss)) {
    stop("Multi-kernel Model D requires lowrank_multivariate_reml.R and interval_basis_reml.R; missing: ",
         paste(miss, collapse=", "))
  }
  if (!requireNamespace("Matrix", quietly=TRUE))
    stop("The Matrix package is required for signed multi-kernel Model D")
  invisible(TRUE)
}

model_d_validate_bivariate_multikernel_problem <- function(x) {
  .model_d_mk_require_base()
  need <- c("components","base","updates","lambda_base","n_eff",
            "Ycross","Z_base","update_BY","A","S","update_blocks")
  miss <- setdiff(need, names(x))
  if (length(miss)) stop("Multi-kernel Model-D problem is missing: ", paste(miss,collapse=", "))
  if (length(x$components)<1L) stop("At least one modality component is required")
  if (!x$base %in% x$components) stop("Base component is not in components")
  if (!identical(as.character(x$updates), setdiff(as.character(x$components), as.character(x$base))))
    stop("updates must equal components excluding base, preserving order")
  if (!all(dim(as.matrix(x$Ycross))==c(2L,2L))) stop("Ycross must be 2 x 2")
  if (ncol(as.matrix(x$Z_base))!=2L) stop("Z_base must have two trait columns")
  if (nrow(as.matrix(x$Z_base))!=length(x$lambda_base)) stop("Z_base/lambda_base rank mismatch")
  if (any(!is.finite(x$lambda_base)) || any(x$lambda_base<=0)) stop("Invalid base eigenvalues")
  if (length(x$n_eff)!=1L || !is.finite(x$n_eff) || x$n_eff<=0) stop("Invalid n_eff")

  q <- nrow(as.matrix(x$update_BY))
  if (q==0L) {
    if (length(x$updates)) stop("Update components present but update_BY has zero rows")
  } else {
    if (!all(dim(as.matrix(x$A))==c(length(x$lambda_base),q))) stop("A has wrong dimensions")
    if (!all(dim(as.matrix(x$S))==c(q,q))) stop("S has wrong dimensions")
    if (ncol(as.matrix(x$update_BY))!=2L) stop("update_BY must have two trait columns")
    ub <- as.data.frame(x$update_blocks)
    if (!all(c("component","start","end","rank") %in% names(ub))) stop("Malformed update_blocks")
    if (sum(as.integer(ub$rank))!=q) stop("Update block ranks do not sum to q")
    if (!identical(as.character(ub$component),as.character(x$updates)))
      stop("update block ordering differs from updates")
  }
  invisible(TRUE)
}

# Convert the sufficient statistics of a one-kernel problem to the exact input
# expected by the existing temporal fit_model_d_fullK() implementation.
model_d_single_problem_to_fullK_input <- function(problem) {
  model_d_validate_bivariate_multikernel_problem(problem)
  if (length(problem$components)!=1L || length(problem$updates)!=0L)
    stop("single_problem_to_fullK_input requires exactly one component")
  Z <- as.matrix(problem$Z_base)
  Ycross <- model_d_symm(problem$Ycross)
  Yperp <- model_d_symm(Ycross-crossprod(Z))
  r <- length(problem$lambda_base)
  nperp <- as.integer(problem$n_eff)-r
  if (nperp<0L) stop("Base rank exceeds REML dimension")
  list(
    Z=Z,
    Yperp=Yperp,
    lambda=as.numeric(problem$lambda_base),
    n_perp=nperp,
    A_removed=matrix(numeric(0),nrow=r,ncol=0L),
    Q_fixed=matrix(numeric(0),nrow=r,ncol=0L),
    metadata=list(
      traits=c("D0_10","C0"),
      kernel_trace_remainder=if (!is.null(problem$kernel_trace_mean))
        as.numeric(problem$kernel_trace_mean[[problem$base]]) else sum(problem$lambda_base)/problem$n_eff,
      model_D=TRUE,
      model_D_basis="interval"
    )
  )
}

# Inertia of the block-diagonal D factor from a Bunch-Kaufman factorization.
# expand1(...,"DU"/"DL") returns a sparse symmetric matrix whose blocks are
# only 1x1 or 2x2.  Counting their analytic eigenvalues avoids a second dense
# eigendecomposition of the Woodbury matrix.
model_d_bk_inertia <- function(bk, relative_tol=1e-10) {
  whichD <- if (identical(as.character(bk@uplo),"U")) "DU" else "DL"
  D <- Matrix::expand1(bk, which=whichD)
  n <- nrow(D)
  dscale <- max(1, max(abs(D)))
  tol <- relative_tol*dscale
  # Read the sparse factor once rather than making O(n) S4 indexing calls.
  dg <- as.numeric(diag(D)); nz <- summary(D)
  off <- numeric(max(n-1L,0L))
  upper <- nz[nz$j==nz$i+1L,,drop=FALSE]
  if(nrow(upper)) off[upper$i] <- upper$x
  blocks <- which(is.finite(off)&abs(off)>tol)
  if(length(blocks)>1L && any(diff(blocks)==1L)) stop("Overlapping BK diagonal blocks")
  singles <- setdiff(seq_len(n),c(blocks,blocks+1L))
  values <- dg[singles]
  if(length(blocks)) {
    av<-dg[blocks];cv<-dg[blocks+1L];bv<-off[blocks]
    disc<-sqrt((av-cv)^2+4*bv^2)
    values<-c(values,(av+cv+disc)/2,(av+cv-disc)/2)
  }
  finite <- is.finite(values)
  list(pos=as.integer(sum(finite&values>tol)),neg=as.integer(sum(finite&values< -tol)),
       zero=as.integer(sum(!finite|abs(values)<=tol)),
       min_abs_eigen=if(all(finite))min(abs(values))else 0,tolerance=as.numeric(tol))
}

model_d_bk_factor <- function(H, expected_signs, relative_tol=1e-10) {
  H <- model_d_symm(H)
  expected_signs <- as.numeric(expected_signs)
  if (nrow(H)!=length(expected_signs)) stop("H/sign dimension mismatch")
  Hm <- Matrix::forceSymmetric(Matrix::Matrix(H,sparse=FALSE),uplo="U")
  bk <- tryCatch(Matrix::BunchKaufman(Hm,warnSing=FALSE),error=function(e) NULL)
  if (is.null(bk)) return(NULL)
  ii <- tryCatch(model_d_bk_inertia(bk,relative_tol),error=function(e) NULL)
  if (is.null(ii)) return(NULL)
  expected_pos <- sum(expected_signs>0)
  expected_neg <- sum(expected_signs<0)
  inertia_ok <- ii$zero==0L && ii$pos==expected_pos && ii$neg==expected_neg
  if (!inertia_ok) return(list(valid=FALSE,bk=bk,inertia=ii,expected_pos=expected_pos,expected_neg=expected_neg))
  dd <- tryCatch(determinant(bk,logarithm=TRUE),error=function(e) NULL)
  if (is.null(dd) || !is.finite(as.numeric(dd$modulus))) return(NULL)
  expected_det_sign <- if ((expected_neg %% 2L)==0L) 1 else -1
  if (!is.finite(as.numeric(dd$sign)) || as.numeric(dd$sign)!=expected_det_sign)
    return(list(valid=FALSE,bk=bk,inertia=ii,expected_pos=expected_pos,expected_neg=expected_neg))
  list(valid=TRUE,bk=bk,inertia=ii,expected_pos=expected_pos,expected_neg=expected_neg,
       logabsdet=as.numeric(dd$modulus))
}

.model_d_scale_gram <- function(M,vr,vc) sweep(sweep(M,1L,vr,"*"),2L,vc,"*")

# Exact restricted NLL in the interval basis.  The base modality is handled
# identically to temporal Model D.  Additional modality kernels are represented
# as signed low-rank updates.  By Haynsworth inertia additivity, the complete V
# is positive definite iff the signed Woodbury matrix has the same inertia as J.
multikernel_bivariate_model_d_nll_from_cov <- function(problem,Sigma_components,Sigma_E,
                                                        return_diagnostics=FALSE,
                                                        total_pd_floor=1e-10,
                                                        bk_relative_tol=1e-10) {
  model_d_validate_bivariate_multikernel_problem(problem)
  components <- as.character(problem$components)
  base <- as.character(problem$base)
  updates <- as.character(problem$updates)
  if (!identical(sort(names(Sigma_components)),sort(components)))
    stop("Sigma_components names do not match problem components")

  fail <- function(reason,min_base=NA_real_,inertia_ok=NA) {
    if (!return_diagnostics) return(Inf)
    list(nll=Inf,valid=FALSE,reason=reason,min_base_total_factor=min_base,
         woodbury_inertia_ok=inertia_ok,woodbury_min_abs_eigen=NA_real_)
  }

  for (nm in components) {
    Sx <- as.matrix(Sigma_components[[nm]])
    if (!all(dim(Sx)==c(2L,2L)) || any(!is.finite(Sx))) return(fail(paste0("invalid_component_",nm)))
  }
  Sigma_E <- model_d_symm(Sigma_E)
  if (!all(dim(Sigma_E)==c(2L,2L)) || any(!is.finite(Sigma_E))) return(fail("invalid_residual"))

  # Same residual whitening/generalized eigendecomposition as temporal Model D.
  Re <- tryCatch(chol(Sigma_E),error=function(e) NULL)
  if (is.null(Re)) return(fail("residual_not_pd"))
  W0 <- forwardsolve(t(Re),diag(2L))
  B0 <- model_d_symm(W0 %*% model_d_symm(Sigma_components[[base]]) %*% t(W0))
  ee <- tryCatch(eigen(B0,symmetric=TRUE),error=function(e) NULL)
  if (is.null(ee) || any(!is.finite(ee$values))) return(fail("base_generalized_eigen_failed"))
  d <- as.numeric(ee$values)
  lambda <- as.numeric(problem$lambda_base)
  scales <- 1+outer(lambda,d)
  min_base <- min(scales)
  if (any(!is.finite(scales)) || min_base<=total_pd_floor)
    return(fail("base_total_not_pd",min_base))

  T0 <- t(W0) %*% ee$vectors
  w <- 1/scales
  Ycross_t <- t(T0) %*% model_d_symm(problem$Ycross) %*% T0
  Zt <- as.matrix(problem$Z_base) %*% T0
  logdet0 <- problem$n_eff*2*sum(log(diag(Re))) + sum(log(scales))
  quad0 <- sum(diag(Ycross_t)) + sum((w-1)*Zt^2)

  q <- nrow(as.matrix(problem$update_BY))
  if (q==0L) {
    value <- 0.5*(logdet0+quad0+problem$n_eff*2*log(2*pi))
    if (!is.finite(value)) return(fail("nonfinite_single_component",min_base))
    if (!return_diagnostics) return(value)
    return(list(nll=value,valid=TRUE,reason="ok",min_base_total_factor=min_base,
                woodbury_inertia_ok=TRUE,woodbury_min_abs_eigen=Inf))
  }

  A <- as.matrix(problem$A)
  Sgeom <- model_d_symm(problem$S)
  G <- vector("list",2L)
  for (tt in 1:2) {
    G[[tt]] <- model_d_symm(Sgeom + crossprod(A,sweep(A,1L,w[,tt]-1,"*")))
  }
  BYt <- as.matrix(problem$update_BY) %*% T0
  h <- vector("list",2L)
  for (tt in 1:2) h[[tt]] <- as.numeric(BYt[,tt] + crossprod(A,(w[,tt]-1)*Zt[,tt]))

  # For every update covariance S_u in the whitened trait basis,
  # S_u = L_u J_u L_u', J_u diagonal with +/-1.  Zero eigenvalues are
  # represented with a zero L column and a harmless +1 entry in J.
  R1 <- matrix(0,q,2L); R2 <- matrix(0,q,2L)
  j1 <- rep(1,q); j2 <- rep(1,q)
  ub <- as.data.frame(problem$update_blocks)
  for (ii in seq_len(nrow(ub))) {
    nm <- as.character(ub$component[ii])
    rr <- seq.int(as.integer(ub$start[ii]),as.integer(ub$end[ii]))
    Su <- model_d_symm(t(T0) %*% model_d_symm(Sigma_components[[nm]]) %*% T0)
    eu <- tryCatch(eigen(Su,symmetric=TRUE),error=function(e) NULL)
    if (is.null(eu) || any(!is.finite(eu$values))) return(fail(paste0("update_eigen_failed_",nm),min_base))
    du <- as.numeric(eu$values)
    Lu <- eu$vectors %*% diag(sqrt(abs(du)),nrow=2L)
    su <- ifelse(du<0,-1,1)
    R1[rr,] <- matrix(rep(Lu[1,],each=length(rr)),nrow=length(rr),ncol=2L)
    R2[rr,] <- matrix(rep(Lu[2,],each=length(rr)),nrow=length(rr),ncol=2L)
    j1[rr] <- su[1]; j2[rr] <- su[2]
  }

  H11 <- diag(j1,nrow=q,ncol=q)
  H12 <- matrix(0,q,q)
  H22 <- diag(j2,nrow=q,ncol=q)
  for (tt in 1:2) {
    Rt <- if (tt==1L) R1 else R2
    H11 <- H11 + .model_d_scale_gram(G[[tt]],Rt[,1],Rt[,1])
    H12 <- H12 + .model_d_scale_gram(G[[tt]],Rt[,1],Rt[,2])
    H22 <- H22 + .model_d_scale_gram(G[[tt]],Rt[,2],Rt[,2])
  }
  H <- rbind(cbind(H11,H12),cbind(t(H12),H22))
  jsign <- c(j1,j2)
  fac <- tryCatch(model_d_bk_factor(H,jsign,bk_relative_tol),error=function(e) NULL)
  if (is.null(fac)) return(fail("woodbury_factorization_failed",min_base,FALSE))
  if (!isTRUE(fac$valid)) return(fail("total_covariance_not_pd",min_base,FALSE))

  b1 <- R1[,1]*h[[1]] + R2[,1]*h[[2]]
  b2 <- R1[,2]*h[[1]] + R2[,2]*h[[2]]
  bb <- c(b1,b2)
  xx <- tryCatch(as.numeric(solve(fac$bk,Matrix::Matrix(bb,ncol=1L,sparse=FALSE))),error=function(e) NULL)
  if (is.null(xx) || any(!is.finite(xx))) return(fail("woodbury_solve_failed",min_base,TRUE))
  correction <- sum(bb*xx)
  value <- 0.5*(logdet0+fac$logabsdet+quad0-correction+problem$n_eff*2*log(2*pi))
  if (!is.finite(value)) return(fail("nonfinite_nll",min_base,TRUE))

  if (!return_diagnostics) return(value)
  list(nll=value,valid=TRUE,reason="ok",min_base_total_factor=min_base,
       woodbury_inertia_ok=TRUE,woodbury_min_abs_eigen=fac$inertia$min_abs_eigen,
       woodbury_pos=fac$inertia$pos,woodbury_neg=fac$inertia$neg,
       expected_pos=fac$expected_pos,expected_neg=fac$expected_neg)
}

# Exact single-modality fit: intentionally delegates to the already validated
# temporal Model-D optimizer rather than reimplementing it.
fit_bivariate_single_model_d_from_problem <- function(problem,maxit=4000L) {
  input <- model_d_single_problem_to_fullK_input(problem)
  fit0 <- fit_model_d_fullK(input,target_dims=1L,maxit=maxit)
  nm <- as.character(problem$base)
  list(
    Sigmas=setNames(list(model_d_symm(fit0$Sigma_P)),nm),
    Sigma_E=model_d_symm(fit0$Sigma_E),
    components=nm,base=nm,updates=character(),n_traits=2L,n_eff=problem$n_eff,
    nll=fit0$nll,convergence=fit0$convergence,message=fit0$message,
    fit_ok=isTRUE(fit0$fit_ok),optimizer_converged=isTRUE(fit0$optimizer_converged),
    optimizer_starts=fit0$optimizer_starts,
    min_base_total_factor=fit0$min_total_factor,woodbury_inertia_ok=TRUE,
    woodbury_min_abs_eigen=Inf,
    covariance_parameterization="raw_symmetric_component__residual_lower_cholesky_log_diagonal",
    model_D=TRUE,basis="interval",engine="temporal_fit_model_d_fullK"
  )
}

fit_bivariate_multikernel_model_d <- function(problem,marginal_reference=NULL,
                                              psd_reference=NULL,maxit=1000L,
                                              total_pd_floor=1e-10,
                                              bk_relative_tol=1e-10) {
  model_d_validate_bivariate_multikernel_problem(problem)
  components <- as.character(problem$components)
  nc <- length(components)
  if (nc==1L) return(fit_bivariate_single_model_d_from_problem(problem,maxit=maxit))

  qcov <- 3L
  S0 <- model_d_symm(problem$Ycross/problem$n_eff)
  tracev <- problem$kernel_trace_mean
  if (is.null(tracev)) tracev <- setNames(rep(1,nc),components)
  tracev <- as.numeric(tracev[components]); names(tracev) <- components
  if (any(!is.finite(tracev)) || any(tracev<=0)) tracev[] <- 1

  unpack_all <- function(par) {
    sig <- setNames(vector("list",nc),components)
    pos <- 1L
    for (nm in components) {
      sig[[nm]] <- model_d_unpack_raw_sym(par[pos:(pos+qcov-1L)],2L)
      pos <- pos+qcov
    }
    E <- unpack_cov(par[pos:(pos+qcov-1L)],2L)
    list(sigmas=sig,Sigma_E=E)
  }
  nll <- function(par) {
    z <- unpack_all(par)
    v <- multikernel_bivariate_model_d_nll_from_cov(
      problem,z$sigmas,z$Sigma_E,FALSE,total_pd_floor,bk_relative_tol
    )
    if (!is.finite(v)) 1e100 else v
  }

  # Symmetric component bounds: no sign restriction on any modality covariance.
  refabs <- 0
  if (!is.null(marginal_reference)) {
    for (nm in intersect(components,names(marginal_reference))) {
      S <- marginal_reference[[nm]]$Sigma
      if (!is.null(S) && all(is.finite(S))) refabs <- max(refabs,max(abs(S)))
    }
  }
  pbound <- max(1,20*max(abs(S0),refabs,na.rm=TRUE))
  lowerP <- rep(-pbound,nc*qcov); upperP <- rep(pbound,nc*qcov)
  lowerE <- c(-15,-5,-15); upperE <- c(3,5,3)
  lower <- c(lowerP,lowerE); upper <- c(upperP,upperE)
  pscale <- c(rep(max(max(abs(S0)),1e-3),nc*qcov),1,sqrt(max(S0[2,2],1e-8)),1)

  starts <- list(); labels <- character()
  add_start <- function(sig,label,E=NULL) {
    if (!identical(sort(names(sig)),sort(components))) return(invisible(FALSE))
    sig <- lapply(sig,model_d_symm); sig <- sig[components]
    if (is.null(E)) {
      used <- Reduce("+",Map(function(S,tr) tr*S,sig,as.list(tracev)))
      E <- model_d_pd_floor(S0-used)
    }
    par <- tryCatch(c(unlist(lapply(sig,model_d_pack_raw_sym),use.names=FALSE),
                      model_d_pack_cov_exact(E)),error=function(e) NULL)
    if (is.null(par)) return(invisible(FALSE))
    par <- pmin(pmax(par,lower),upper)
    vv <- nll(par)
    if (is.finite(vv) && vv<1e99) {
      starts[[length(starts)+1L]] <<- par; labels <<- c(labels,label); return(invisible(TRUE))
    }
    invisible(FALSE)
  }

  zero_sig <- setNames(lapply(components,function(nm) matrix(0,2,2)),components)
  add_start(zero_sig,"zero_component",model_d_pd_floor(S0))

  # If the PSD-constrained step-51 fit already exists, its interval-basis
  # transform is a guaranteed admissible starting point for the larger Model-D
  # parameter space.  This is optional; the new branch does not depend on it.
  if (!is.null(psd_reference) && !is.null(psd_reference$Sigmas) && !is.null(psd_reference$Sigma_E)) {
    ok <- all(components %in% names(psd_reference$Sigmas))
    if (ok) add_start(psd_reference$Sigmas[components],"psd_bivariate_reference",psd_reference$Sigma_E)
  }

  # Joint starts based on the independently fitted Model-D marginals.  Scaling
  # them keeps the initial total covariance comfortably inside the PD region.
  if (!is.null(marginal_reference) && all(components %in% names(marginal_reference))) {
    msig <- setNames(lapply(components,function(nm) model_d_symm(marginal_reference[[nm]]$Sigma)),components)
    # Keep the production multi-start set deliberately small because the full
    # four-modality signed Woodbury factorization is expensive.  Invalid starts
    # are discarded before optimization.
    for (alpha in c(0.05,0.10,0.25)) {
      ss <- lapply(msig,function(S) alpha*S); names(ss) <- components
      add_start(ss,paste0("scaled_marginals_",alpha))
    }
  }

  if (!length(starts)) stop("Could not construct any valid multi-kernel Model-D starts")
  keys <- vapply(starts,function(p)paste(signif(p,12),collapse="|"),character(1))
  keep <- !duplicated(keys); starts<-starts[keep]; labels<-labels[keep]
  initial_nll <- vapply(starts,nll,numeric(1))

  fits <- lapply(starts,function(st) {
    tryCatch(
      optim(par=st,fn=nll,method="L-BFGS-B",lower=lower,upper=upper,
            control=list(maxit=maxit,parscale=pscale,fnscale=problem$n_eff,
                         ndeps=rep(1e-5,length(st)))),
      error=function(e)e
    )
  })

  candidate_par <- starts
  candidate_label <- paste0(labels,"_initial")
  candidate_conv <- rep(NA_integer_,length(starts))
  candidate_is_optimized <- rep(FALSE,length(starts))
  for (kk in seq_along(fits)) {
    ff <- fits[[kk]]
    if (!inherits(ff,"error")) {
      vv <- nll(ff$par)
      if (is.finite(vv) && vv<1e99) {
        candidate_par[[length(candidate_par)+1L]] <- ff$par
        candidate_label <- c(candidate_label,paste0(labels[kk],"_optim"))
        candidate_conv <- c(candidate_conv,as.integer(ff$convergence))
        candidate_is_optimized <- c(candidate_is_optimized,TRUE)
      }
    }
  }
  candidate_nll <- vapply(candidate_par,nll,numeric(1))
  good <- is.finite(candidate_nll) & candidate_nll<1e99
  if (!any(good)) stop("All multi-kernel Model-D candidates failed")
  gidx <- which(good); best_value <- min(candidate_nll[good])
  tolwin <- max(1e-8,1e-10*max(1,abs(best_value)))
  tied <- gidx[candidate_nll[gidx]<=best_value+tolwin]
  tiedconv <- tied[candidate_is_optimized[tied] & !is.na(candidate_conv[tied]) & candidate_conv[tied]==0L]
  winner <- if (length(tiedconv)) tiedconv[which.min(candidate_nll[tiedconv])] else tied[which.min(candidate_nll[tied])]

  best_par <- candidate_par[[winner]]; z <- unpack_all(best_par)
  dg <- multikernel_bivariate_model_d_nll_from_cov(
    problem,z$sigmas,z$Sigma_E,TRUE,total_pd_floor,bk_relative_tol
  )
  winner_optimized <- candidate_is_optimized[winner]
  winner_convergence <- candidate_conv[winner]
  optimizer_converged <- isTRUE(winner_optimized) && isTRUE(winner_convergence==0L)

  starts_table <- data.frame(
    label=labels,initial_nll=initial_nll,
    optimized_nll=vapply(fits,function(ff)if(inherits(ff,"error"))NA_real_ else nll(ff$par),numeric(1)),
    convergence=vapply(fits,function(ff)if(inherits(ff,"error"))999L else as.integer(ff$convergence),integer(1)),
    stringsAsFactors=FALSE
  )

  list(
    Sigmas=z$sigmas,Sigma_E=model_d_symm(z$Sigma_E),components=components,
    base=problem$base,updates=problem$updates,n_traits=2L,n_eff=problem$n_eff,
    nll=dg$nll,convergence=winner_convergence,message="",
    fit_ok=isTRUE(dg$valid) && optimizer_converged,
    optimizer_converged=optimizer_converged,winner_is_optimized=winner_optimized,
    optimizer_winner=candidate_label[winner],winner_selection_tolerance=tolwin,
    optimizer_starts=starts_table,min_base_total_factor=dg$min_base_total_factor,
    woodbury_inertia_ok=dg$woodbury_inertia_ok,
    woodbury_min_abs_eigen=dg$woodbury_min_abs_eigen,
    covariance_parameterization="raw_symmetric_each_component__residual_lower_cholesky_log_diagonal",
    model_D=TRUE,basis="interval",engine="signed_multikernel_model_D"
  )
}

summarize_bivariate_multikernel_model_d <- function(fit,liability_scale,kernel_trace_mean=NULL) {
  components <- fit$components
  if (is.null(kernel_trace_mean)) kernel_trace_mean <- setNames(rep(1,length(components)),components)
  if (!all(components %in% names(kernel_trace_mean))) stop("Missing kernel trace means")
  V <- vapply(components,function(nm) {
    as.numeric(fit$Sigmas[[nm]][1,1]) * as.numeric(kernel_trace_mean[[nm]])
  },numeric(1))
  Ve <- as.numeric(fit$Sigma_E[1,1])
  total <- sum(V)+Ve
  frac <- if (is.finite(total) && total>0) V/total else rep(NA_real_,length(V))
  data.frame(
    component=components,V_component_observed=as.numeric(V),V_residual_observed=Ve,
    V_total_observed=total,fraction_observed=as.numeric(frac),
    H=as.numeric(liability_scale)*as.numeric(V)/(if(is.null(attr(liability_scale,"binary_variance",exact=TRUE)))total else attr(liability_scale,"binary_variance",exact=TRUE)),liability_scale=as.numeric(liability_scale),
    stringsAsFactors=FALSE
  )
}
