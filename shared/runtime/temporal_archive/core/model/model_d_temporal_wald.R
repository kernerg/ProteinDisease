# ============================================================
# GCTA-like unconstrained temporal-r inference (v8)
# ============================================================
#
# The statistical model is unchanged:
#   V_j = Sigma_E + lambda_j Sigma_P,
# with arbitrary symmetric Sigma_P and positive-definite Sigma_E.  Sigma_P
# itself is NOT constrained PSD, so finite-sample normalized estimates
#   r = P12 / sqrt(P11 P22)
# may lie outside [-1,1].  Only the total covariance used by the likelihood
# must remain positive definite.
#
# v8 differs from v7 in three ways:
#   1) solve the full REML score equations with AI-REML updates and Fisher
#      scoring fallback, rather than selecting a likelihood minimum;
#   2) treat proximity to the total-covariance boundary as a diagnostic, not
#      an automatic failure, provided the covariance remains numerically PD;
#   3) separate point-estimate validity, SE validity, and H0:r=1 Wald validity.
#
# Dependencies: source lowrank_multivariate_reml.R, liability_scale.R,
# interval_basis_reml.R, and model_d_temporal_inference.R first.

.model_d_wald_message <- function(...) message('[AI/Fisher v8 ',format(Sys.time(),'%H:%M:%S'),'] ',...)

.model_d_v8_factor_floor <- function() 1e-12
.model_d_v8_near_boundary_threshold <- function() 1e-8
.model_d_v8_score_tol <- function() 1e-7

.model_d_v8_raw_information <- function(input, fit, method=c('AI','Fisher'),
                                        factor_floor=.model_d_v8_factor_floor()) {
  method <- match.arg(method)
  P <- model_d_temporal_symm(fit$Sigma_P)
  E <- model_d_temporal_symm(fit$Sigma_E)
  dg <- .model_d_temporal_r_nll_from_covariances(input,P,E,TRUE,factor_floor=factor_floor)
  if(!is.finite(dg$nll) || !is.finite(dg$min_total_factor) || dg$min_total_factor<=factor_floor)
    stop('Invalid total covariance for ',method,' information')

  Z <- as.matrix(input$Z)
  Yperp <- model_d_temporal_symm(input$Yperp)
  lambda <- as.numeric(input$lambda)
  B <- .model_d_sym_basis3()
  I <- matrix(0,12L,12L)

  for(j in seq_along(lambda)) {
    lam <- lambda[j]
    A <- model_d_temporal_symm(E+lam*P)
    Ai <- tryCatch(solve(A),error=function(e)NULL)
    if(is.null(Ai) || any(!is.finite(Ai)))
      stop('Singular total covariance in ',method,' information at spectral direction ',j)

    if(method=='AI') {
      q <- Ai %*% Z[j,]
      H0 <- vapply(B,function(M)as.numeric(M%*%q),numeric(3L))
      H <- cbind(lam*H0,H0)
      I <- I + 0.5*crossprod(H,Ai%*%H)
    } else {
      D <- c(lapply(B,function(M)lam*M),B)
      for(a in seq_len(12L)) for(b in a:12L) {
        v <- 0.5*sum(diag(Ai%*%D[[a]]%*%Ai%*%D[[b]]))
        I[a,b] <- I[a,b]+v
        if(a!=b) I[b,a] <- I[b,a]+v
      }
    }
  }

  Ei <- tryCatch(solve(E),error=function(e)NULL)
  if(is.null(Ei) || any(!is.finite(Ei))) stop('Residual covariance is singular')
  if(method=='AI') {
    Wperp <- Ei%*%Yperp%*%Ei
    for(a in 1:6) for(b in a:6) {
      v <- 0.5*sum(diag(B[[a]]%*%Ei%*%B[[b]]%*%Wperp))
      aa <- a+6L; bb <- b+6L
      I[aa,bb] <- I[aa,bb]+v
      if(aa!=bb) I[bb,aa] <- I[bb,aa]+v
    }
  } else if(input$n_perp>0) {
    for(a in 1:6) for(b in a:6) {
      v <- 0.5*input$n_perp*sum(diag(Ei%*%B[[a]]%*%Ei%*%B[[b]]))
      aa <- a+6L; bb <- b+6L
      I[aa,bb] <- I[aa,bb]+v
      if(aa!=bb) I[bb,aa] <- I[bb,aa]+v
    }
  }
  model_d_temporal_symm(I)
}

.model_d_v8_chol_cov_jacobian <- function(p, m=3L) {
  if(length(p)!=m*(m+1L)/2L) stop('Wrong Cholesky parameter length')
  L <- matrix(0,m,m); coords <- vector('list',length(p)); z <- 1L
  for(i in seq_len(m)) for(j in seq_len(i)) {
    L[i,j] <- if(i==j) exp(p[z]) else p[z]
    coords[[z]] <- c(i,j); z <- z+1L
  }
  J <- matrix(0,length(p),length(p))
  for(k in seq_along(p)) {
    ij <- coords[[k]]; dL <- matrix(0,m,m)
    dL[ij[1],ij[2]] <- if(ij[1]==ij[2]) L[ij[1],ij[2]] else 1
    dS <- dL%*%t(L)+L%*%t(dL)
    J[,k] <- model_d_pack_raw_sym(dS)
  }
  J
}

.model_d_v8_parameter_jacobian <- function(par) {
  if(length(par)!=12L) stop('v8 free temporal-r parameter vector must have length 12')
  P <- .model_d_rpar_component3(par[1:6],FALSE)
  root <- sqrt(P[1,1]*P[2,2])
  JP <- matrix(0,6,6)
  # Raw order: P11,P12,P13,P22,P23,P33.
  # Free parameter order: log(P11),log(P22),delta12,P13,P23,P33.
  JP[1,1] <- P[1,1]
  JP[2,1] <- root/2; JP[2,2] <- root/2; JP[2,3] <- 1
  JP[3,4] <- 1
  JP[4,2] <- P[2,2]
  JP[5,5] <- 1
  JP[6,6] <- 1
  JE <- .model_d_v8_chol_cov_jacobian(par[7:12],3L)
  J <- matrix(0,12,12)
  J[1:6,1:6] <- JP
  J[7:12,7:12] <- JE
  J
}

.model_d_v8_pscale <- function(input) {
  n_eff <- length(input$lambda)+input$n_perp
  S0 <- model_d_temporal_symm((crossprod(input$Z)+input$Yperp)/n_eff)
  cov_scale <- max(max(abs(S0)),1e-3)
  pP <- c(1,1,rep(cov_scale,4L))
  pE <- numeric(6L); z <- 1L
  for(i in 1:3) for(j in seq_len(i)) {
    pE[z] <- if(i==j) 1 else sqrt(max(S0[i,i],1e-8))
    z <- z+1L
  }
  c(pP,pE)
}

.model_d_v8_fit_from_par <- function(input, par, template,
                                     factor_floor=.model_d_v8_factor_floor()) {
  P <- .model_d_rpar_component3(par[1:6],FALSE)
  E <- unpack_cov(par[7:12],3L)
  dg <- .model_d_temporal_r_nll_from_covariances(input,P,E,TRUE,factor_floor=factor_floor)
  out <- template
  out$Sigma_P <- model_d_temporal_symm(P)
  out$Sigma_E <- model_d_temporal_symm(E)
  out$par <- par
  out$nll <- dg$nll
  out$min_total_factor <- dg$min_total_factor
  out$min_eig_component <- dg$min_eig_component
  out$min_eig_residual <- dg$min_eig_residual
  out
}

.model_d_v8_rpar_gradient <- function(input, par,
                                          factor_floor=.model_d_v8_factor_floor()) {
  P <- .model_d_rpar_component3(par[1:6],FALSE)
  E <- unpack_cov(par[7:12],3L)
  R <- tryCatch(chol(E),error=function(e)NULL)
  if(is.null(R)) stop('Residual covariance is not positive definite')
  W <- forwardsolve(t(R),diag(3))
  eg <- eigen(model_d_temporal_symm(W%*%P%*%t(W)),symmetric=TRUE)
  T <- t(W)%*%eg$vectors
  sc <- 1+outer(input$lambda,eg$values)
  if(any(sc<=factor_floor)||any(!is.finite(sc)))
    stop('v8 gradient outside feasible total-covariance domain')
  V <- ((input$Z%*%T)/sc)%*%t(T)
  Ei <- chol2inv(R)
  GP <- .5*(T%*%diag(colSums(sc^-1*input$lambda),3)%*%t(T)-
             crossprod(V*sqrt(input$lambda)))
  GE <- .5*(T%*%diag(colSums(sc^-1),3)%*%t(T)-crossprod(V)+
             input$n_perp*Ei-Ei%*%input$Yperp%*%Ei)
  root <- sqrt(P[1,1]*P[2,2])
  gp <- c(GP[1,1]*P[1,1]+GP[1,2]*root,
          GP[2,2]*P[2,2]+GP[1,2]*root,
          2*GP[1,2],2*GP[1,3],2*GP[2,3],GP[3,3])
  LL <- t(R); GL <- 2*GE%*%LL; ge <- numeric(6); k <- 1L
  for(i in 1:3) for(j in seq_len(i)) {
    ge[k] <- GL[i,j]*if(i==j)LL[i,j] else 1
    k <- k+1L
  }
  c(gp,ge)
}

.model_d_v8_scaled_score <- function(input, par, pscale,
                                     factor_floor=.model_d_v8_factor_floor()) {
  n_eff <- length(input$lambda)+input$n_perp
  g <- .model_d_v8_rpar_gradient(input,par,factor_floor)
  list(raw=g,scaled=g*pscale/n_eff,max=max(abs(g*pscale/n_eff)))
}

.model_d_v8_information_step <- function(info, g, allow_ridge=FALSE) {
  info <- model_d_temporal_symm(info)
  d <- sqrt(pmax(abs(diag(info)),1e-16))
  C <- sweep(sweep(info,1,d,'/'),2,d,'/')
  ee <- tryCatch(eigen(model_d_temporal_symm(C),symmetric=TRUE),error=function(e)NULL)
  if(is.null(ee) || any(!is.finite(ee$values))) return(NULL)
  vals <- as.numeric(ee$values)
  vmax <- max(abs(vals),1)
  pd <- min(vals)>1e-10*vmax
  ridge <- 0
  if(!pd) {
    if(!allow_ridge) return(NULL)
    ridge <- max(1e-8*vmax-min(vals),1e-8*vmax)
  }
  vals2 <- vals+ridge
  if(any(!is.finite(vals2)) || min(vals2)<=0) return(NULL)
  rhs <- g/d
  y <- ee$vectors%*%((crossprod(ee$vectors,rhs))/vals2)
  step <- -as.numeric(y/d)
  descent <- sum(g*step)
  if(any(!is.finite(step)) || !is.finite(descent) || descent>=0) return(NULL)
  list(step=step,condition=max(vals2)/min(vals2),ridge=ridge,pd=pd)
}

.model_d_v8_single_root <- function(input, start_fit, label='saved_exact', maxit=500L,
                                    score_tol=.model_d_v8_score_tol(),
                                    factor_floor=.model_d_v8_factor_floor()) {
  P0 <- model_d_temporal_symm(start_fit$Sigma_P)
  if(any(!is.finite(P0)) || P0[1,1]<=0 || P0[2,2]<=0)
    return(list(ok=FALSE,label=label,error='non-positive interval component marginal at start'))
  p <- tryCatch(c(.model_d_rpar_pack_component(P0,FALSE),
                  .model_d_rpar_pack_residual(start_fit$Sigma_E)),error=function(e)NULL)
  if(is.null(p) || any(!is.finite(p)))
    return(list(ok=FALSE,label=label,error='could not pack start'))

  pscale <- .model_d_v8_pscale(input)
  n_eff <- length(input$lambda)+input$n_perp
  fn <- function(pp) {
    z <- tryCatch(.model_d_v8_fit_from_par(input,pp,start_fit,factor_floor),error=function(e)NULL)
    if(is.null(z) || !is.finite(z$nll) || !is.finite(z$min_total_factor) || z$min_total_factor<=factor_floor) Inf else z$nll
  }
  value <- fn(p)
  if(!is.finite(value)) return(list(ok=FALSE,label=label,error='start outside feasible total-covariance domain'))

  ai_steps <- 0L; fisher_steps <- 0L; fisher_ridge_steps <- 0L
  last_alg <- 'none'; failure <- ''; converged <- FALSE; score_max <- Inf; iterations <- 0L

  # Fail fast when an unconstrained branch is pinned to the numerical
  # total-covariance floor with a clearly non-zero, non-improving score.
  # This does NOT reject valid near-boundary stationary roots.
  boundary_streak <- 0L
  boundary_prev_score <- Inf

  # Additional fail-fast diagnostics for branches that approach,
  # but do not quite hit, the numerical covariance floor.
  near_boundary_streak <- 0L
  prev_min_factor <- Inf
  for(it in seq_len(maxit)) {
    iterations <- it
    sc <- tryCatch(.model_d_v8_scaled_score(input,p,pscale,factor_floor),error=function(e)e)
    if(inherits(sc,'error')) { failure <- conditionMessage(sc); break }
    score_max <- sc$max
    if(is.finite(score_max) && score_max<score_tol) { converged <- TRUE; break }

    current_fit <- .model_d_v8_fit_from_par(input,p,start_fit,factor_floor)

    # A valid near-boundary root is still accepted above when score < score_tol.
    # Here we only terminate a branch that is effectively stuck on the
    # covariance floor while remaining far from stationarity.
    at_floor <- is.finite(current_fit$min_total_factor) &&
      current_fit$min_total_factor <= 1.05 * factor_floor

    if(at_floor && is.finite(score_max) &&
       score_max > max(1e-4, 100 * score_tol)) {

      no_material_improvement <- is.finite(boundary_prev_score) &&
        score_max >= 0.99 * boundary_prev_score

      boundary_streak <- if(no_material_improvement) {
        boundary_streak + 1L
      } else {
        1L
      }

      boundary_prev_score <- score_max
    } else {
      boundary_streak <- 0L
      boundary_prev_score <- Inf
    }

    if(boundary_streak >= 5L) {
      failure <- sprintf(
        'nonstationary covariance-boundary descent: min factor=%.4g; scaled score=%.4g',
        current_fit$min_total_factor, score_max
      )
      .model_d_wald_message(
        label, ': abandoning nonstationary boundary branch after ',
        boundary_streak, ' consecutive floor iterations; min factor=',
        format(current_fit$min_total_factor, scientific=TRUE, digits=3),
        '; scaled score=', format(score_max, digits=4)
      )
      break
    }

    # --------------------------------------------------------------
    # Additional fail-fast rule:
    # abandon a branch that is very close to the total-covariance
    # boundary, remains very far from a score root, and continues
    # moving toward the boundary.
    #
    # The ordinary score-convergence test occurs before this block,
    # so a genuine near-boundary stationary root is still accepted.
    # --------------------------------------------------------------
    near_floor <- is.finite(current_fit$min_total_factor) &&
      current_fit$min_total_factor <= 10 * factor_floor

    score_clearly_nonzero <- is.finite(score_max) &&
      score_max > max(1e-3, 1000 * score_tol)

    moving_toward_boundary <- is.finite(prev_min_factor) &&
      current_fit$min_total_factor <= prev_min_factor * 1.001

    if(near_floor && score_clearly_nonzero && moving_toward_boundary) {
      near_boundary_streak <- near_boundary_streak + 1L
    } else {
      near_boundary_streak <- 0L
    }

    prev_min_factor <- current_fit$min_total_factor

    if(near_boundary_streak >= 5L) {
      failure <- sprintf(
        paste0(
          "nonstationary near-boundary descent: ",
          "min factor=%.4g; scaled score=%.4g"
        ),
        current_fit$min_total_factor,
        score_max
      )

      .model_d_wald_message(
        label,
        ": abandoning nonstationary near-boundary branch; min factor=",
        format(current_fit$min_total_factor, scientific=TRUE, digits=3),
        "; scaled score=",
        format(score_max, scientific=TRUE, digits=4)
      )

      break
    }

    # Hard per-branch cap.  This is only a computational safeguard;
    # convergence is still defined by the score criterion above.
    branch_maxit <- if(identical(label, "saved_exact")) 150L else 100L

    if(iterations >= branch_maxit) {
      failure <- sprintf(
        paste0(
          "branch iteration limit reached (%d); ",
          "scaled score=%.4g; min factor=%.4g"
        ),
        branch_maxit,
        score_max,
        current_fit$min_total_factor
      )

      .model_d_wald_message(
        label,
        ": abandoning branch at iteration ", iterations,
        "; scaled score=",
        format(score_max, scientific=TRUE, digits=4),
        "; min factor=",
        format(current_fit$min_total_factor, scientific=TRUE, digits=3)
      )

      break
    }

    try_step <- function(method) {
      Iraw <- tryCatch(.model_d_v8_raw_information(input,current_fit,method,factor_floor),error=function(e)NULL)
      if(is.null(Iraw)) return(NULL)
      J <- .model_d_v8_parameter_jacobian(p)
      Ip <- model_d_temporal_symm(t(J)%*%Iraw%*%J)
      .model_d_v8_information_step(Ip,sc$raw,allow_ridge=(method=='Fisher'))
    }

    accepted <- FALSE
    for(method in c('AI','Fisher')) {
      st <- try_step(method)
      if(is.null(st)) next
      step <- st$step
      # Guard only against explosive numerical jumps; this is not a parameter bound.
      qjump <- max(abs(step/pscale))
      alpha <- if(is.finite(qjump) && qjump>5) 5/qjump else 1
      directional <- sum(sc$raw*step)
      for(ls in 0:60) {
        pn <- p+alpha*step
        vn <- fn(pn)
        if(is.finite(vn) && vn<=value+1e-4*alpha*directional) {
          p <- pn; value <- vn; accepted <- TRUE; last_alg <- method
          if(method=='AI') ai_steps <- ai_steps+1L else {
            fisher_steps <- fisher_steps+1L
            if(st$ridge>0) fisher_ridge_steps <- fisher_ridge_steps+1L
          }
          break
        }
        alpha <- alpha/2
      }
      if(accepted) break
    }
    if(!accepted) { failure <- 'AI/Fisher feasible line search failed'; break }
    if(it%%25L==0L) .model_d_wald_message(label,': iteration ',it,
      '; scaled score=',format(score_max,digits=4),'; NLL=',format(value,digits=9),
      '; min factor=',format(current_fit$min_total_factor,scientific=TRUE,digits=3))
  }

  final_fit <- tryCatch(.model_d_v8_fit_from_par(input,p,start_fit,factor_floor),error=function(e)NULL)
  if(is.null(final_fit)) return(list(ok=FALSE,label=label,error='could not unpack final score iterate'))
  final_sc <- tryCatch(.model_d_v8_scaled_score(input,p,pscale,factor_floor),error=function(e)NULL)
  if(!is.null(final_sc)) score_max <- final_sc$max
  converged <- isTRUE(converged) || (is.finite(score_max)&&score_max<score_tol)
  final_fit$optimizer_converged <- converged
  final_fit$fit_ok <- converged && is.finite(final_fit$nll) &&
    is.finite(final_fit$min_total_factor) && final_fit$min_total_factor>factor_floor &&
    final_fit$Sigma_P[1,1]>0 && final_fit$Sigma_P[2,2]>0
  final_fit$gradient_max <- score_max
  final_fit$optimizer_version <- 'gcta_like_ai_fisher_score_v8'
  final_fit$optimizer_winner <- label
  final_fit$optimizer_chart <- 'normalized_unconstrained_score_root'
  final_fit$score_root_algorithm <- if(converged && last_alg=='none')'initial_score_root' else last_alg
  final_fit$score_iterations <- as.integer(iterations)
  final_fit$ai_steps <- ai_steps
  final_fit$fisher_steps <- fisher_steps
  final_fit$fisher_ridge_steps <- fisher_ridge_steps
  final_fit$failure_reason <- if(converged) '' else failure
  final_fit$factor_floor <- factor_floor
  final_fit$near_covariance_boundary <- is.finite(final_fit$min_total_factor) &&
    final_fit$min_total_factor<.model_d_v8_near_boundary_threshold()
  list(ok=isTRUE(final_fit$fit_ok),fit=final_fit,label=label,error=final_fit$failure_reason)
}

.model_d_fit_trivariate_ai_root <- function(input, start_fit, maxit=500L,
                                            score_tol=.model_d_v8_score_tol(),
                                            factor_floor=.model_d_v8_factor_floor()) {
  # Primary rule: remain on the local branch defined by the saved Model-D fit.
  # Rescue starts are attempted only if that branch does not produce a regular
  # score root.  This is deliberately not a global-likelihood search.
  primary <- .model_d_v8_single_root(input,start_fit,'saved_exact',maxit,score_tol,factor_floor)
  if(isTRUE(primary$ok)) {
    out <- primary$fit
    out$optimizer_winner <- 'saved_exact'
    out$optimizer_n_starts <- 1L
    out$optimizer_n_converged_roots <- 1L
    out$all_root_diagnostics <- list(saved_exact=list(ok=TRUE,nll=out$nll,score=out$gradient_max,
      min_total_factor=out$min_total_factor,error='',algorithm=out$score_root_algorithm,
      iterations=out$score_iterations))
    return(out)
  }

  P0 <- model_d_temporal_symm(start_fit$Sigma_P)
  E0 <- model_d_temporal_symm(start_fit$Sigma_E)
  starts <- list()
  if(all(is.finite(P0)) && P0[1,1]>0 && P0[2,2]>0) {
    for(a in c(.75,.5,.25)) {
      ff <- start_fit; ff$Sigma_P <- a*P0; ff$Sigma_E <- E0
      starts[[paste0('shrinkP_',a)]] <- ff
    }
  }
  # A small positive-marginal moment start permits recovery even when the saved
  # unrestricted fit has a non-positive interval component and r is undefined
  # at that starting point.
  n_eff <- length(input$lambda)+input$n_perp
  S0 <- model_d_temporal_symm((crossprod(input$Z)+input$Yperp)/n_eff)
  kt <- sum(as.numeric(input$lambda))/n_eff
  if(is.finite(kt) && kt>0 && all(diag(S0)[1:2]>0)) {
    Pm <- matrix(0,3,3)
    Pm[1,1] <- .05*S0[1,1]/kt; Pm[2,2] <- .05*S0[2,2]/kt
    Em <- model_d_pd_floor(S0-kt*Pm)
    fm <- start_fit; fm$Sigma_P <- Pm; fm$Sigma_E <- Em
    starts[['small_positive_moment']] <- fm
  }

  roots <- list(saved_exact=primary)
  if(length(starts)) for(k in seq_along(starts)) {
    .model_d_wald_message('Rescue score-root start ',names(starts)[k])
    roots[[names(starts)[k]]] <- .model_d_v8_single_root(input,starts[[k]],names(starts)[k],
                                                          maxit,score_tol,factor_floor)
  }
  good <- vapply(roots,function(z)isTRUE(z$ok)&&!is.null(z$fit)&&is.finite(z$fit$nll),logical(1))
  if(any(good)) {
    rr <- roots[good]
    pick <- names(rr)[which.min(vapply(rr,function(z)z$fit$nll,numeric(1)))]
    out <- rr[[pick]]$fit
    out$optimizer_winner <- pick
    out$optimizer_n_starts <- length(roots)
    out$optimizer_n_converged_roots <- sum(good)
    out$all_root_diagnostics <- lapply(roots,function(z) {
      if(is.null(z$fit)) return(list(ok=FALSE,error=z$error))
      list(ok=z$ok,nll=z$fit$nll,score=z$fit$gradient_max,
           min_total_factor=z$fit$min_total_factor,error=z$error,
           algorithm=z$fit$score_root_algorithm,iterations=z$fit$score_iterations)
    })
    return(out)
  }

  # Return the attempt closest to stationarity for diagnostics, but never
  # report it as the point estimator.
  available <- Filter(function(z)!is.null(z$fit)&&is.finite(z$fit$nll),roots)
  if(length(available)) {
    sc <- vapply(available,function(z)if(is.finite(z$fit$gradient_max))z$fit$gradient_max else Inf,numeric(1))
    pick <- names(available)[which.min(sc)]
    out <- available[[pick]]$fit
    out$fit_ok <- FALSE; out$optimizer_converged <- FALSE
    out$optimizer_winner <- pick; out$optimizer_n_starts <- length(roots)
    out$optimizer_n_converged_roots <- 0L
    out$failure_reason <- paste('No regular score root found;',available[[pick]]$error)
    return(out)
  }
  out <- start_fit
  out$fit_ok <- FALSE; out$optimizer_converged <- FALSE
  out$gradient_max <- NA_real_; out$min_total_factor <- NA_real_
  out$optimizer_version <- 'gcta_like_ai_fisher_score_v8'
  out$optimizer_winner <- NA_character_; out$optimizer_n_starts <- length(roots)
  out$optimizer_n_converged_roots <- 0L
  out$failure_reason <- 'No feasible AI/Fisher score-root trajectory'
  out
}

.model_d_v8_information_inverse <- function(info) {
  info <- model_d_temporal_symm(info)
  d <- sqrt(pmax(abs(diag(info)),1e-16))
  C <- sweep(sweep(info,1,d,'/'),2,d,'/')
  ee <- tryCatch(eigen(model_d_temporal_symm(C),symmetric=TRUE),error=function(e)NULL)
  if(is.null(ee) || any(!is.finite(ee$values))) return(NULL)
  vals <- as.numeric(ee$values); vmax <- max(abs(vals),1)
  if(min(vals)<=1e-10*vmax) return(NULL)
  Cinv <- ee$vectors%*%diag(1/vals,nrow=length(vals))%*%t(ee$vectors)
  V <- sweep(sweep(Cinv,1,d,'/'),2,d,'/')
  list(vcov=model_d_temporal_symm(V),condition=max(vals)/min(vals),min_scaled_eigen=min(vals))
}

.model_d_v8_interval_vcov <- function(input, fit,
                                        factor_floor=.model_d_v8_factor_floor()) {
  for(method in c('AI','Fisher')) {
    I <- tryCatch(.model_d_v8_raw_information(input,fit,method,factor_floor),error=function(e)NULL)
    if(is.null(I)) next
    inv <- .model_d_v8_information_inverse(I)
    if(is.null(inv)) next
    nm <- c('VK_D05','CovK_D05_D510','CovK_D05_C0','VK_D510','CovK_D510_C0','VK_C0',
            'VE_D05','CovE_D05_D510','CovE_D05_C0','VE_D510','CovE_D510_C0','VE_C0')
    dimnames(inv$vcov) <- list(nm,nm)
    return(list(vcov=inv$vcov,rank=12L,condition_number=inv$condition,
                min_eigenvalue=inv$min_scaled_eigen,max_eigenvalue=NA_real_,tolerance=NA_real_,
                method=if(method=='AI')'full_joint_AI_v8' else 'full_joint_expected_Fisher_v8'))
  }
  NULL
}

# Same interval-liability estimand as model_d_temporal_interval_inference(), but
# without routing a valid v8 near-boundary root back through the generic 1e-10
# Model-D guard.  All covariance validity has already been checked with the v8
# factor floor before this function is called.
model_d_temporal_interval_inference_v8 <- function(input, fit, ai_result,
                                                   early_interval='0-5 years',
                                                   late_interval='5-10 years',
                                                   liability_model='age_linear') {
  model_d_temporal_require(input)
  if(is.null(ai_result) || is.null(ai_result$vcov)) stop('Missing v8 interval covariance')
  meta <- input$metadata
  s1 <- .model_d_scale(meta,early_interval,liability_model)
  s2 <- .model_d_scale(meta,late_interval,liability_model)
  kt <- as.numeric(meta$kernel_trace_remainder)
  if(!is.finite(kt) || kt<=0) kt <- sum(as.numeric(input$lambda))/(length(input$lambda)+input$n_perp)
  if(!is.finite(kt) || kt<=0) stop('Invalid kernel trace')

  Sp <- model_d_temporal_symm(fit$Sigma_P); Se <- model_d_temporal_symm(fit$Sigma_E)
  theta <- c(p11=Sp[1,1],p12=Sp[1,2],p22=Sp[2,2],e11=Se[1,1],e12=Se[1,2],e22=Se[2,2])
  sel <- c(1L,2L,4L,7L,8L,10L)
  Vtheta <- model_d_temporal_symm(ai_result$vcov[sel,sel,drop=FALSE])
  dimnames(Vtheta) <- list(names(theta),names(theta))

  vp1 <- kt*theta['p11']; vp2 <- kt*theta['p22']
  den1 <- vp1+theta['e11']; den2 <- vp2+theta['e22']
  H1 <- if(is.finite(den1)&&den1>0) s1*vp1/den1 else NA_real_
  H2 <- if(is.finite(den2)&&den2>0) s2*vp2/den2 else NA_real_
  if(!all(is.finite(c(H1,H2)))) stop('Non-finite interval liability estimate')
  delta <- H2-H1

  g1 <- setNames(rep(0,6),names(theta)); g2 <- g1
  g1['p11'] <- s1*kt*theta['e11']/(den1^2); g1['e11'] <- -s1*vp1/(den1^2)
  g2['p22'] <- s2*kt*theta['e22']/(den2^2); g2['e22'] <- -s2*vp2/(den2^2)
  gd <- g2-g1
  var1 <- as.numeric(t(g1)%*%Vtheta%*%g1); var2 <- as.numeric(t(g2)%*%Vtheta%*%g2)
  cov12 <- as.numeric(t(g1)%*%Vtheta%*%g2); vard <- as.numeric(t(gd)%*%Vtheta%*%gd)
  if(any(!is.finite(c(var1,var2,cov12,vard)))) stop('Non-finite v8 interval uncertainty')
  se1 <- sqrt(pmax(var1,0)); se2 <- sqrt(pmax(var2,0)); sed <- sqrt(pmax(vard,0))
  zd <- if(is.finite(sed)&&sed>0) delta/sed else NA_real_
  p_gt0 <- if(is.finite(zd)) pnorm(zd,lower.tail=FALSE) else NA_real_
  p_lt0 <- if(is.finite(zd)) pnorm(zd,lower.tail=TRUE) else NA_real_
  p_2s <- if(is.finite(zd)) 2*pnorm(-abs(zd)) else NA_real_
  dnorm_valid <- is.finite(theta['p11'])&&is.finite(theta['p22'])&&theta['p11']>0&&theta['p22']>0
  dnorm <- if(dnorm_valid) theta['p12']/sqrt(theta['p11']*theta['p22']) else NA_real_
  row <- data.frame(
    H_0to5=H1,SE_H_0to5=se1,CI_low_H_0to5=H1-1.96*se1,CI_high_H_0to5=H1+1.96*se1,
    H_5to10=H2,SE_H_5to10=se2,CI_low_H_5to10=H2-1.96*se2,CI_high_H_5to10=H2+1.96*se2,
    cov_H_0to5_5to10=cov12,
    delta_late_minus_early=delta,SE_delta_late_minus_early=sed,z_delta_late_minus_early=zd,
    p_delta_late_gt_early=p_gt0,p_delta_late_lt_early=p_lt0,p_delta_two_sided=p_2s,
    D_normalized_component_covariance=dnorm,D_normalized_component_covariance_valid=dnorm_valid,
    kernel_component_0to5=theta['p11'],kernel_covariance_early_late=theta['p12'],
    kernel_component_5to10=theta['p22'],residual_0to5=theta['e11'],
    residual_covariance_early_late=theta['e12'],residual_5to10=theta['e22'],
    liability_model=liability_model,scale_0to5=s1,scale_5to10=s2,kernel_trace=kt,
    interval_information_method=as.character(ai_result$method),stringsAsFactors=FALSE)
  list(row=row,theta=theta,theta_vcov=Vtheta,
       gradients=list(H_0to5=g1,H_5to10=g2,delta_late_minus_early=gd))
}

.model_d_v8_r_uncertainty <- function(input, fit,
                                      factor_floor=.model_d_v8_factor_floor()) {
  P <- model_d_temporal_symm(fit$Sigma_P)
  p11 <- P[1,1]; p12 <- P[1,2]; p22 <- P[2,2]
  if(!all(is.finite(c(p11,p12,p22))) || p11<=0 || p22<=0)
    return(list(ok=FALSE,se=NA_real_,method='none',error='non-positive r marginals'))
  r <- p12/sqrt(p11*p22)
  g <- c(-.5*r/p11,1/sqrt(p11*p22),0,-.5*r/p22,0,0,rep(0,6))
  gh <- c(-.5*sqrt(p22/p11),1,0,-.5*sqrt(p11/p22),0,0,rep(0,6))

  for(method in c('AI','Fisher')) {
    I <- tryCatch(.model_d_v8_raw_information(input,fit,method,factor_floor),error=function(e)NULL)
    if(is.null(I)) next
    inv <- .model_d_v8_information_inverse(I)
    if(is.null(inv)) next
    vr <- as.numeric(t(g)%*%inv$vcov%*%g)
    vh <- as.numeric(t(gh)%*%inv$vcov%*%gh)
    if(is.finite(vr) && vr>=0 && is.finite(vh) && vh>=0) {
      return(list(ok=TRUE,se=sqrt(vr),method=if(method=='AI')'delta_method_full_joint_AI' else 'delta_method_full_joint_expected_Fisher',
                  vcov=inv$vcov,condition=inv$condition,min_scaled_eigen=inv$min_scaled_eigen,
                  se_h=sqrt(vh),error=''))
    }
  }
  list(ok=FALSE,se=NA_real_,method='none',condition=NA_real_,min_scaled_eigen=NA_real_,
       se_h=NA_real_,error='AI and expected-Fisher information were not invertible')
}

model_d_temporal_unconstrained_r_inference <- function(input, fit, ai_result=NULL,
                                                       maxit=500L,
                                                       factor_floor=.model_d_v8_factor_floor(),...) {
  model_d_temporal_require(input)
  saved_dg <- .model_d_temporal_r_nll_from_covariances(input,fit$Sigma_P,fit$Sigma_E,TRUE,
                                                        factor_floor=factor_floor)
  r_initial <- if(all(is.finite(c(fit$Sigma_P[1,1],fit$Sigma_P[1,2],fit$Sigma_P[2,2]))) &&
                  fit$Sigma_P[1,1]>0 && fit$Sigma_P[2,2]>0)
    fit$Sigma_P[1,2]/sqrt(fit$Sigma_P[1,1]*fit$Sigma_P[2,2]) else NA_real_

  root <- .model_d_fit_trivariate_ai_root(input,fit,maxit=maxit,
                                           score_tol=.model_d_v8_score_tol(),
                                           factor_floor=factor_floor)
  point_ok <- isTRUE(root$fit_ok) && isTRUE(root$optimizer_converged) &&
    is.finite(root$gradient_max) && root$gradient_max<.model_d_v8_score_tol() &&
    is.finite(root$min_total_factor) && root$min_total_factor>factor_floor &&
    root$Sigma_P[1,1]>0 && root$Sigma_P[2,2]>0

  P <- model_d_temporal_symm(root$Sigma_P)
  r_hat <- if(point_ok) P[1,2]/sqrt(P[1,1]*P[2,2]) else NA_real_
  unc <- if(point_ok) .model_d_v8_r_uncertainty(input,root,factor_floor) else
    list(ok=FALSE,se=NA_real_,method='none',condition=NA_real_,min_scaled_eigen=NA_real_,se_h=NA_real_,error='no valid point estimate')
  se_ok <- point_ok && isTRUE(unc$ok) && is.finite(unc$se) && unc$se>=0
  r_se <- if(se_ok) unc$se else NA_real_
  z <- if(se_ok && r_se>0) (r_hat-1)/r_se else NA_real_
  p_r1 <- if(is.finite(z)) 2*pnorm(-abs(z)) else NA_real_
  r1_ok <- is.finite(z) && is.finite(p_r1)
  r1_error <- if(r1_ok) '' else if(!point_ok) 'no valid point estimate' else if(!isTRUE(unc$ok)) as.character(unc$error) else 'non-positive or non-finite delta-method SE'

  root_dg <- if(point_ok) .model_d_temporal_r_nll_from_covariances(input,root$Sigma_P,root$Sigma_E,TRUE,
                                                                    factor_floor=factor_floor) else
    list(nll=NA_real_,min_total_factor=NA_real_)
  h <- if(point_ok) P[1,2]-sqrt(P[1,1]*P[2,2]) else NA_real_

  # Interval magnitudes use the SAME v8 score root whenever its full joint
  # AI/Fisher covariance is usable, including roots between the old 1e-10 guard
  # and the v8 numerical floor.  Only covariance-inference failure falls back to
  # the saved Model-D fit; that fallback never erases a valid r point estimate.
  fit_interval <- fit; ai_interval <- ai_result
  interval_uses_root <- FALSE
  if(point_ok) {
    ai_try <- tryCatch(.model_d_v8_interval_vcov(input,root,factor_floor),error=function(e)NULL)
    if(!is.null(ai_try)) {
      fit_interval <- root; ai_interval <- ai_try; interval_uses_root <- TRUE
    }
  }
  if(is.null(ai_interval)) ai_interval <- model_d_temporal_ai_vcov(input,fit_interval)

  row <- data.frame(
    optimizer_version='gcta_like_ai_fisher_score_v8',
    rho_parameterization='normalized_unconstrained_trivariate_ModelD',
    r_temporal=r_hat,r_temporal_candidate=if(point_ok)r_hat else NA_real_,
    r_point_estimate_ok=point_ok,r_inference_ok=point_ok,
    r_marginals_positive=point_ok,
    r_estimate_outside_unit_interval=if(point_ok)abs(r_hat)>1 else NA,
    r_se=r_se,r_CI_low=if(se_ok)r_hat-1.96*r_se else NA_real_,
    r_CI_high=if(se_ok)r_hat+1.96*r_se else NA_real_,
    r_se_ok=se_ok,r_se_method=as.character(unc$method),
    r1_test_ok=r1_ok,r1_test_method='delta_Wald_r_from_AI_or_Fisher',
    r1_test_error=r1_error,
    z_r_equal_1=z,Wald_r_equal_1=if(is.finite(z))z^2 else NA_real_,
    p_r_equal_1=p_r1,r_equal_1_df=1L,r_equal_1_reference='Wald_chi-square_1',
    h_r_equal_1=h,SE_h_r_equal_1=if(se_ok)unc$se_h else NA_real_,
    correlation_kernel_variance_0to5=if(point_ok)P[1,1] else NA_real_,
    correlation_kernel_covariance=if(point_ok)P[1,2] else NA_real_,
    correlation_kernel_variance_5to10=if(point_ok)P[2,2] else NA_real_,
    information_condition=if(se_ok)unc$condition else NA_real_,
    information_min_scaled_eigen=if(se_ok)unc$min_scaled_eigen else NA_real_,
    free_optimizer_converged=point_ok,free_fit_ok=point_ok,
    free_gradient_max=as.numeric(root$gradient_max),
    free_min_total_factor=as.numeric(root$min_total_factor),
    free_total_covariance_valid=is.finite(root$min_total_factor)&&root$min_total_factor>factor_floor,
    free_near_covariance_boundary=is.finite(root$min_total_factor)&&root$min_total_factor<.model_d_v8_near_boundary_threshold(),
    free_optimizer_winner=as.character(root$optimizer_winner),
    free_optimizer_chart='normalized_unconstrained_score_root',
    free_algorithm=as.character(if(!is.null(root$score_root_algorithm))root$score_root_algorithm else NA_character_),
    free_optimizer_n_starts=as.integer(if(!is.null(root$optimizer_n_starts))root$optimizer_n_starts else NA_integer_),
    free_optimizer_n_converged_roots=as.integer(if(!is.null(root$optimizer_n_converged_roots))root$optimizer_n_converged_roots else NA_integer_),
    free_score_iterations=as.integer(if(!is.null(root$score_iterations))root$score_iterations else NA_integer_),
    free_ai_steps=as.integer(if(!is.null(root$ai_steps))root$ai_steps else NA_integer_),
    free_fisher_steps=as.integer(if(!is.null(root$fisher_steps))root$fisher_steps else NA_integer_),
    free_fisher_ridge_steps=as.integer(if(!is.null(root$fisher_ridge_steps))root$fisher_ridge_steps else NA_integer_),
    free_global_regularity_ok=NA,
    temporal_r_factor_floor=factor_floor,
    temporal_r_near_boundary_threshold=.model_d_v8_near_boundary_threshold(),
    r_temporal_initial=r_initial,
    r_temporal_shift_after_refinement=if(point_ok&&is.finite(r_initial))r_hat-r_initial else NA_real_,
    nll_r_free_initial=as.numeric(saved_dg$nll),
    nll_r_free=if(point_ok)as.numeric(root_dg$nll) else NA_real_,
    nll_free_refinement_gain=if(point_ok&&is.finite(saved_dg$nll))saved_dg$nll-root_dg$nll else NA_real_,
    free_refined_for_r1_test=FALSE,
    nll_r_equal_1=NA_real_,r1_nesting_gap_nll=NA_real_,nesting_refit_iterations=0L,
    LRT_r_equal_1=NA_real_,free_dominates_null=NA,null_fit_ok=NA,
    null_optimizer_converged=NA,null_gradient_max=NA_real_,null_min_total_factor=NA_real_,
    interval_inference_uses_r_root=interval_uses_root,
    point_estimate_failure_reason=if(point_ok)'' else as.character(if(!is.null(root$failure_reason))root$failure_reason else 'score root not validated'),
    stringsAsFactors=FALSE
  )

  .model_d_wald_message('v8 result: point_ok=',point_ok,
    '; r=',format(r_hat,digits=5),'; SE_ok=',se_ok,'; SE=',format(r_se,digits=4),
    '; min factor=',format(root$min_total_factor,scientific=TRUE,digits=3),
    '; score=',format(root$gradient_max,scientific=TRUE,digits=3))

  list(summary=row,free_fit=root,fit_for_interval_inference=fit_interval,
       ai=ai_interval,null_fit=NULL,LRT=NA_real_,p_chisq1=NA_real_)
}
