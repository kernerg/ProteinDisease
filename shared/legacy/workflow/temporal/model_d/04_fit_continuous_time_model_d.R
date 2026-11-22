#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(optparse)
})

# ============================================================
# Continuous-time Model-D random-regression REML for prospective
# protein- or SNP-associated disease architecture
# ============================================================
#
# PURPOSE
# -------
# Test whether the modality-associated effects linked to prospective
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
# H1 has two additional Model-D component parameters
# (sigma0T and sigmaT^2).  In Model D both are unrestricted raw
# symmetric-component parameters, so the null imposes two regular equality
# restrictions and the primary test uses:
#
#   LRT ~ chi-square(df = 2).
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
# This script reuses the SAME modality-specific spectral cache and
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


# Model-D generic modality label is supplied by the wrapper.
modality <- tolower(Sys.getenv("MODEL_D_MODALITY", unset="protein"))
if (!modality %in% c("protein","snp")) stop("MODEL_D_MODALITY must be protein or snp")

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


# ============================================================
# 4D. Model-D continuous-time REML
# ============================================================
# The original random-regression implementation parameterized Omega as PSD.
# Model D instead estimates the 2x2 random-regression component Omega as an
# arbitrary symmetric matrix.  Sigma_E remains PD and every spectral total
# covariance Sigma_E + lambda_j B Omega B' must be PD.
#
# H0 (time-constant): Omega = [[g,0],[0,0]] with scalar g unconstrained.
# H1 (linear time):   Omega = [[g00,g0T],[g0T,gTT]] fully symmetric.
# H1 therefore adds exactly two regular parameters; the primary interaction
# LRT uses chi-square(df=2) without a variance-boundary argument.

ctd_symm <- function(x) (as.matrix(x)+t(as.matrix(x)))/2

ctd_pd_floor <- function(S,rel=1e-10) {
  S<-ctd_symm(S); ee<-eigen(S,symmetric=TRUE); fl<-max(1e-12,max(abs(ee$values),1)*rel)
  ctd_symm(ee$vectors%*%diag(pmax(ee$values,fl),nrow=length(ee$values))%*%t(ee$vectors))
}

ctd_pack_residual_exact <- function(S) {
  S<-ctd_symm(S); K<-nrow(S); R<-tryCatch(chol(S),error=function(e)NULL);if(is.null(R))stop("Residual covariance not PD")
  L<-t(R);out<-numeric(K*(K+1L)/2L);z<-1L
  for(i in seq_len(K))for(j in seq_len(i)){out[z]<-if(i==j)log(L[i,j])else L[i,j];z<-z+1L};out
}

ctd_sufficient <- function(Y,common) {
  Y_res<-qr.resid(common$qrC,Y);Z<-crossprod(common$U,Y_res)
  Yperp<-ctd_symm(crossprod(Y_res)-crossprod(Z))
  list(Y_res=Y_res,Z=Z,Yperp=Yperp,lambda=as.numeric(common$lambda),n_perp=as.integer(common$n_perp),
       n_eff=length(common$lambda)+as.integer(common$n_perp),S0=ctd_symm(crossprod(Y_res)/(length(common$lambda)+as.integer(common$n_perp))))
}

ctd_nll <- function(suff,Sigma_e,Omega,B,return_diagnostics=FALSE) {
  Se<-ctd_symm(Sigma_e);Om<-ctd_symm(Omega);Sp<-ctd_symm(B%*%Om%*%t(B));K<-ncol(suff$Z);r<-length(suff$lambda)
  Re<-tryCatch(chol(Se),error=function(e)NULL)
  if(is.null(Re)){if(return_diagnostics)return(list(nll=Inf,min_total_factor=-Inf,min_eig_component=min(eigen(Sp,symmetric=TRUE,only.values=TRUE)$values)));return(Inf)}
  W0<-forwardsolve(t(Re),diag(K));BB<-ctd_symm(W0%*%Sp%*%t(W0));ee<-tryCatch(eigen(BB,symmetric=TRUE),error=function(e)NULL)
  if(is.null(ee)||any(!is.finite(ee$values))){if(return_diagnostics)return(list(nll=Inf,min_total_factor=-Inf,min_eig_component=NA_real_));return(Inf)}
  d<-as.numeric(ee$values);scales<-1+outer(suff$lambda,d);mt<-min(scales)
  if(any(!is.finite(scales))||mt<=1e-10){if(return_diagnostics)return(list(nll=Inf,min_total_factor=mt,min_eig_component=min(eigen(Sp,symmetric=TRUE,only.values=TRUE)$values)));return(Inf)}
  T0<-t(W0)%*%ee$vectors;Zt<-suff$Z%*%T0
  logdet_spec<-r*2*sum(log(diag(Re)))+sum(log(scales));quad_spec<-sum(Zt^2/scales)
  Sei<-chol2inv(Re);logdet_perp<-suff$n_perp*2*sum(log(diag(Re)));quad_perp<-sum(suff$Yperp*t(Sei))
  val<-0.5*(logdet_spec+quad_spec+logdet_perp+quad_perp+suff$n_eff*K*log(2*pi));if(!is.finite(val))val<-Inf
  if(!return_diagnostics)return(val)
  list(nll=val,min_total_factor=mt,min_eig_component=min(eigen(Sp,symmetric=TRUE,only.values=TRUE)$values),
       min_eig_Omega=min(eigen(Om,symmetric=TRUE,only.values=TRUE)$values))
}

ctd_residual_bounds <- function(K) {
  q<-K*(K+1L)/2L;lo<-hi<-numeric(q);z<-1L
  for(i in seq_len(K))for(j in seq_len(i)){if(i==j){lo[z]<--20;hi[z]<-3}else{lo[z]<--5;hi[z]<-5};z<-z+1L}
  list(lower=lo,upper=hi)
}

ctd_fit_null <- function(suff,B,maxit=1200L) {
  K<-ncol(suff$Z);q<-K*(K+1L)/2L;rb<-ctd_residual_bounds(K);kt<-sum(suff$lambda)/suff$n_eff
  b0<-B[,1];gscale<-median(diag(suff$S0)/pmax(kt*b0^2,1e-8),na.rm=TRUE);if(!is.finite(gscale)||gscale<=0)gscale<-1e-3
  pbound<-max(1,20*gscale);lower<-c(-pbound,rb$lower);upper<-c(pbound,rb$upper)
  nll<-function(par){g<-par[1];Se<-unpack_covariance_K(par[1+seq_len(q)],K);Om<-matrix(c(g,0,0,0),2,2);v<-ctd_nll(suff,Se,Om,B);if(is.finite(v))v else 1e100}
  starts<-list();labels<-character()
  for(fr in c(-.5,-.25,-.1,0,.01,.03,.1,.25,.5)){
    g<-fr*gscale;Sp<-tcrossprod(b0)*g;Se<-ctd_pd_floor(suff$S0-kt*Sp)
    starts[[length(starts)+1L]]<-c(g,ctd_pack_residual_exact(Se));labels<-c(labels,paste0("g_",fr))
  }
  fits<-lapply(starts,function(st)tryCatch(optim(pmin(pmax(st,lower),upper),nll,method="L-BFGS-B",lower=lower,upper=upper,
    control=list(maxit=maxit,fnscale=suff$n_eff,ndeps=rep(1e-5,length(st)))),error=function(e)e))
  cand<-starts;clab<-paste0(labels,"_initial");cconv<-rep(NA_integer_,length(starts));copt<-rep(FALSE,length(starts))
  for(i in seq_along(fits))if(!inherits(fits[[i]],"error")){v<-nll(fits[[i]]$par);if(is.finite(v)&&v<1e99){cand[[length(cand)+1L]]<-fits[[i]]$par;clab<-c(clab,paste0(labels[i],"_optim"));cconv<-c(cconv,fits[[i]]$convergence);copt<-c(copt,TRUE)}}
  vals<-vapply(cand,nll,numeric(1));good<-which(is.finite(vals)&vals<1e99);if(!length(good))stop("All continuous Model-D null starts failed");best<-min(vals[good]);tie<-good[vals[good]<=best+max(1e-8,1e-10*abs(best))]
  cv<-tie[copt[tie]&!is.na(cconv[tie])&cconv[tie]==0L];ib<-if(length(cv))cv[which.min(vals[cv])]else tie[which.min(vals[tie])]
  par<-cand[[ib]];g<-par[1];Se<-unpack_covariance_K(par[1+seq_len(q)],K);Om<-matrix(c(g,0,0,0),2,2);dg<-ctd_nll(suff,Se,Om,B,TRUE)
  list(Omega=Om,Sigma_e=Se,nll=dg$nll,convergence=cconv[ib],fit_ok=is.finite(dg$nll)&&dg$min_total_factor>0&&isTRUE(copt[ib])&&!is.na(cconv[ib])&&cconv[ib]==0L,
       optimizer_converged=isTRUE(copt[ib])&&!is.na(cconv[ib])&&cconv[ib]==0L,
       optimizer_winner=clab[ib],min_total_factor=dg$min_total_factor,
       starts=data.table(label=labels,initial_nll=vapply(starts,nll,numeric(1)),optimized_nll=vapply(fits,function(x)if(inherits(x,"error"))NA_real_ else nll(x$par),numeric(1)),
                         convergence=vapply(fits,function(x)if(inherits(x,"error"))999L else as.integer(x$convergence),integer(1))))
}

ctd_fit_alt <- function(suff,B,null_fit,maxit=1800L,reference=NULL,modelD_reference_Omega=NULL) {
  K<-ncol(suff$Z);q<-K*(K+1L)/2L;rb<-ctd_residual_bounds(K);kt<-sum(suff$lambda)/suff$n_eff
  scale0<-max(abs(null_fit$Omega[1,1]),median(diag(suff$S0),na.rm=TRUE),1e-4);pbound<-max(1,20*scale0)
  lower<-c(rep(-pbound,3),rb$lower);upper<-c(rep(pbound,3),rb$upper)
  unpackO<-function(v)matrix(c(v[1],v[2],v[2],v[3]),2,2,byrow=TRUE)
  nll<-function(par){Om<-unpackO(par[1:3]);Se<-unpack_covariance_K(par[3+seq_len(q)],K);v<-ctd_nll(suff,Se,Om,B);if(is.finite(v))v else 1e100}
  starts<-list(c(null_fit$Omega[1,1],0,0,ctd_pack_residual_exact(null_fit$Sigma_e)));labels<-"embedded_null"
  if(!is.null(reference)&&!is.null(reference$Omega_p)&&!is.null(reference$Sigma_e)){
    st<-c(reference$Omega_p[1,1],reference$Omega_p[1,2],reference$Omega_p[2,2],ctd_pack_residual_exact(reference$Sigma_e));
    if(is.finite(nll(st))&&nll(st)<1e99){starts[[length(starts)+1L]]<-st;labels<-c(labels,"old_PSD_reference")}
  }
  if(!is.null(modelD_reference_Omega)){
    Om<-ctd_symm(modelD_reference_Omega)
    if(all(dim(Om)==c(2,2))&&all(is.finite(Om))){
      Sp<-ctd_symm(B%*%Om%*%t(B));Se<-ctd_pd_floor(suff$S0-kt*Sp)
      st<-c(Om[1,1],Om[1,2],Om[2,2],ctd_pack_residual_exact(Se))
      if(is.finite(nll(st))&&nll(st)<1e99){starts[[length(starts)+1L]]<-st;labels<-c(labels,"broad_window_ModelD_reference")}
    }
  }
  # Signed raw-symmetric starts. Residual starts are adjusted to keep the total
  # empirical covariance close to S0, so negative slope variance is explored.
  patterns<-rbind(c(0,0,.10),c(0,0,-.10),c(0,0,.50),c(0,0,-.50),c(0,.10,.10),c(0,-.10,.10),c(0,.25,.25),c(0,-.25,.25),c(0,.10,-.10),c(0,-.10,-.10))
  for(i in seq_len(nrow(patterns))){v<-c(null_fit$Omega[1,1],patterns[i,2]*scale0,patterns[i,3]*scale0);Om<-unpackO(v);Sp<-B%*%Om%*%t(B);Se<-ctd_pd_floor(suff$S0-kt*Sp);st<-c(v,ctd_pack_residual_exact(Se));if(is.finite(nll(st))&&nll(st)<1e99){starts[[length(starts)+1L]]<-st;labels<-c(labels,paste0("signed_",i))}}
  fits<-lapply(starts,function(st)tryCatch(optim(pmin(pmax(st,lower),upper),nll,method="L-BFGS-B",lower=lower,upper=upper,
    control=list(maxit=maxit,fnscale=suff$n_eff,ndeps=rep(1e-5,length(st)))),error=function(e)e))
  cand<-starts;clab<-paste0(labels,"_initial");cconv<-rep(NA_integer_,length(starts));copt<-rep(FALSE,length(starts))
  for(i in seq_along(fits))if(!inherits(fits[[i]],"error")){v<-nll(fits[[i]]$par);if(is.finite(v)&&v<1e99){cand[[length(cand)+1L]]<-fits[[i]]$par;clab<-c(clab,paste0(labels[i],"_optim"));cconv<-c(cconv,fits[[i]]$convergence);copt<-c(copt,TRUE)}}
  vals<-vapply(cand,nll,numeric(1));good<-which(is.finite(vals)&vals<1e99);if(!length(good))stop("All continuous Model-D alternative starts failed")
  best<-min(vals[good]);tie<-good[vals[good]<=best+max(1e-8,1e-10*abs(best))];cv<-tie[copt[tie]&!is.na(cconv[tie])&cconv[tie]==0L];ib<-if(length(cv))cv[which.min(vals[cv])]else tie[which.min(vals[tie])]
  par<-cand[[ib]];Om<-unpackO(par[1:3]);Se<-unpack_covariance_K(par[3+seq_len(q)],K);dg<-ctd_nll(suff,Se,Om,B,TRUE)
  list(Omega=Om,Sigma_e=Se,nll=dg$nll,convergence=cconv[ib],fit_ok=is.finite(dg$nll)&&dg$min_total_factor>0&&isTRUE(copt[ib])&&!is.na(cconv[ib])&&cconv[ib]==0L,
       optimizer_converged=isTRUE(copt[ib])&&!is.na(cconv[ib])&&cconv[ib]==0L,
       optimizer_winner=clab[ib],min_total_factor=dg$min_total_factor,min_eig_Omega=dg$min_eig_Omega,
       starts=data.table(label=labels,initial_nll=vapply(starts,nll,numeric(1)),optimized_nll=vapply(fits,function(x)if(inherits(x,"error"))NA_real_ else nll(x$par),numeric(1)),
                         convergence=vapply(fits,function(x)if(inherits(x,"error"))999L else as.integer(x$convergence),integer(1))))
}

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


# Cohort-specific transforms change the random-regression design and require refitting.
liability_transform <- Sys.getenv("PD_CONTINUOUS_LIABILITY_TRANSFORM","age_only")
stopifnot(liability_transform %in% c("none","age_only","all_fixed_effects"))
P <- Sys.getenv("PROTEINDISEASE_PAPER_PACKAGE_ROOT")
ecfg <- new.env(parent=baseenv());sys.source(file.path(P,"config.R"),ecfg)
source(file.path(P,"workflow/legacy/fresh_build/liability_scales.R"))
dsource <- readRDS(file.path(ecfg$DISEASE_TRAIT_ROOT,paste0(opt$code,".rds")))
js <- match(as.character(dt$eid),as.character(dsource$eid));stopifnot(!anyNA(js))
stopifnot(identical(as.integer(dt$C0),as.integer(dsource$C0[js])),identical(as.integer(C5),as.integer(dsource$C5[js])),identical(as.integer(C10),as.integer(dsource$C10[js])))
if(liability_transform=="all_fixed_effects"){
 fx <- fread(file.path(ecfg$INPUT_BUILD_ROOT,"03_paper_cohort/fixed_effect_design.tsv.gz"))
 jx <- match(as.character(dt$eid),as.character(fx$eid));stopifnot(!anyNA(jx));fx<-fx[jx]
 nonage <- setdiff(names(fx),c("eid","(Intercept)","AGE"));Xall<-as.matrix(fx[,..nonage]);storage.mode(Xall)<-"double"
 afall<-fit_all_fixed_effects_temporal_model(dt$C0,C5,C10,dt$AGE,Xall,age_fit=age_fit)
 stopifnot(isTRUE(afall$fit_ok))
}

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

  if(liability_transform=="none"){
    ks<-mean(CUM[,match(start,boundaries)]);ke<-mean(CUM[,match(end,boundaries)])
    bs<-qnorm(1-ks);be<-qnorm(1-ke)
  }else if(liability_transform=="all_fixed_effects"){
    bs<-all_fixed_effects_threshold(afall,dt$AGE,start,Xall)
    be<-all_fixed_effects_threshold(afall,dt$AGE,end,Xall)
  }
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


# ============================================================
# 11D. Fit Model-D constant and linear-time models
# ============================================================
message("\nFitting Model-D time-constant ",modality," component...")
suff <- ctd_sufficient(Y,common)
fit0 <- ctd_fit_null(suff,B,maxit=max(1200L,opt$maxit))

# Optional old PSD continuous-time protein fit is used only as an optimizer
# start. It is never treated as the Model-D answer.
reference <- NULL
ref_file <- Sys.getenv("MODEL_D_CONTINUOUS_REFERENCE_RDS",unset="")
if(nzchar(ref_file)&&file.exists(ref_file)){
  rr<-tryCatch(readRDS(ref_file),error=function(e)NULL)
  if(is.list(rr)&&!is.null(rr$linear_time_fit)) reference<-rr$linear_time_fit
}
# Optional start derived from the already-fitted broad-window Model D.  The
# broad direct interval component is converted from observed to liability
# coefficient scale, then solved exactly for Omega at t=-0.5,+0.5.
modelD_reference_Omega <- NULL
broad_fit_file <- Sys.getenv("MODEL_D_CONTINUOUS_BROAD_FIT_RDS",unset="")
if(nzchar(broad_fit_file)&&file.exists(broad_fit_file)){
  br<-tryCatch(readRDS(broad_fit_file),error=function(e)NULL)
  if(is.list(br)&&!is.null(br$Sigma_P)&&all(dim(as.matrix(br$Sigma_P))==c(3,3))){
    P05<-mean(C5-dt$C0);P510<-mean(C10-C5)
    s05<-age_linear_scale_interval(0,5,P05)$scale;s510<-age_linear_scale_interval(5,10,P510)$scale
    if(all(is.finite(c(s05,s510)))&&s05>0&&s510>0){
      Spb<-ctd_symm(br$Sigma_P)[1:2,1:2,drop=FALSE]
      A11<-Spb[1,1]*s05;A22<-Spb[2,2]*s510;A12<-Spb[1,2]*sqrt(s05*s510)
      gTT<-A11+A22-2*A12;g0T<-(A22-A11)/2;g00<-A12+.25*gTT
      modelD_reference_Omega<-matrix(c(g00,g0T,g0T,gTT),2,2,byrow=TRUE)
      message("Using broad-window trivariate unbounded covariance estimate as an additional continuous-time start")
    }
  }
}
message("Fitting Model-D linear ",modality," x time component...")
fit1 <- ctd_fit_alt(suff,B,fit0,maxit=max(1800L,2L*opt$maxit),reference=reference,modelD_reference_Omega=modelD_reference_Omega)

LRT <- 2*(fit0$nll-fit1$nll)
if(!is.finite(LRT)||LRT < -1e-5) stop("Alternative Model-D continuous-time fit is worse than its nested null; optimization incomplete")
LRT <- max(0,LRT); p_time <- pchisq(LRT,df=2,lower.tail=FALSE)
Omega <- fit1$Omega; sigma0_sq<-Omega[1,1];sigma0T<-Omega[1,2];sigmaT_sq<-Omega[2,2]
r_intercept_slope<-if(sigma0_sq>0&&sigmaT_sq>0)sigma0T/sqrt(sigma0_sq*sigmaT_sq)else NA_real_
t_early<--0.5;t_late<-0.5
vfun<-function(t)sigma0_sq+2*t*sigma0T+t^2*sigmaT_sq
cfun<-function(a,b)sigma0_sq+(a+b)*sigma0T+a*b*sigmaT_sq
Vp_early<-vfun(t_early);Vp_late<-vfun(t_late);Cov_early_late<-cfun(t_early,t_late)
r_implied<-if(Vp_early>0&&Vp_late>0)Cov_early_late/sqrt(Vp_early*Vp_late)else NA_real_

Vp_liability_at_t <- vapply(time_coordinate,vfun,numeric(1))
continuous_curve<-data.table(interval=interval_labels,midpoint_years=interval_mid,time_coordinate=time_coordinate,V_component_liability=Vp_liability_at_t)
pairwise_r<-rbindlist(lapply(seq_len(K_intervals),function(a)rbindlist(lapply(a:K_intervals,function(b){va<-vfun(time_coordinate[a]);vb<-vfun(time_coordinate[b]);cv<-cfun(time_coordinate[a],time_coordinate[b]);data.table(
  interval_1=interval_labels[a],interval_2=interval_labels[b],midpoint_1=interval_mid[a],midpoint_2=interval_mid[b],
  covariance_component=cv,r_temporal=if(va>0&&vb>0)cv/sqrt(va*vb)else NA_real_,correlation_valid=va>0&&vb>0)}))))

result<-data.table(code=opt$code,modality=modality,liability_transform=liability_transform,model="Model_D_continuous_time",phenotype_definition="target_prevalent_only",
  n=nrow(Y),n_intervals=K_intervals,boundaries=paste(boundaries,collapse=","),time_center_years=opt$time_center,time_scale_years=opt$time_scale,
  gamma=age_fit$gamma,threshold_T=age_fit$T,nll_constant=fit0$nll,nll_linear_time=fit1$nll,
  LRT_component_x_time=LRT,p_component_x_time_chisq2=p_time,df_component_x_time=2L,
  sigma0_sq_liability=sigma0_sq,sigma0T_liability=sigma0T,sigmaT_sq_liability=sigmaT_sq,
  min_eig_Omega=fit1$min_eig_Omega,min_total_factor=fit1$min_total_factor,r_intercept_slope=r_intercept_slope,
  V_early_0to5_liability=Vp_early,V_late_5to10_liability=Vp_late,Cov_early_late_liability=Cov_early_late,
  r_implied_0to5_5to10=r_implied,r_implied_valid=is.finite(r_implied),
  convergence_constant=fit0$convergence,convergence_linear_time=fit1$convergence,
  winner_constant=fit0$optimizer_winner,winner_linear_time=fit1$optimizer_winner,fit_ok=isTRUE(fit0$fit_ok)&&isTRUE(fit1$fit_ok))
if(modality=="protein") result[,`:=`(rP_continuous=r_implied,p_protein_x_time=p_time)]
if(modality=="snp") result[,`:=`(rG_continuous=r_implied,p_snp_x_time=p_time)]

fwrite(result,file.path(opt$out_dir,"continuous_time_modelD_interaction_test.tsv"),sep="\t")
fwrite(scale_info,file.path(opt$out_dir,"continuous_time_modelD_interval_scaling.tsv"),sep="\t")
fwrite(continuous_curve,file.path(opt$out_dir,"continuous_time_modelD_variance_curve.tsv"),sep="\t")
fwrite(pairwise_r,file.path(opt$out_dir,"continuous_time_modelD_correlation_matrix_long.tsv"),sep="\t")
fwrite(fit0$starts,file.path(opt$out_dir,"continuous_time_modelD_null_starts.tsv"),sep="\t")
fwrite(fit1$starts,file.path(opt$out_dir,"continuous_time_modelD_linear_starts.tsv"),sep="\t")
saveRDS(list(code=opt$code,modality=modality,boundaries=boundaries,interval_mid=interval_mid,time_coordinate=time_coordinate,B=B,
  liability_transform=liability_transform,liability_scaling=scale_info,null_fit=fit0,linear_time_fit=fit1,result=result,pairwise_r=pairwise_r),
  file.path(opt$out_dir,"continuous_time_modelD_model.rds"),compress=FALSE)
message("Continuous-time unbounded linear random-regression complete: ",modality," ",opt$code,
        "; LRT=",format(LRT,digits=5),"; chi2(2) P=",format(p_time,digits=4),
        "; r(0-5,5-10)=",format(r_implied,digits=5))
