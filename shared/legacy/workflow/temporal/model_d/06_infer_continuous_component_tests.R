#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(optparse)
})

# ============================================================
# Post-hoc component inference for an EXISTING continuous-time Model-D fit
#
# This script reconstructs the sufficient statistics but NEVER refits or
# overwrites the unrestricted Model-D result. It only fits two constrained
# null models used for Fig. 5 component-specific inference.
# ============================================================
#
# PURPOSE
# -------
# Starting from the already-fitted unrestricted continuous-time Model-D model,
# fit two lightweight constrained nulls:
#   (1) equal 0-5 and 5-10 interval-average PDV (sigma0T = 0);
#   (2) rank-one coefficient component (no directional remodeling).
# The unrestricted Omega/NLL is read from continuous_time_modelD_model.rds.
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
# The formal OVERALL protein x time test compares:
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
# Two additional one-df constrained tests are fit for Fig. 5:
#
#   (a) equal interval-average PDV: H0 sigma0T = 0;
#   (b) no directional remodeling: H0 rank(Omega) = 1.
#
# The first tests net 0-5 versus 5-10 PDV attenuation/amplification. The second
# tests whether the temporal protein-effect vector remains proportional to one
# common protein-effect axis. These are distinct from the omnibus df=2 test.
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


# Constrained Model-D fit for the null of no difference in interval-average
# component variance between 0-5 y and 5-10 y. With t*=(year-5)/5,
#
#   mean_{0-5} Var[beta(t*)] = g00 - g0T + gTT/3
#   mean_{5-10} Var[beta(t*)] = g00 + g0T + gTT/3,
#
# so equality of the two interval-average PDVs is exactly H0: g0T = 0.
# Because Model D estimates the raw symmetric Omega without a PSD constraint,
# this is one regular equality restriction and is tested with chi-square(1).
ctd_fit_equal_interval_pdv <- function(suff,B,alt_fit,maxit=1800L) {
  K<-ncol(suff$Z);q<-K*(K+1L)/2L;rb<-ctd_residual_bounds(K);kt<-sum(suff$lambda)/suff$n_eff
  scale0<-max(abs(alt_fit$Omega),median(diag(suff$S0),na.rm=TRUE),1e-4);pbound<-max(1,20*scale0)
  lower<-c(rep(-pbound,2),rb$lower);upper<-c(rep(pbound,2),rb$upper)
  unpackO<-function(v)matrix(c(v[1],0,0,v[2]),2,2,byrow=TRUE)
  nll<-function(par){Om<-unpackO(par[1:2]);Se<-unpack_covariance_K(par[2+seq_len(q)],K);v<-ctd_nll(suff,Se,Om,B);if(is.finite(v))v else 1e100}
  starts<-list();labels<-character()
  Om0<-unpackO(c(alt_fit$Omega[1,1],alt_fit$Omega[2,2]))
  Se0<-ctd_pd_floor(suff$S0-kt*(B%*%Om0%*%t(B)))
  starts[[1L]]<-c(Om0[1,1],Om0[2,2],ctd_pack_residual_exact(Se0));labels<-"projected_alt"
  for(fr0 in c(-.5,-.1,0,.1,.5)){
    for(frT in c(-.5,-.1,0,.1,.5)){
      Om<-unpackO(c(fr0*scale0,frT*scale0));Se<-ctd_pd_floor(suff$S0-kt*(B%*%Om%*%t(B)))
      st<-c(Om[1,1],Om[2,2],ctd_pack_residual_exact(Se))
      if(is.finite(nll(st))&&nll(st)<1e99){starts[[length(starts)+1L]]<-st;labels<-c(labels,paste0("grid_",fr0,"_",frT))}
    }
  }
  fits<-lapply(starts,function(st)tryCatch(
    optim(pmin(pmax(st,lower),upper),nll,method="L-BFGS-B",lower=lower,upper=upper,
          control=list(maxit=maxit,fnscale=suff$n_eff,ndeps=rep(1e-5,length(st)))),error=function(e)e))
  cand<-starts;clab<-paste0(labels,"_initial");cconv<-rep(NA_integer_,length(starts));copt<-rep(FALSE,length(starts))
  for(i in seq_along(fits))if(!inherits(fits[[i]],"error")){v<-nll(fits[[i]]$par);if(is.finite(v)&&v<1e99){cand[[length(cand)+1L]]<-fits[[i]]$par;clab<-c(clab,paste0(labels[i],"_optim"));cconv<-c(cconv,fits[[i]]$convergence);copt<-c(copt,TRUE)}}
  vals<-vapply(cand,nll,numeric(1));good<-which(is.finite(vals)&vals<1e99);if(!length(good))stop("All equal-interval-PDV constrained starts failed")
  best<-min(vals[good]);tie<-good[vals[good]<=best+max(1e-8,1e-10*abs(best))];cv<-tie[copt[tie]&!is.na(cconv[tie])&cconv[tie]==0L];ib<-if(length(cv))cv[which.min(vals[cv])]else tie[which.min(vals[tie])]
  par<-cand[[ib]];Om<-unpackO(par[1:2]);Se<-unpack_covariance_K(par[2+seq_len(q)],K);dg<-ctd_nll(suff,Se,Om,B,TRUE)
  list(Omega=Om,Sigma_e=Se,nll=dg$nll,convergence=cconv[ib],fit_ok=is.finite(dg$nll)&&dg$min_total_factor>0&&isTRUE(copt[ib])&&!is.na(cconv[ib])&&cconv[ib]==0L,
       optimizer_converged=isTRUE(copt[ib])&&!is.na(cconv[ib])&&cconv[ib]==0L,optimizer_winner=clab[ib],min_total_factor=dg$min_total_factor,
       starts=data.table(label=labels,initial_nll=vapply(starts,nll,numeric(1)),optimized_nll=vapply(fits,function(x)if(inherits(x,"error"))NA_real_ else nll(x$par),numeric(1)),convergence=vapply(fits,function(x)if(inherits(x,"error"))999L else as.integer(x$convergence),integer(1))))
}

# Constrained Model-D fit for "no directional remodeling". If all temporal
# protein effects are proportional to one common protein-effect vector, the
# 2x2 coefficient matrix has rank one. Rank is invariant to changing the time
# origin, so this is equivalent to the 0->10-y change being proportional to
# the baseline effect vector.
#
# A general rank-one symmetric matrix is parameterized as
# Omega=lambda*v(theta)v(theta)', with v=(cos(theta),sin(theta))'. Lambda is
# unrestricted, matching Model D's raw-symmetric component parameterization.
# This removes one degree of freedom relative to unrestricted Omega, so the
# primary remodeling LRT uses chi-square(1) away from the degenerate lambda=0
# case. The fit diagnostics expose that case for audit.
ctd_fit_rank1 <- function(suff,B,alt_fit,maxit=2200L) {
  K<-ncol(suff$Z);q<-K*(K+1L)/2L;rb<-ctd_residual_bounds(K);kt<-sum(suff$lambda)/suff$n_eff
  scale0<-max(abs(alt_fit$Omega),median(diag(suff$S0),na.rm=TRUE),1e-4);pbound<-max(1,20*scale0)
  lower<-c(-pbound,-pi/2,rb$lower);upper<-c(pbound,pi/2,rb$upper)
  unpackO<-function(v){vv<-c(cos(v[2]),sin(v[2]));v[1]*tcrossprod(vv)}
  nll<-function(par){Om<-unpackO(par[1:2]);Se<-unpack_covariance_K(par[2+seq_len(q)],K);v<-ctd_nll(suff,Se,Om,B);if(is.finite(v))v else 1e100}
  starts<-list();labels<-character()
  ee<-eigen(ctd_symm(alt_fit$Omega),symmetric=TRUE);j<-which.max(abs(ee$values));lam<-ee$values[j];vv<-ee$vectors[,j];th<-atan2(vv[2],vv[1])
  while(th>pi/2) th<-th-pi
  while(th< -pi/2) th<-th+pi
  Om<-unpackO(c(lam,th));Se<-ctd_pd_floor(suff$S0-kt*(B%*%Om%*%t(B)))
  starts[[1L]]<-c(lam,th,ctd_pack_residual_exact(Se));labels<-"spectral_projection"
  angle_grid<-c(-1.45,-1.15,-.8,-.5,-.25,0,.25,.5,.8,1.15,1.45)
  for(th0 in angle_grid){for(lam0 in c(-.5,-.1,.1,.5)*scale0){Om<-unpackO(c(lam0,th0));Se<-ctd_pd_floor(suff$S0-kt*(B%*%Om%*%t(B)));st<-c(lam0,th0,ctd_pack_residual_exact(Se));if(is.finite(nll(st))&&nll(st)<1e99){starts[[length(starts)+1L]]<-st;labels<-c(labels,paste0("grid_",sprintf("%.2f",th0),"_",lam0/scale0))}}}
  fits<-lapply(starts,function(st)tryCatch(
    optim(pmin(pmax(st,lower),upper),nll,method="L-BFGS-B",lower=lower,upper=upper,
          control=list(maxit=maxit,fnscale=suff$n_eff,ndeps=rep(1e-5,length(st)))),error=function(e)e))
  cand<-starts;clab<-paste0(labels,"_initial");cconv<-rep(NA_integer_,length(starts));copt<-rep(FALSE,length(starts))
  for(i in seq_along(fits))if(!inherits(fits[[i]],"error")){v<-nll(fits[[i]]$par);if(is.finite(v)&&v<1e99){cand[[length(cand)+1L]]<-fits[[i]]$par;clab<-c(clab,paste0(labels[i],"_optim"));cconv<-c(cconv,fits[[i]]$convergence);copt<-c(copt,TRUE)}}
  vals<-vapply(cand,nll,numeric(1));good<-which(is.finite(vals)&vals<1e99);if(!length(good))stop("All rank-one remodeling-null starts failed")
  best<-min(vals[good]);tie<-good[vals[good]<=best+max(1e-8,1e-10*abs(best))];cv<-tie[copt[tie]&!is.na(cconv[tie])&cconv[tie]==0L];ib<-if(length(cv))cv[which.min(vals[cv])]else tie[which.min(vals[tie])]
  par<-cand[[ib]];Om<-unpackO(par[1:2]);Se<-unpack_covariance_K(par[2+seq_len(q)],K);dg<-ctd_nll(suff,Se,Om,B,TRUE)
  list(Omega=Om,Sigma_e=Se,nll=dg$nll,convergence=cconv[ib],fit_ok=is.finite(dg$nll)&&dg$min_total_factor>0&&isTRUE(copt[ib])&&!is.na(cconv[ib])&&cconv[ib]==0L,
       optimizer_converged=isTRUE(copt[ib])&&!is.na(cconv[ib])&&cconv[ib]==0L,optimizer_winner=clab[ib],min_total_factor=dg$min_total_factor,rank1_lambda=par[1],rank1_theta=par[2],
       starts=data.table(label=labels,initial_nll=vapply(starts,nll,numeric(1)),optimized_nll=vapply(fits,function(x)if(inherits(x,"error"))NA_real_ else nll(x$par),numeric(1)),convergence=vapply(fits,function(x)if(inherits(x,"error"))999L else as.integer(x$convergence),integer(1))))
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



# ============================================================
# 11. Post-hoc constrained inference from the EXISTING fit
# ============================================================
# Reconstruct sufficient statistics exactly as in the original fit, but load
# the unrestricted fit from disk.  Nothing below calls ctd_fit_null() or
# ctd_fit_alt(), and the original interaction-test/model files are never
# overwritten.
suff <- ctd_sufficient(Y, common)

# ============================================================
# 11a. One-step unbounded half-window r from the STABLE PSD
#      continuous-time REML fit.
# ============================================================
# This is the continuous-time analogue of the primary broad-window estimator
# used in Fig. 6b.  It uses all five 2-year interval outcomes through the
# continuous random-regression likelihood, but starts from the stable PSD fit
# and takes one Fisher/AI scoring step in RAW (Omega, Sigma_E) covariance
# coordinates.  The scalar r update is not clipped to [-1,1].
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])
package_root <- dirname(dirname(dirname(dirname(normalizePath(this_file)))))
source(file.path(package_root, "core", "model", "model_d_continuous_onestep.R"))

ct_ref_file <- Sys.getenv("MODEL_D_CONTINUOUS_REFERENCE_RDS", unset="")
ct_onestep_tsv <- file.path(opt$out_dir, "continuous_time_r_onestep.tsv")
ct_onestep_rds <- file.path(opt$out_dir, "continuous_time_r_onestep.rds")

if (nzchar(ct_ref_file) && file.exists(ct_ref_file)) {
  ct_ref <- tryCatch(readRDS(ct_ref_file), error=function(e)e)
  ct_ans <- NULL
  if (inherits(ct_ref, "error")) {
    ct_ans <- ct_ref
  } else if (is.null(ct_ref$linear_time_fit) || is.null(ct_ref$linear_time_fit$Omega_p) ||
             is.null(ct_ref$linear_time_fit$Sigma_e) || is.null(ct_ref$null_fit) ||
             is.null(ct_ref$null_fit$sigma0_sq) || is.null(ct_ref$null_fit$Sigma_e)) {
    ct_ans <- simpleError("Stable continuous-time reference lacks linear/null covariance fits")
  } else if (!is.null(ct_ref$B) &&
             (!identical(dim(as.matrix(ct_ref$B)), dim(B)) ||
              max(abs(as.matrix(ct_ref$B)-B), na.rm=TRUE) > 1e-10)) {
    ct_ans <- simpleError("Stable continuous-time reference uses a different interval/liability design")
  } else {
    ct_ans <- tryCatch(
      model_d_continuous_onestep_r(
        suff=suff, B=B, base_fit=ct_ref$linear_time_fit, null_fit=ct_ref$null_fit,
        ctd_nll_fun=ctd_nll, preferred_method="Fisher"
      ),
      error=function(e)e
    )
  }

  if (inherits(ct_ans, "error")) {
    ct_row <- data.table(
      code=opt$code, modality=modality, estimator="continuous_one_step_unbounded_r_v1",
      r_point_estimate_ok=FALSE, r_se_ok=FALSE,
      r_base_psd=NA_real_, r_onestep=NA_real_, r_correction=NA_real_, r_se=NA_real_,
      r_CI_low=NA_real_, r_CI_high=NA_real_,
      z_r_equal_0=NA_real_, p_r_equal_0=NA_real_,
      z_r_equal_1=NA_real_, p_r_equal_1=NA_real_,
      estimate_outside_unit_interval=NA,
      source_reference_rds=ct_ref_file,
      failure_reason=conditionMessage(ct_ans)
    )
    ct_detail <- NULL
  } else {

    # ------------------------------------------------------------
    # Liability-scale half-window PDV geometry
    # ------------------------------------------------------------
    #
    # IMPORTANT:
    # Omega itself contains component/effect variances and is NOT a PDV
    # fraction.  Reconstruct interval-specific PDV exactly as in the
    # established continuous-PDV post-processing:
    #
    #   Vp_obs,k = mean_trace(K) * [B Omega B']_kk
    #   PDV_obs,k = Vp_obs,k / (Vp_obs,k + Ve_obs,k)
    #   PDV_liab,k = scale_k * PDV_obs,k
    #
    # Then average over the 0-5 and 5-10 windows using overlap weights.
    #
    # Finally partition the LATE PDV geometrically using the stable PSD
    # half-window correlation:
    #
    #   PDV_parallel,L = r_psd^2 * PDV_L
    #   PDV_perp,L     = (1-r_psd^2) * PDV_L
    #
    # Therefore:
    #
    #   x = PDV_parallel,L - PDV_E
    #   y = PDV_perp,L
    #
    # and EXACTLY:
    #
    #   x + y = PDV_L - PDV_E.
    #
    # The unrestricted one-step rP remains the inferential estimator.
    # r_psd is used only for this physical non-negative geometry.

    .Om <- as.matrix(ct_ref$linear_time_fit$Omega_p)
    .Se <- as.matrix(ct_ref$linear_time_fit$Sigma_e)

    .ktrace_mean <- sum(as.numeric(common$lambda)) / suff$n_eff
    .scale_vec <- as.numeric(scale_info$liability_variance_scale)

    .Sp_obs <- B %*% .Om %*% t(B)
    .Sp_obs <- (.Sp_obs + t(.Sp_obs)) / 2

    .Vp_obs <- .ktrace_mean * diag(.Sp_obs)
    .Ve_obs <- diag(.Se)
    .Vtot_obs <- .Vp_obs + .Ve_obs

    .pdv_ok <-
      is.finite(.Vp_obs) &
      is.finite(.Ve_obs) &
      is.finite(.Vtot_obs) &
      .Vtot_obs > 0 &
      is.finite(.scale_vec) &
      .scale_vec > 0

    .PDV_liab <- rep(NA_real_, length(.Vp_obs))
    .PDV_liab[.pdv_ok] <-
      .scale_vec[.pdv_ok] *
      .Vp_obs[.pdv_ok] / .Vtot_obs[.pdv_ok]

    .overlap <- function(a, b, s, e) {
      pmax(0, pmin(b, e) - pmax(a, s))
    }

    .wE <- .overlap(interval_start, interval_end, 0, 5) / 5
    .wL <- .overlap(interval_start, interval_end, 5, 10) / 5

    if (abs(sum(.wE) - 1) > 1e-10 ||
        abs(sum(.wL) - 1) > 1e-10) {
      stop("Continuous half-window PDV weights do not sum to one")
    }

    .DE <- if (all(is.finite(.PDV_liab[.wE > 0])))
      sum(.wE * .PDV_liab, na.rm=TRUE) else NA_real_

    .DL <- if (all(is.finite(.PDV_liab[.wL > 0])))
      sum(.wL * .PDV_liab, na.rm=TRUE) else NA_real_

    .rg <- as.numeric(ct_ans$r_base)

    if (is.finite(.DE) && is.finite(.DL) &&
        .DE >= 0 && .DL >= 0 && is.finite(.rg)) {

      # Stable reference is PSD; clamp only tiny numerical excursions.
      .rg_phys <- max(-1, min(1, .rg))

      .DalignL <- (.rg_phys^2) * .DL
      .DorthL  <- max(0, .DL - .DalignL)

      .Dalign_change <- .DalignL - .DE
      .Dtotal_change <- .DL - .DE

      ct_ans$geometry_ok <- TRUE

      ct_ans$PDV_early_psd <- .DE
      ct_ans$PDV_late_psd <- .DL

      # Covariance-like representation on the same PDV geometry.
      ct_ans$PDV_cov_early_late_psd <-
        .rg_phys * sqrt(.DE * .DL)

      ct_ans$PDV_aligned_late_psd <- .DalignL
      ct_ans$PDV_orthogonal_late_psd <- .DorthL

      ct_ans$PDV_aligned_change_psd <- .Dalign_change
      ct_ans$PDV_total_change_psd <- .Dtotal_change

      ct_ans$geometry_identity_error <-
        (.Dalign_change + .DorthL) - .Dtotal_change

    } else {

      ct_ans$geometry_ok <- FALSE
      ct_ans$PDV_early_psd <- NA_real_
      ct_ans$PDV_late_psd <- NA_real_
      ct_ans$PDV_cov_early_late_psd <- NA_real_
      ct_ans$PDV_aligned_late_psd <- NA_real_
      ct_ans$PDV_orthogonal_late_psd <- NA_real_
      ct_ans$PDV_aligned_change_psd <- NA_real_
      ct_ans$PDV_total_change_psd <- NA_real_
      ct_ans$geometry_identity_error <- NA_real_
    }

    ct_row <- as.data.table(model_d_continuous_onestep_summary(ct_ans))
    ct_row[, `:=`(code=opt$code, modality=modality, source_reference_rds=ct_ref_file)]
    ct_detail <- ct_ans
  }
  fwrite(ct_row, ct_onestep_tsv, sep="\t")
  if (!is.null(ct_detail)) saveRDS(ct_detail, ct_onestep_rds, compress=FALSE)
  message("Continuous one-step r: ", modality, " ", opt$code,
          "; ok=", ct_row$r_point_estimate_ok[1],
          "; base=", format(ct_row$r_base_psd[1],digits=5),
          "; one-step=", format(ct_row$r_onestep[1],digits=5),
          "; SE=", format(ct_row$r_se[1],digits=4),
          "; method=", if("information_method" %in% names(ct_row)) ct_row$information_method[1] else "NA")
} else {
  message("No stable continuous-time reference supplied for ", modality, " ", opt$code,
          "; one-step r skipped.")
}

# Dedicated step 66 computes only the one-step sidecar and exits here.
if (identical(Sys.getenv("CONTINUOUS_ONESTEP_ONLY", unset="0"), "1")) {
  quit(save="no", status=0)
}

base_model_file <- file.path(opt$out_dir, "continuous_time_modelD_model.rds")
base_result_file <- file.path(opt$out_dir, "continuous_time_modelD_interaction_test.tsv")
out_file <- file.path(opt$out_dir, "continuous_time_modelD_component_inference.tsv")

if (!file.exists(base_model_file) || !file.exists(base_result_file)) {
  message("No existing unrestricted continuous Model-D fit for ", modality, " ", opt$code,
          "; component inference skipped.")
  quit(save="no", status=0)
}

base_model <- tryCatch(readRDS(base_model_file), error=function(e) NULL)
base_result <- tryCatch(fread(base_result_file), error=function(e) data.table())
if (is.null(base_model) || !nrow(base_result) || is.null(base_model$linear_time_fit)) {
  message("Existing continuous Model-D result is incomplete for ", modality, " ", opt$code,
          "; component inference skipped.")
  quit(save="no", status=0)
}
if ("fit_ok" %in% names(base_result) && !isTRUE(as.logical(base_result$fit_ok[1]))) {
  message("Existing unrestricted continuous Model-D fit failed for ", modality, " ", opt$code,
          "; component inference skipped.")
  quit(save="no", status=0)
}

fit1 <- base_model$linear_time_fit
if (is.null(fit1$Omega) || !all(dim(as.matrix(fit1$Omega)) == c(2L,2L)) ||
    !is.finite(fit1$nll) || !isTRUE(fit1$fit_ok)) {
  message("Stored unrestricted fit is not usable for component inference: ", modality, " ", opt$code)
  quit(save="no", status=0)
}

# Guard against silently combining a stored fit with a different interval/time
# design.  The reconstructed B must match the B used by the original fit.
if (!is.null(base_model$B)) {
  Bb <- as.matrix(base_model$B)
  if (!identical(dim(Bb), dim(B)) || max(abs(Bb-B), na.rm=TRUE) > 1e-10) {
    stop("Current interval/liability design does not match the stored unrestricted Model-D fit. ",
         "Do not run component inference with a changed configuration.", call.=FALSE)
  }
}

message("Using stored unrestricted Model-D fit for ", modality, " ", opt$code,
        "; nll=", format(fit1$nll,digits=10))

# Reuse the already-computed constrained component tests when the sidecar comes
# from this exact unrestricted fit.  The current patch only needs to add the
# proper PDV reconstruction + observed-information SE, so there is no reason to
# repeat the two constrained optimizations after the user's completed step-65
# array.
existing_ci <- if(file.exists(out_file)) tryCatch(fread(out_file),error=function(e)data.table()) else data.table()
ci_val <- function(nm,default=NA_real_) if(nrow(existing_ci)==1L && nm%in%names(existing_ci)) existing_ci[[nm]][1] else default
same_unrestricted <- nrow(existing_ci)==1L && is.finite(as.numeric(ci_val("nll_unrestricted"))) &&
  abs(as.numeric(ci_val("nll_unrestricted"))-fit1$nll) <= max(1e-7,1e-10*abs(fit1$nll))

# (A) Symmetric change in the LIABILITY-SCALED PROTEIN COMPONENT MAGNITUDE.
# With t*=(year-5)/5, the average coefficient-scale component differs between
# the two halves by 2*sigma0T.  This is a useful geometric/component test, but
# it is NOT itself the manuscript PDV test because PDV additionally divides by
# the fitted observed total variance before applying the liability multiplier.
# The actual continuous-model PDV contrast and its Wald test are computed below.
if(same_unrestricted &&
   is.finite(as.numeric(ci_val("nll_equal_interval_pdv",ci_val("nll_equal_interval_component_magnitude")))) &&
   is.finite(as.numeric(ci_val("LRT_interval_pdv_change",ci_val("LRT_interval_pdv_change_legacy",ci_val("LRT_interval_component_magnitude_change")))))) {
  message("Reusing completed equal-component-magnitude constrained fit")
  fit_equal_pdv <- list(
    nll=as.numeric(ci_val("nll_equal_interval_pdv",ci_val("nll_equal_interval_component_magnitude"))),
    fit_ok=isTRUE(as.logical(ci_val("fit_ok_equal_interval_component_magnitude",ci_val("fit_ok_equal_interval_pdv",FALSE)))),
    convergence=as.integer(ci_val("convergence_equal_interval_pdv",NA_integer_)),
    optimizer_winner=as.character(ci_val("winner_equal_interval_pdv",NA_character_)),
    starts=data.table()
  )
  LRT_component_magnitude_change <- as.numeric(ci_val("LRT_interval_pdv_change",ci_val("LRT_interval_pdv_change_legacy",ci_val("LRT_interval_component_magnitude_change"))))
  p_component_magnitude_change <- as.numeric(ci_val("p_interval_pdv_change_chisq1",ci_val("p_interval_pdv_change_chisq1_legacy",ci_val("p_interval_component_magnitude_change_chisq1"))))
} else {
  message("Fitting post-hoc H0: equal interval-average protein-component magnitude...")
  fit_equal_pdv <- ctd_fit_equal_interval_pdv(suff,B,fit1,maxit=max(1800L,2L*opt$maxit))
  LRT_component_magnitude_change <- 2*(fit_equal_pdv$nll-fit1$nll)
  if (!is.finite(LRT_component_magnitude_change) || LRT_component_magnitude_change < -1e-5) {
    warning("Equal-component-magnitude constrained fit beat stored unrestricted fit; component-magnitude test set to NA")
    LRT_component_magnitude_change <- NA_real_; p_component_magnitude_change <- NA_real_
  } else {
    LRT_component_magnitude_change <- max(0,LRT_component_magnitude_change)
    p_component_magnitude_change <- pchisq(LRT_component_magnitude_change,df=1,lower.tail=FALSE)
  }
}

# (B) Directional remodeling.  H0 rank(Omega)=1: temporal effects are
# proportional to one common protein-effect axis.  Model D estimates Omega in
# the unrestricted symmetric parameter space, so away from the degenerate
# Omega=0 point this is a codimension-one restriction and Wilks chi-square(1)
# is the working asymptotic test.  Degenerate rank-one fits are explicitly
# flagged and assigned no p-value.
if(same_unrestricted &&
   is.finite(as.numeric(ci_val("nll_rank1_no_remodeling"))) &&
   is.finite(as.numeric(ci_val("LRT_directional_remodeling")))) {
  message("Reusing completed rank-one / no-remodeling constrained fit")
  fit_rank1 <- list(
    nll=as.numeric(ci_val("nll_rank1_no_remodeling")),
    fit_ok=isTRUE(as.logical(ci_val("fit_ok_rank1",FALSE))),
    convergence=as.integer(ci_val("convergence_rank1",NA_integer_)),
    optimizer_winner=as.character(ci_val("winner_rank1",NA_character_)),
    rank1_lambda=as.numeric(ci_val("rank1_lambda")),
    rank1_theta=as.numeric(ci_val("rank1_theta")),
    starts=data.table()
  )
  LRT_remodeling <- as.numeric(ci_val("LRT_directional_remodeling"))
  p_remodeling <- as.numeric(ci_val("p_directional_remodeling_chisq1"))
  rank1_degenerate <- isTRUE(as.logical(ci_val("rank1_degenerate",FALSE)))
} else {
  message("Fitting post-hoc H0: rank-one / no directional remodeling...")
  fit_rank1 <- ctd_fit_rank1(suff,B,fit1,maxit=max(2200L,3L*opt$maxit))
  LRT_remodeling <- 2*(fit_rank1$nll-fit1$nll)
  rank1_degenerate <- is.finite(fit_rank1$rank1_lambda) &&
    abs(fit_rank1$rank1_lambda) <= 1e-8*max(1,max(abs(fit1$Omega),na.rm=TRUE))
  if (!is.finite(LRT_remodeling) || LRT_remodeling < -1e-5) {
    warning("Rank-one constrained fit beat stored unrestricted fit; remodeling test set to NA")
    LRT_remodeling <- NA_real_; p_remodeling <- NA_real_
  } else if (rank1_degenerate) {
    LRT_remodeling <- max(0,LRT_remodeling); p_remodeling <- NA_real_
    warning("Rank-one null collapsed to lambda~0 (angle unidentified); remodeling p-value set to NA")
  } else {
    LRT_remodeling <- max(0,LRT_remodeling)
    p_remodeling <- pchisq(LRT_remodeling,df=1,lower.tail=FALSE)
  }
}

Omega <- as.matrix(fit1$Omega)
sigma0_sq <- Omega[1,1]
sigma0T <- Omega[1,2]
sigmaT_sq <- Omega[2,2]
vfun <- function(t) sigma0_sq + 2*t*sigma0T + t^2*sigmaT_sq
cfun <- function(a,b) sigma0_sq + (a+b)*sigma0T + a*b*sigmaT_sq

# ============================================================
# 12. Proper PDV reconstruction from the continuous Model-D fit
# ============================================================
# The continuous random-regression design B puts Omega on a common liability-
# coefficient scale, but Omega alone is NOT a variance fraction.  To recover
# the same PDV estimand used by the broad-window pipeline we must reproduce the
# standard post-processing exactly:
#
#   V_P,obs,k = mean-trace(K) * [B Omega B']_kk
#   PDV_obs,k = V_P,obs,k / (V_P,obs,k + V_E,obs,k)
#   PDV_liab,k = scale_k * PDV_obs,k.
#
# The five fitted 2-y interval PDVs are then averaged over 0-5 and 5-10 using
# their exact overlap lengths.  Thus the 4-6-y interval contributes one year to
# each five-year estimand.  This is the natural quadrature implied by the
# current 0,2,4,6,8,10 continuous-time grid; it requires NO refit.
# ============================================================
ktrace_mean <- sum(as.numeric(common$lambda)) / suff$n_eff
scale_vec <- as.numeric(scale_info$liability_variance_scale)

pdv_from_matrices <- function(Om, Se) {
  Om <- ctd_symm(Om); Se <- ctd_symm(Se)
  Sp_kernel_obs <- ctd_symm(B %*% Om %*% t(B))
  Vp_obs <- ktrace_mean * diag(Sp_kernel_obs)
  Ve_obs <- diag(Se)
  Vtot_obs <- Vp_obs + Ve_obs
  ok <- is.finite(Vp_obs) & is.finite(Ve_obs) & is.finite(Vtot_obs) & Vtot_obs > 0 &
    is.finite(scale_vec) & scale_vec > 0
  PDV_obs <- rep(NA_real_, length(Vp_obs))
  PDV_liab <- rep(NA_real_, length(Vp_obs))
  PDV_obs[ok] <- Vp_obs[ok] / Vtot_obs[ok]
  PDV_liab[ok] <- scale_vec[ok] * PDV_obs[ok]

  overlap <- function(a,b,s,e) pmax(0, pmin(b,e)-pmax(a,s))
  w_early <- overlap(interval_start,interval_end,0,5)/5
  w_late  <- overlap(interval_start,interval_end,5,10)/5
  if (abs(sum(w_early)-1)>1e-10 || abs(sum(w_late)-1)>1e-10)
    stop("Continuous PDV overlap weights do not sum to one")
  early <- if(all(is.finite(PDV_liab[w_early>0]))) sum(w_early*PDV_liab,na.rm=TRUE) else NA_real_
  late  <- if(all(is.finite(PDV_liab[w_late>0])))  sum(w_late*PDV_liab,na.rm=TRUE) else NA_real_
  list(
    Sp_kernel_obs=Sp_kernel_obs,Vp_obs=Vp_obs,Ve_obs=Ve_obs,Vtot_obs=Vtot_obs,
    PDV_obs=PDV_obs,PDV_liab=PDV_liab,w_early=w_early,w_late=w_late,
    PDVavg_0to5=early,PDVavg_5to10=late,
    delta_PDVavg_5to10_minus_0to5=late-early
  )
}

pdv_hat <- pdv_from_matrices(Omega, fit1$Sigma_e)
PDVavg_early <- pdv_hat$PDVavg_0to5
PDVavg_late <- pdv_hat$PDVavg_5to10
delta_PDVavg <- pdv_hat$delta_PDVavg_5to10_minus_0to5

# Observed-information delta-method SE for the ACTUAL PDV difference.  The
# original unrestricted REML fit is not rerun: we evaluate its likelihood
# Hessian at the stored optimum, invert it, and propagate uncertainty through
# the full PDV transformation (including Sigma_E and the liability scales).
Ktrait <- nrow(fit1$Sigma_e)
qres <- Ktrait*(Ktrait+1L)/2L
theta_hat <- c(
  Omega[1,1],Omega[1,2],Omega[2,2],
  ctd_pack_residual_exact(fit1$Sigma_e)
)

unpack_theta <- function(par) {
  Om <- matrix(c(par[1],par[2],par[2],par[3]),2,2,byrow=TRUE)
  Se <- unpack_covariance_K(par[3+seq_len(qres)],Ktrait)
  list(Omega=Om,Sigma_e=Se)
}
nll_theta <- function(par) {
  zz <- unpack_theta(par)
  v <- ctd_nll(suff,zz$Sigma_e,zz$Omega,B)
  if(is.finite(v)) v else 1e100
}
nll_at_theta_hat <- nll_theta(theta_hat)
if(!is.finite(nll_at_theta_hat) || abs(nll_at_theta_hat-fit1$nll)>max(1e-6,1e-9*abs(fit1$nll)))
  stop("Reconstructed unrestricted parameter vector does not reproduce stored NLL; PDV Wald inference aborted")
delta_pdv_theta <- function(par) {
  zz <- unpack_theta(par)
  pdv_from_matrices(zz$Omega,zz$Sigma_e)$delta_PDVavg_5to10_minus_0to5
}

num_gradient <- function(fun, par) {
  g <- rep(NA_real_,length(par))
  base_scale <- pmax(abs(par),1e-3)
  for(j in seq_along(par)) {
    got <- FALSE
    for(fr in c(1e-4,3e-5,1e-5,3e-6)) {
      h <- fr*base_scale[j]
      pp <- pm <- par; pp[j] <- pp[j]+h; pm[j] <- pm[j]-h
      fp <- tryCatch(fun(pp),error=function(e)NA_real_)
      fm <- tryCatch(fun(pm),error=function(e)NA_real_)
      if(is.finite(fp)&&is.finite(fm)) {g[j] <- (fp-fm)/(2*h);got<-TRUE;break}
    }
    if(!got) return(rep(NA_real_,length(par)))
  }
  g
}

pdv_hessian <- NULL
for(eps in c(1e-4,3e-5,1e-5,3e-6)) {
  ps <- pmax(abs(theta_hat),1e-3)
  hh <- tryCatch(optimHess(theta_hat,nll_theta,control=list(parscale=ps,ndeps=rep(eps,length(theta_hat)))),
                 error=function(e)NULL)
  if(!is.null(hh)&&all(is.finite(hh))) {pdv_hessian<-ctd_symm(hh);break}
}

pdv_wald_ok <- FALSE
pdv_hessian_min_eig <- pdv_hessian_max_eig <- pdv_hessian_condition <- NA_real_
SE_delta_PDVavg <- z_delta_PDVavg <- p_delta_PDVavg <- ci_lo_delta_PDVavg <- ci_hi_delta_PDVavg <- NA_real_
if(!is.null(pdv_hessian)&&is.finite(delta_PDVavg)) {
  eeH <- tryCatch(eigen(pdv_hessian,symmetric=TRUE),error=function(e)NULL)
  if(!is.null(eeH)&&all(is.finite(eeH$values))) {
    pdv_hessian_min_eig <- min(eeH$values)
    pdv_hessian_max_eig <- max(eeH$values)
    if(pdv_hessian_min_eig>0) pdv_hessian_condition <- pdv_hessian_max_eig/pdv_hessian_min_eig
    tolH <- max(1e-10,abs(pdv_hessian_max_eig)*1e-10)
    if(pdv_hessian_min_eig>tolH && is.finite(pdv_hessian_condition) && pdv_hessian_condition<1e12) {
      VC <- tryCatch(chol2inv(chol(pdv_hessian)),error=function(e)NULL)
      gg <- num_gradient(delta_pdv_theta,theta_hat)
      if(!is.null(VC)&&all(is.finite(VC))&&all(is.finite(gg))) {
        vv <- as.numeric(crossprod(gg,VC%*%gg))
        if(is.finite(vv)&&vv>0) {
          SE_delta_PDVavg <- sqrt(vv)
          z_delta_PDVavg <- delta_PDVavg/SE_delta_PDVavg
          p_delta_PDVavg <- 2*pnorm(-abs(z_delta_PDVavg))
          ci_lo_delta_PDVavg <- delta_PDVavg-qnorm(.975)*SE_delta_PDVavg
          ci_hi_delta_PDVavg <- delta_PDVavg+qnorm(.975)*SE_delta_PDVavg
          pdv_wald_ok <- TRUE
        }
      }
    }
  }
}

pdv_curve <- data.table(
  interval=interval_labels,start=interval_start,end=interval_end,midpoint=interval_mid,
  time_coordinate=time_coordinate,liability_variance_scale=scale_vec,
  kernel_mean_trace=ktrace_mean,
  V_protein_kernel_scale_observed=diag(pdv_hat$Sp_kernel_obs),
  V_protein_observed=pdv_hat$Vp_obs,V_residual_observed=pdv_hat$Ve_obs,
  V_total_observed=pdv_hat$Vtot_obs,PDV_observed=pdv_hat$PDV_obs,
  PDV_liability=pdv_hat$PDV_liab,weight_0to5=pdv_hat$w_early,weight_5to10=pdv_hat$w_late
)

# Coefficient-scale component summaries are retained as diagnostics only.
Vavg_early <- sigma0_sq - sigma0T + sigmaT_sq/3
Vavg_late  <- sigma0_sq + sigma0T + sigmaT_sq/3
delta_Vavg <- 2*sigma0T
V_effect_early <- vfun(-0.5)
V_effect_late <- vfun(0.5)
Cov_early_late <- cfun(-0.5,0.5)
r_implied <- if (V_effect_early>0 && V_effect_late>0)
  Cov_early_late/sqrt(V_effect_early*V_effect_late) else NA_real_

get1 <- function(nm, default=NA_real_) {
  if (nm %in% names(base_result)) base_result[[nm]][1] else default
}

result <- data.table(
  code=opt$code,
  modality=modality,
  source_unrestricted_model=normalizePath(base_model_file,mustWork=FALSE),
  unrestricted_result_mtime=as.character(file.info(base_result_file)$mtime),
  nll_unrestricted=fit1$nll,
  nll_equal_interval_component_magnitude=fit_equal_pdv$nll,
  LRT_interval_component_magnitude_change=LRT_component_magnitude_change,
  p_interval_component_magnitude_change_chisq1=p_component_magnitude_change,
  # Backward-compatible aliases for the OLD coefficient-magnitude test.
  nll_equal_interval_pdv=fit_equal_pdv$nll,
  LRT_interval_pdv_change_legacy=LRT_component_magnitude_change,
  p_interval_pdv_change_chisq1_legacy=p_component_magnitude_change,
  # Primary panel-a quantities: actual PDV fraction and its delta-method test.
  kernel_mean_trace=ktrace_mean,
  PDVavg_0to5_liability=PDVavg_early,
  PDVavg_5to10_liability=PDVavg_late,
  delta_PDVavg_5to10_minus_0to5=delta_PDVavg,
  SE_delta_PDVavg_wald=SE_delta_PDVavg,
  z_delta_PDVavg_wald=z_delta_PDVavg,
  p_interval_pdv_change_wald=p_delta_PDVavg,
  ci95_lo_delta_PDVavg_wald=ci_lo_delta_PDVavg,
  ci95_hi_delta_PDVavg_wald=ci_hi_delta_PDVavg,
  pdv_wald_ok=pdv_wald_ok,
  pdv_hessian_min_eig=pdv_hessian_min_eig,
  pdv_hessian_max_eig=pdv_hessian_max_eig,
  pdv_hessian_condition=pdv_hessian_condition,
  nll_reconstructed_for_hessian=nll_at_theta_hat,
  nll_reconstruction_error=nll_at_theta_hat-fit1$nll,
  nll_rank1_no_remodeling=fit_rank1$nll,
  LRT_directional_remodeling=LRT_remodeling,
  p_directional_remodeling_chisq1=p_remodeling,
  sigma0_sq_liability=sigma0_sq,
  sigma0T_liability=sigma0T,
  sigmaT_sq_liability=sigmaT_sq,
  Vavg_0to5_liability=Vavg_early,
  Vavg_5to10_liability=Vavg_late,
  delta_Vavg_5to10_minus_0to5=delta_Vavg,
  V_effect_early_0to5_liability=V_effect_early,
  V_effect_late_5to10_liability=V_effect_late,
  Cov_early_late_liability=Cov_early_late,
  r_implied_0to5_5to10=r_implied,
  p_component_x_time_existing=as.numeric(get1("p_component_x_time_chisq2")),
  fit_ok_equal_interval_component_magnitude=isTRUE(fit_equal_pdv$fit_ok),
  fit_ok_equal_interval_pdv=isTRUE(pdv_wald_ok),
  fit_ok_rank1=isTRUE(fit_rank1$fit_ok),
  rank1_lambda=fit_rank1$rank1_lambda,
  rank1_theta=fit_rank1$rank1_theta,
  rank1_degenerate=rank1_degenerate,
  convergence_equal_interval_pdv=fit_equal_pdv$convergence,
  convergence_rank1=fit_rank1$convergence,
  winner_equal_interval_pdv=fit_equal_pdv$optimizer_winner,
  winner_rank1=fit_rank1$optimizer_winner
)

fwrite(result,out_file,sep="\t")
fwrite(pdv_curve,file.path(opt$out_dir,"continuous_time_modelD_pdv_curve.tsv"),sep="\t")
if(nrow(fit_equal_pdv$starts))
  fwrite(fit_equal_pdv$starts,file.path(opt$out_dir,"continuous_time_modelD_component_equal_interval_pdv_starts.tsv"),sep="\t")
if(nrow(fit_rank1$starts))
  fwrite(fit_rank1$starts,file.path(opt$out_dir,"continuous_time_modelD_component_rank1_starts.tsv"),sep="\t")
saveRDS(list(
  code=opt$code,modality=modality,
  unrestricted_model_file=base_model_file,
  equal_interval_component_magnitude_fit=fit_equal_pdv,
  rank1_fit=fit_rank1,
  pdv_curve=pdv_curve,
  pdv_hessian_diagnostics=list(
    ok=pdv_wald_ok,min_eig=pdv_hessian_min_eig,max_eig=pdv_hessian_max_eig,condition=pdv_hessian_condition
  ),
  result=result
),file.path(opt$out_dir,"continuous_time_modelD_component_inference.rds"),compress=FALSE)

message("Post-hoc continuous component inference complete: ",modality," ",opt$code,
        "; PDV(0-5)=",format(PDVavg_early,digits=4),
        "; PDV(5-10)=",format(PDVavg_late,digits=4),
        "; PDV-change Wald P=",format(p_delta_PDVavg,digits=4),
        "; remodeling P=",format(p_remodeling,digits=4),
        "; unrestricted model was NOT refit or overwritten")
