# ============================================================
# Canonical low-rank REML input construction
# ============================================================
# Modality-agnostic helpers.  X can be proteins, metabolites, genetic scores or
# any participant x feature matrix.  The ordinary fixed-effect projection is
# supplied explicitly through qrC so the statistical engine never knows the
# covariate names.

canonical_build_lowrank_geometry <- function(
    X,
    qrC,
    eigen_tolerance = 1e-12,
    normalize_feature_count = TRUE,
    unit_mean_reml_trace = TRUE
) {
  X <- as.matrix(X)
  if (!is.numeric(X) || any(!is.finite(X)))
    stop("X must be a finite numeric participant x feature matrix")
  N <- nrow(X); P <- ncol(X)
  if (N < 2L || P < 1L) stop("X has invalid dimensions")

  rankC <- as.integer(qrC$rank)
  n_eff <- N - rankC
  if (n_eff <= 0L) stop("Fixed-effect rank leaves no REML degrees of freedom")

  F <- base::qr.resid(qrC, X)
  if (normalize_feature_count) F <- F / sqrt(P)

  raw_trace_mean <- sum(F^2) / n_eff
  if (!is.finite(raw_trace_mean) || raw_trace_mean <= 0)
    stop("Projected modality matrix has non-positive REML-space trace")
  if (unit_mean_reml_trace) F <- F / sqrt(raw_trace_mean)

  ee <- eigen(crossprod(F), symmetric=TRUE)
  keep <- ee$values > max(ee$values) * eigen_tolerance
  discarded_fraction <- sum(pmax(ee$values[!keep], 0)) / sum(pmax(ee$values, 0))
  if (discarded_fraction > 1e-9)
    stop("Non-negligible fraction of modality spectrum discarded: ", discarded_fraction)

  lambda <- ee$values[keep]
  V <- ee$vectors[,keep,drop=FALSE]
  U <- F %*% sweep(V, 2L, sqrt(lambda), "/")

  if (max(abs(crossprod(U)-diag(length(lambda)))) > 1e-5)
    stop("Canonical spectral participant basis is not orthonormal")

  list(
    U=U,
    lambda=lambda,
    n_eff=n_eff,
    n_perp=n_eff-length(lambda),
    N=N,
    P=P,
    rankC=rankC,
    raw_trace_mean=raw_trace_mean,
    discarded_spectrum_fraction=discarded_fraction,
    projected_feature_matrix=F,
    definition=paste(
      "Canonical covariate-projected low-rank geometry;",
      if (normalize_feature_count) "feature-count normalized;" else "not feature-count normalized;",
      if (unit_mean_reml_trace) "unit mean REML-space kernel trace." else "raw REML-space kernel trace."
    )
  )
}

canonical_build_multivariate_sufficient_statistics <- function(Y, qrC, spectral_U) {
  Y <- as.matrix(Y)
  U <- as.matrix(spectral_U)
  if (nrow(Y) != nrow(U)) stop("Y and spectral_U participant counts differ")
  if (any(!is.finite(Y))) stop("Y contains non-finite values")

  Yres <- base::qr.resid(qrC, Y)
  Z <- crossprod(U, Yres)
  Yperp <- crossprod(Yres) - crossprod(Z)
  Yperp <- (Yperp + t(Yperp)) / 2

  list(Yres=Yres, Z=Z, Yperp=Yperp)
}

canonical_make_fullkernel_reml_input <- function(
    Y,
    qrC,
    geometry,
    metadata=list()
) {
  ss <- canonical_build_multivariate_sufficient_statistics(Y, qrC, geometry$U)
  m <- ncol(as.matrix(Y))
  if (is.null(colnames(Y))) colnames(Y) <- paste0("trait",seq_len(m))
  colnames(ss$Z) <- colnames(Y)
  dimnames(ss$Yperp) <- list(colnames(Y),colnames(Y))

  list(
    Z=ss$Z,
    Yperp=ss$Yperp,
    lambda=as.numeric(geometry$lambda),
    n_perp=as.integer(geometry$n_perp),
    A_removed=matrix(numeric(0),length(geometry$lambda),0L),
    Q_fixed=matrix(numeric(0),length(geometry$lambda),0L),
    metadata=metadata
  )
}
