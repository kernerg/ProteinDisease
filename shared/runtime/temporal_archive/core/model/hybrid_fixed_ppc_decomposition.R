# ============================================================
# Hybrid fixed-PPC + random-remainder decomposition helpers
# ============================================================
#
# The production hybrid model fits the first J frozen natural PPC directions
# as fixed effects and all remaining protein directions through one random
# remainder kernel.  The low-rank REML engine uses an orthonormal basis Q for
# the fixed PPC span.  This helper maps the fitted contrast coefficients and
# their covariance back to the ORIGINAL natural-PPC columns A and decomposes
# the bias-corrected fixed-score variance across those axes.
#
# If G = A'A / n_eff and b are the natural-PPC contrast coefficients, then
#
#   V_fixed,raw   = b' G b
#   noise         = tr(G Var(bhat))
#   V_fixed,corr  = V_fixed,raw - noise.
#
# Individual additive contributions use the exact Euler allocation
#
#   raw_j   = b_j (G b)_j
#   noise_j = [G Var(bhat)]_jj
#   corr_j  = raw_j - noise_j,
#
# which sums exactly to the total bias-corrected fixed contribution even when
# covariate projection makes the frozen natural PPC columns quasi-orthogonal.
# No finite-sample contribution is clipped.

hybrid_fixed_ppc_decomposition <- function(fit, A, contrast, n_eff,
                                           qr_tolerance=sqrt(.Machine$double.eps)) {
  A <- as.matrix(A)
  contrast <- as.numeric(contrast)
  J <- ncol(A)
  if (J < 1L) stop("A must contain at least one fixed PPC column")
  if (nrow(A) != fit$spectral_rank) stop("A row count must equal fit spectral rank")
  if (fit$fixed_rank != J) stop("fit$fixed_rank does not match ncol(A)")
  if (length(contrast) != fit$n_traits) stop("contrast length mismatch")
  if (!is.finite(n_eff) || n_eff <= 0) stop("Invalid n_eff")

  qq <- qr(A, tol=qr_tolerance)
  if (qq$rank != J) stop("Natural PPC fixed span is rank deficient")
  Q <- qr.Q(qq, complete=FALSE)
  R <- qr.R(qq)[seq_len(J), seq_len(J), drop=FALSE]
  pivot <- as.integer(qq$pivot[seq_len(J)])

  # Contrast coefficients in the orthonormal Q basis used by the REML fit.
  Bq <- matrix(fit$beta, nrow=fit$n_traits, ncol=J)
  gamma <- as.numeric(contrast %*% Bq)
  L <- kronecker(diag(J), matrix(contrast, nrow=1L))
  Vgamma <- L %*% fit$vcov_beta %*% t(L)

  # A[,pivot] = Q R.  Therefore A b = Q gamma implies
  # b[pivot] = R^{-1} gamma.
  Rinv <- backsolve(R, diag(J))
  b_pivot <- as.numeric(Rinv %*% gamma)
  Vb_pivot <- Rinv %*% Vgamma %*% t(Rinv)

  b <- numeric(J)
  b[pivot] <- b_pivot
  Vb <- matrix(0, J, J)
  Vb[pivot, pivot] <- Vb_pivot

  G <- crossprod(A) / n_eff
  Gb <- as.numeric(G %*% b)
  GV <- G %*% Vb

  raw_axis <- b * Gb
  noise_axis <- diag(GV)
  corrected_axis <- raw_axis - noise_axis

  raw_total <- as.numeric(crossprod(b, G %*% b))
  noise_total <- sum(diag(GV))
  corrected_total <- raw_total - noise_total

  # Literal variance of the score using only PPC1:k, conditional on the full
  # J-PPC hybrid fit.  This is provided as a QC/alternative cumulative view.
  partial <- lapply(seq_len(J), function(k) {
    ix <- seq_len(k)
    Gk <- G[ix,ix,drop=FALSE]
    Vk <- Vb[ix,ix,drop=FALSE]
    bk <- b[ix]
    raw <- as.numeric(crossprod(bk, Gk %*% bk))
    noise <- sum(diag(Gk %*% Vk))
    c(raw=raw, noise=noise, corrected=raw-noise)
  })
  partial <- do.call(rbind, partial)

  list(
    Q=Q,
    R=R,
    pivot=pivot,
    natural_beta=b,
    natural_vcov=Vb,
    natural_covariance=G,
    raw_axis=raw_axis,
    noise_axis=noise_axis,
    corrected_axis=corrected_axis,
    additive_cumulative_raw=cumsum(raw_axis),
    additive_cumulative_noise=cumsum(noise_axis),
    additive_cumulative_corrected=cumsum(corrected_axis),
    partial_score_raw=partial[,"raw"],
    partial_score_noise=partial[,"noise"],
    partial_score_corrected=partial[,"corrected"],
    raw_total=raw_total,
    noise_total=noise_total,
    corrected_total=corrected_total,
    allocation_error=sum(corrected_axis)-corrected_total
  )
}
