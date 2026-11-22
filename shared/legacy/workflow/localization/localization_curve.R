# ============================================================
# Localization curve post-processing
# ============================================================
#
# Generic, phenotype-independent utilities used after the five-fold
# localization REML fits.
#
# The implementation is copied from the attached Protein_localization pipeline:
#   * raw fold ratios are NOT truncated;
#   * ratios at each K are summarized across folds;
#   * the latent localization curve is fit by weighted increasing PAVA,
#     using inverse-SE^2 weights;
#   * structural anchors force L(0)=0 and L(P)=1;
#   * P25/P50/P75/P90 are the first tested K at which the fitted curve
#     reaches the requested fraction;
#   * bootstrap uncertainty resamples the five outer folds and recomputes
#     both the held-out full-proteome calibration denominator and the
#     isotonic curve.  REML is not rerun inside the bootstrap.

weighted_pava_increasing <- function(y, w) {
  stopifnot(length(y) == length(w))
  n <- length(y)
  if (!n) return(numeric())

  blocks <- lapply(seq_len(n), function(i) {
    list(start=i, end=i, weight=w[i], mean=y[i])
  })

  i <- 1L
  while (i < length(blocks)) {
    if (blocks[[i]]$mean <= blocks[[i+1L]]$mean) {
      i <- i + 1L
    } else {
      b1 <- blocks[[i]]
      b2 <- blocks[[i+1L]]
      ww <- b1$weight + b2$weight
      mm <- (b1$weight*b1$mean + b2$weight*b2$mean) / ww
      blocks[[i]] <- list(start=b1$start, end=b2$end, weight=ww, mean=mm)
      blocks[[i+1L]] <- NULL
      if (i > 1L) i <- i - 1L
    }
  }

  fit <- numeric(n)
  for (b in blocks) fit[b$start:b$end] <- b$mean
  fit
}

make_weighted_localization_curve <- function(fold_results, P) {
  stopifnot(requireNamespace("data.table", quietly=TRUE))
  DT <- data.table::as.data.table(fold_results)

  needed <- c("K", "localization_ratio_calibrated")
  miss <- setdiff(needed, names(DT))
  if (length(miss)) stop("fold_results missing: ", paste(miss, collapse=", "))

  S <- DT[
    is.finite(localization_ratio_calibrated),
    .(
      n_folds=.N,
      mean_ratio=mean(localization_ratio_calibrated),
      sd_ratio=if (.N > 1L) stats::sd(localization_ratio_calibrated) else NA_real_
    ),
    by=K
  ]
  S[, se_ratio := sd_ratio / sqrt(n_folds)]

  positive_se <- S$se_ratio[is.finite(S$se_ratio) & S$se_ratio > 0]
  fallback_se <- if (length(positive_se)) stats::median(positive_se) else 1
  S[, weight := 1 / pmax(
    data.table::fifelse(is.finite(se_ratio) & se_ratio > 0, se_ratio, fallback_se),
    1e-6
  )^2]

  anchors <- data.table::data.table(
    K=c(0L, as.integer(P)),
    n_folds=NA_integer_,
    mean_ratio=c(0,1),
    sd_ratio=0,
    se_ratio=0,
    weight=1e12
  )

  W <- data.table::rbindlist(
    list(S[K > 0 & K < P], anchors),
    fill=TRUE
  )
  data.table::setorder(W, K)

  W[, isotonic_ratio := weighted_pava_increasing(mean_ratio, weight)]
  W[, isotonic_ratio := pmin(1, pmax(0, isotonic_ratio))]
  W[]
}

P_at_threshold <- function(curve, threshold) {
  DT <- data.table::as.data.table(curve)
  x <- DT[K > 0 & is.finite(isotonic_ratio)]
  hit <- which(x$isotonic_ratio >= threshold)
  if (!length(hit)) return(NA_integer_)
  as.integer(x$K[min(hit)])
}

bootstrap_localization_thresholds <- function(
  fold_results, P, B=1000L, seed=20260817L
) {
  if (B <= 0L) return(NULL)
  DT <- data.table::as.data.table(fold_results)
  needed <- c("fold","K","Vp_topK_obs","Vp_full_heldout_obs")
  miss <- setdiff(needed,names(DT))
  if (length(miss)) stop("fold_results missing: ",paste(miss,collapse=", "))

  folds <- sort(unique(DT$fold))
  set.seed(seed)
  ans <- vector("list",B)

  for (b in seq_len(B)) {
    draw <- sample(folds, length(folds), replace=TRUE)
    z <- data.table::rbindlist(lapply(seq_along(draw), function(i) {
      q <- data.table::copy(DT[fold == draw[i]])
      q[, fold_boot := i]
      q
    }))

    cal <- unique(z[,.(fold_boot,Vp_full_heldout_obs)])[
      is.finite(Vp_full_heldout_obs),
      mean(Vp_full_heldout_obs)
    ]
    z[, localization_ratio_calibrated := Vp_topK_obs / cal]
    z[, fold := fold_boot]

    curve <- make_weighted_localization_curve(z,P)
    ans[[b]] <- data.table::data.table(
      bootstrap=b,
      calibration_denominator=cal,
      P25=P_at_threshold(curve,.25),
      P50=P_at_threshold(curve,.50),
      P75=P_at_threshold(curve,.75),
      P90=P_at_threshold(curve,.90)
    )
  }
  data.table::rbindlist(ans)
}
