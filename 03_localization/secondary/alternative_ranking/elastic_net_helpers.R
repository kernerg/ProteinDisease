# Elastic-net helpers preserved from the original localization analysis.
# The REML-derived L2 penalty is fixed; inner cross-validation selects alpha.

glmnet_lambda_fixed_l2 <- function(ridge_unscaled, n, alpha) {
  if (!is.finite(alpha) || alpha < 0 || alpha >= 1) stop("alpha must lie in [0,1).", call. = FALSE)
  if (!is.finite(ridge_unscaled) || ridge_unscaled <= 0) stop("ridge_unscaled must be positive.", call. = FALSE)
  ridge_unscaled / (as.numeric(n) * (1 - alpha))
}

fit_enet_fixed_l2 <- function(X, y, alpha, ridge_unscaled, thresh, maxit) {
  X <- as.matrix(X)
  y <- as.numeric(y)
  if (nrow(X) != length(y)) stop("X/y size mismatch in elastic-net fit.", call. = FALSE)
  if (ncol(X) < 1L) stop("Elastic-net fit requires at least one predictor column.", call. = FALSE)

  n <- nrow(X)
  lam <- glmnet_lambda_fixed_l2(ridge_unscaled, n, alpha)

  # glmnet refuses a one-column x matrix.  For singleton protein clusters,
  # solve the identical one-dimensional elastic-net objective analytically:
  #   (1/(2N)) ||y - x b||^2
  #   + lambda * [ (1-alpha)/2 * b^2 + alpha * |b| ].
  # Because lambda*(1-alpha) = ridge_unscaled/N by construction, this uses
  # exactly the same REML-fixed L2 penalty and global alpha as multi-protein
  # cluster fits; it is only a different numerical solver.
  if (ncol(X) == 1L) {
    x <- as.numeric(X[, 1L])
    z <- sum(x * y) / n
    s <- sum(x * x) / n
    lambda_ridge <- ridge_unscaled / n
    lambda_l1 <- lambda_ridge * alpha / (1 - alpha)
    beta <- sign(z) * max(abs(z) - lambda_l1, 0) / (s + lambda_ridge)
    return(list(beta = beta, lambda_glmnet = lam, fit = NULL))
  }

  if (!requireNamespace("glmnet", quietly = TRUE)) {
    stop("global_enet/cluster_enet require the R package 'glmnet'.", call. = FALSE)
  }
  fit <- glmnet::glmnet(
    x = X,
    y = y,
    family = "gaussian",
    alpha = alpha,
    lambda = lam,
    intercept = FALSE,
    standardize = FALSE,
    thresh = thresh,
    maxit = maxit
  )
  cf <- as.matrix(stats::coef(fit, s = lam))
  beta <- as.numeric(cf[-1L, 1L])
  if (length(beta) != ncol(X)) stop("Unexpected glmnet coefficient length.", call. = FALSE)
  list(beta = beta, lambda_glmnet = lam, fit = fit)
}

make_inner_folds <- function(n, k, seed) {
  if (k >= n) stop("Number of inner folds must be smaller than training N.", call. = FALSE)
  set.seed(seed)
  ord <- sample.int(n, n, replace = FALSE)
  id <- integer(n)
  id[ord] <- rep(seq_len(k), length.out = n)
  id
}

residualize_train_validation <- function(Xtr, ytr, Ctr, Xva, yva, Cva) {
  q <- qr(Ctr)
  if (q$rank != ncol(Ctr)) {
    stop("Inner-training fixed-effect design is rank deficient.", call. = FALSE)
  }
  bx <- qr.coef(q, Xtr)
  by <- as.numeric(qr.coef(q, ytr))
  if (anyNA(bx) || anyNA(by)) stop("Failed to estimate inner-training fixed effects.", call. = FALSE)
  list(
    Xtr = Xtr - Ctr %*% bx,
    ytr = as.numeric(ytr - Ctr %*% by),
    Xva = Xva - Cva %*% bx,
    yva = as.numeric(yva - Cva %*% by)
  )
}

