# Prediction evaluation helpers shared by primary and secondary prediction workflows.
# No model fitting is implemented here.

compute_partial_r2 <- function(y, score, C) {
  y <- as.numeric(y); score <- as.numeric(score); C <- as.matrix(C)
  ok <- is.finite(y) & is.finite(score) & complete.cases(C)
  y <- y[ok]; score <- score[ok]; C <- C[ok,,drop=FALSE]
  if (length(y) < 20L || length(unique(y)) < 2L) {
    return(list(r=NA_real_, r2=NA_real_, n=length(y),
                n_cases=sum(y==1), n_controls=sum(y==0)))
  }
  qrC <- base::qr(C)
  yr <- base::qr.resid(qrC, y)
  sr <- base::qr.resid(qrC, score)
  r <- if (stats::sd(yr)>0 && stats::sd(sr)>0) stats::cor(yr,sr) else NA_real_
  list(r=r, r2=if (is.finite(r)) r^2 else NA_real_, n=length(y),
       n_cases=sum(y==1), n_controls=sum(y==0))
}
