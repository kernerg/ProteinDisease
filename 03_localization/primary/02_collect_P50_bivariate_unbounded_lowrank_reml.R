#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table));a<-commandArgs(TRUE);if(length(a)!=1L)stop("Usage: Rscript ... config.R")
e<-new.env(parent=baseenv());sys.source(normalizePath(a[1]),e);cfg<-as.list(e)
root<-cfg$LOCALIZATION_BIVARIATE_UNBOUNDED_PRIMARY_ROOT;dirs<-list.dirs(root,recursive=FALSE,full.names=TRUE);ans<-list()
for(d in dirs){f<-file.path(d,"localization_summary.tsv");if(file.exists(f))ans[[basename(d)]]<-fread(f)}
if(!length(ans))stop("No canonical localization results found")
out <- rbindlist(ans, fill=TRUE)

# Preserve the discrete threshold crossing produced by the disease-level
# localization fit. Manuscript-facing localization uses the continuous
# crossing of the fitted isotonic trajectory instead.
out[, P50_grid := suppressWarnings(as.numeric(P50))]

interp_crossing <- function(K, y, q) {
  ok <- is.finite(K) & is.finite(y)
  K <- as.numeric(K[ok])
  y <- as.numeric(y[ok])

  if (!length(K)) return(NA_real_)

  oo <- order(K)
  K <- K[oo]
  y <- y[oo]

  if (anyDuplicated(K)) {
    z <- data.table(K=K, y=y)[, .(y=y[.N]), by=K]
    K <- z$K
    y <- z$y
  }

  jj <- which(y >= q)[1]
  if (!length(jj) || is.na(jj)) return(NA_real_)
  if (jj == 1L) return(K[1L])

  k0 <- K[jj-1L]
  k1 <- K[jj]
  y0 <- y[jj-1L]
  y1 <- y[jj]

  if (!all(is.finite(c(k0,k1,y0,y1)))) return(NA_real_)
  if (y1 <= y0) return(k1)

  k0 + (q-y0) * (k1-k0) / (y1-y0)
}

interpolate_one <- function(code_value) {
  f <- file.path(root, code_value, "localization_curve.tsv")
  if (!file.exists(f)) {
    return(data.table(
      code=code_value,
      P25_interp=NA_real_,
      P50_interp=NA_real_,
      P75_interp=NA_real_,
      P90_interp=NA_real_
    ))
  }

  z <- fread(f, showProgress=FALSE)

  if (!all(c("K","isotonic_ratio") %in% names(z))) {
    return(data.table(
      code=code_value,
      P25_interp=NA_real_,
      P50_interp=NA_real_,
      P75_interp=NA_real_,
      P90_interp=NA_real_
    ))
  }

  data.table(
    code=code_value,
    P25_interp=interp_crossing(z$K, z$isotonic_ratio, 0.25),
    P50_interp=interp_crossing(z$K, z$isotonic_ratio, 0.50),
    P75_interp=interp_crossing(z$K, z$isotonic_ratio, 0.75),
    P90_interp=interp_crossing(z$K, z$isotonic_ratio, 0.90)
  )
}

interp <- rbindlist(
  lapply(as.character(out$code), interpolate_one),
  fill=TRUE
)

out <- merge(
  out,
  interp,
  by="code",
  all.x=TRUE,
  sort=FALSE
)

out[, P50_definition :=
  "P50_interp: linear interpolation of fitted isotonic localization curve; P50_grid/P50 retain discrete K-grid crossing"
]

if (any(!is.finite(out$P50_interp))) {
  warning(
    "Continuous P50 unavailable for ",
    sum(!is.finite(out$P50_interp)),
    " collected diseases."
  )
}

od <- file.path(root, "workflow", "collection")
dir.create(od, recursive=TRUE, showWarnings=FALSE)

fwrite(
  out,
  file.path(od, "localization_bivariate_unbounded_P50.tsv"),
  sep="\t"
)

message(
  "Collected localization: ", nrow(out),
  " diseases; continuous P50 available for ",
  sum(is.finite(out$P50_interp)),
  "."
)
