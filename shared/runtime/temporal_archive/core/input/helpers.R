suppressPackageStartupMessages(library(data.table))

stopf <- function(...) stop(..., call.=FALSE)

need_file <- function(path) {
  if (length(path) != 1L || is.na(path) || !file.exists(path) || dir.exists(path))
    stopf("Missing input file: ", path)
  normalizePath(path, mustWork=TRUE)
}

read_input_config <- function(path) {
  e <- new.env(parent=baseenv())
  sys.source(need_file(path), envir=e)
  if (!exists("input_cfg", e, inherits=FALSE) || !is.list(e$input_cfg))
    stopf("input_config.R must define a list named input_cfg")
  e$input_cfg
}

check_compute_node <- function(cfg) {
  # Large O2 source-data reads should occur inside an interactive/batch compute job.
  source_path <- cfg$raw_olink %||% ""
  if (grepl("^/n/", source_path)) {
    host <- unname(Sys.info()[["nodename"]])
    if (!nzchar(Sys.getenv("SLURM_JOB_ID")) || !grepl("^compute-", host))
      stopf("Run data-bearing input construction on an O2 compute node.")
  }
  invisible(TRUE)
}

`%||%` <- function(x, y) if (is.null(x) || !length(x)) y else x

unique_nonmissing <- function(x, label) {
  x <- as.character(x)
  if (anyNA(x) || any(!nzchar(x)) || anyDuplicated(x))
    stopf(label, " contains missing or duplicated IDs")
  x
}

match_all <- function(target, source, label) {
  unique_nonmissing(target, "Target IDs")
  unique_nonmissing(source, label)
  j <- match(as.character(target), as.character(source))
  if (anyNA(j)) stopf(label, ": ", sum(is.na(j)), " requested IDs are missing")
  j
}

read_one_column_ids <- function(path, label="ID file") {
  x <- fread(need_file(path), header=FALSE, colClasses="character")
  if (ncol(x) < 1L) stopf(label, " has no columns")
  ids <- as.character(x[[1]])
  ids <- ids[!is.na(ids) & nzchar(ids)]
  unique_nonmissing(ids, label)
}

# Read participant IDs from either an Oxford/UKB .sample file or a PLINK2 .psam.
# For Oxford sample files, the second line is the conventional dummy 0/0 row;
# it is removed by excluding ID "0".
read_genotype_sample_ids <- function(path) {
  path <- need_file(path)
  x <- fread(path, colClasses="character")
  nm <- names(x)
  id_col <- if ("#IID" %in% nm) {
    "#IID"
  } else if ("IID" %in% nm) {
    "IID"
  } else if ("ID_2" %in% nm) {
    "ID_2"
  } else if (length(nm) >= 2L && identical(nm[1:2], c("ID_1","ID_2"))) {
    "ID_2"
  } else {
    nm[1]
  }
  ids <- as.character(x[[id_col]])
  ids <- ids[!is.na(ids) & nzchar(ids) & ids != "0"]
  unique_nonmissing(ids, paste0("Genotype sample IDs from ", basename(path)))
}

parse_idate_flexible <- function(x) {
  if (inherits(x, "IDate")) return(x)
  if (inherits(x, "Date")) return(as.IDate(x))

  z <- trimws(as.character(x))
  z[!nzchar(z)] <- NA_character_
  out <- as.IDate(rep(NA_character_, length(z)))

  # ISO date: YYYY-MM-DD
  ii <- !is.na(z) & grepl("^\\d{4}-\\d{1,2}-\\d{1,2}$", z)
  if (any(ii))
    out[ii] <- suppressWarnings(as.IDate(z[ii], format="%Y-%m-%d"))

  # UK/UKB date: DD/MM/YYYY
  ii <- !is.na(z) & grepl("^\\d{1,2}/\\d{1,2}/\\d{4}$", z)
  if (any(ii))
    out[ii] <- suppressWarnings(as.IDate(z[ii], format="%d/%m/%Y"))

  # YYYY/MM/DD
  ii <- !is.na(z) & grepl("^\\d{4}/\\d{1,2}/\\d{1,2}$", z)
  if (any(ii))
    out[ii] <- suppressWarnings(as.IDate(z[ii], format="%Y/%m/%d"))

  # DD-MM-YYYY
  ii <- !is.na(z) & grepl("^\\d{1,2}-\\d{1,2}-\\d{4}$", z)
  if (any(ii))
    out[ii] <- suppressWarnings(as.IDate(z[ii], format="%d-%m-%Y"))

  out
}

start_stage <- function(path) {
  if (dir.exists(path) || file.exists(path))
    stopf("Refusing to overwrite existing stage: ", path)
  dir.create(path, recursive=TRUE, showWarnings=FALSE)
  writeLines("Build incomplete", file.path(path, "INCOMPLETE"))
}

finish_stage <- function(path) {
  writeLines(as.character(Sys.time()), file.path(path, "COMPLETE"))
  unlink(file.path(path, "INCOMPLETE"))
}

require_stage <- function(path) {
  if (!file.exists(file.path(path, "COMPLETE")) || file.exists(file.path(path, "INCOMPLETE")))
    stopf("Required stage is incomplete: ", path)
}

hash_table <- function(paths) {
  paths <- unique(vapply(paths, need_file, character(1)))
  data.table(
    path=paths,
    bytes=file.info(paths)$size,
    md5=unname(tools::md5sum(paths))
  )
}

# Exact raw protein transformation audited against the historical matrix:
# observed NPX -> rank inverse-normalization -> post-INT mean imputation ->
# centering/unit sample SD.
rank_int_mean_impute_standardize <- function(x) {
  x <- as.numeric(x)
  ok <- is.finite(x)
  n <- sum(ok)
  if (n < 2L) stopf("Protein has fewer than two finite observations")
  z <- rep(NA_real_, length(x))
  r <- rank(x[ok], ties.method="average")
  z[ok] <- qnorm((r - 0.5) / n)
  z[!ok] <- mean(z[ok])
  s <- sd(z)
  if (!is.finite(s) || s <= 0) stopf("Protein has zero/non-finite transformed SD")
  (z - mean(z)) / s
}

# Exact natural PCA definition used in PPC_basis_exact_v5.
compute_natural_pca <- function(X, tolerance=1e-12) {
  G <- crossprod(X) / (nrow(X)-1)
  ee <- eigen(G, symmetric=TRUE)
  if (min(ee$values) < -tolerance * max(ee$values))
    stopf("Protein covariance has a materially negative eigenvalue")

  eig <- pmax(ee$values, 0)
  V <- ee$vectors

  # Deterministic sign convention: the largest-absolute loading is positive.
  anchors <- max.col(t(abs(V)), ties.method="first")
  signs <- sign(V[cbind(anchors, seq_len(ncol(V)))])
  signs[signs == 0] <- 1
  V <- sweep(V, 2L, signs, "*")

  rownames(V) <- colnames(X)
  colnames(V) <- paste0("PC", seq_len(ncol(V)))
  scores <- X %*% V
  rownames(scores) <- rownames(X)

  variance <- data.table(
    PPC=paste0("PPC", seq_along(eig)),
    eigenvalue=eig,
    variance_fraction=eig/sum(eig),
    variance_percent=100*eig/sum(eig)
  )
  variance[, cumulative_variance_fraction := cumsum(variance_fraction)]

  orthogonality_error <- max(abs(crossprod(V) - diag(ncol(V))))
  eigen_residual <- max(abs(G %*% V - sweep(V, 2L, eig, "*")))
  if (orthogonality_error > tolerance || eigen_residual > tolerance * max(eig))
    stopf("PCA eigensystem validation failed")

  list(
    scores=scores,
    loadings=V,
    sdev=sqrt(eig),
    variance=variance,
    rank=sum(eig > tolerance*max(eig)),
    sign_convention="largest-absolute loading positive",
    validation=list(
      max_loading_orthogonality_error=orthogonality_error,
      max_eigen_residual=eigen_residual
    )
  )
}

remove_leading_ppcs <- function(X, pca, k) {
  k <- as.integer(k)
  if (length(k)!=1L || is.na(k) || k<0L || k>ncol(X)) stopf("Invalid k")
  if (!identical(colnames(X), rownames(pca$loadings)))
    stopf("Protein order differs between X and PCA loadings")
  if (k==0L) return(X)
  X - pca$scores[, seq_len(k), drop=FALSE] %*%
      t(pca$loadings[, seq_len(k), drop=FALSE])
}
