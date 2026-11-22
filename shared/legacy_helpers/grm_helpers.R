read_grm_ids <- function(prefix) {
  x <- fread(paste0(prefix, ".grm.id"), header=FALSE)
  if (ncol(x) < 2L) stop("Malformed GRM ID file", call.=FALSE)
  ids <- as.character(x[[2]])
  if (anyDuplicated(ids)) stop("Duplicated IDs in SNP GRM", call.=FALSE)
  ids
}

# GCTA stores float32 lower-triangular entries row-by-row. Stream the source
# GRM and materialize only the exact paper-cohort subset.
read_gcta_grm_subset <- function(prefix, keep_ids) {
  all_ids <- read_grm_ids(prefix)
  source_pos <- match(as.character(keep_ids), all_ids)
  if (anyNA(source_pos))
    stop(sum(is.na(source_pos)), " paper participants are absent from SNP GRM", call.=FALSE)

  n_all <- length(all_ids)
  n_keep <- length(keep_ids)
  pos_to_out <- integer(n_all)
  pos_to_out[source_pos] <- seq_len(n_keep)
  selected_source_pos <- sort(source_pos)

  message("Streaming SNP GRM: source N=", n_all, "; retained N=", n_keep)
  K <- matrix(0, n_keep, n_keep)
  storage.mode(K) <- "double"

  con <- file(paste0(prefix, ".grm.bin"), "rb")
  on.exit(close(con), add=TRUE)

  for (i in seq_len(n_all)) {
    row_i <- readBin(con, what=numeric(), n=i, size=4L, endian="little")
    if (length(row_i) != i)
      stop("Unexpected end of GRM binary at source row ", i, call.=FALSE)

    oi <- pos_to_out[i]
    if (oi > 0L) {
      k <- findInterval(i, selected_source_pos)
      src_j <- selected_source_pos[seq_len(k)]
      oj <- pos_to_out[src_j]
      vals <- row_i[src_j]
      K[cbind(rep.int(oi, length(oj)), oj)] <- vals
      K[cbind(oj, rep.int(oi, length(oj)))] <- vals
    }

    if (i %% 5000L == 0L || i == n_all)
      message("  streamed row ", i, "/", n_all)
  }

  dimnames(K) <- list(as.character(keep_ids), as.character(keep_ids))
  K
}

# Apply M_C K M_C without ever constructing M_C.
residualize_kernel_inplace <- function(K, qrC, block_rows=512L) {
  Qc <- qr.Q(qrC, complete=FALSE)
  rankC <- qrC$rank
  if (rankC < ncol(Qc))
    Qc <- Qc[, seq_len(rankC), drop=FALSE]
  if (rankC == 0L)
    return(list(K=K, Qc=Qc))

  message("Projecting fixed effects; rank(C)=", rankC)
  KQ <- K %*% Qc
  QtKQ <- crossprod(Qc, KQ)
  n <- nrow(K)

  for (s in seq.int(1L, n, by=block_rows)) {
    ee <- min(n, s + block_rows - 1L)
    rr <- s:ee
    block <- K[rr, , drop=FALSE]
    block <- block - tcrossprod(KQ[rr, , drop=FALSE], Qc)
    block <- block - tcrossprod(Qc[rr, , drop=FALSE], KQ)
    block <- block + tcrossprod(Qc[rr, , drop=FALSE] %*% QtKQ, Qc)
    K[rr, ] <- block
    if (ee %% 5000L < block_rows || ee == n)
      message("  projected rows ", ee, "/", n)
  }
  list(K=K, Qc=Qc)
}

