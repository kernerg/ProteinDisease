suppressPackageStartupMessages(library(data.table))

annex_stop <- function(...) stop(...,call.=FALSE)
annex_need <- function(path,label=path) {
  if (length(path)!=1L || is.na(path) || !nzchar(path) || !file.exists(path))
    annex_stop('Missing ',label,': ',path)
  normalizePath(path,mustWork=TRUE)
}
annex_compute_node <- function() {
  host <- unname(Sys.info()[['nodename']])
  if (!nzchar(Sys.getenv('SLURM_JOB_ID')) || !grepl('^compute-',host))
    annex_stop('Run data-bearing annex analyses inside an O2 Slurm compute job.')
}
annex_codes <- function(cfg) {
  z <- fread(annex_need(cfg$DISEASE_LIST,'disease list'),header=FALSE,colClasses='character')[[1]]
  z <- z[grepl('^[A-Z][0-9][0-9]$',z)]
  if (length(z)!=cfg$EXPECTED_DISEASES || anyDuplicated(z)) annex_stop('Unexpected annex disease manifest')
  z
}
weighted_mean_safe <- function(x,w) {
  ok <- is.finite(x)&is.finite(w)&w>0
  if (!any(ok)) return(NA_real_)
  sum(x[ok]*w[ok])/sum(w[ok])
}
safe_cor_test <- function(x,y) {
  ok <- is.finite(x)&is.finite(y)
  if (sum(ok)<3L || sd(x[ok])==0 || sd(y[ok])==0) return(list(r=NA_real_,p=NA_real_,n=sum(ok)))
  z <- suppressWarnings(cor.test(x[ok],y[ok],method='pearson'))
  list(r=unname(z$estimate),p=z$p.value,n=sum(ok))
}
read_hsq_key <- function(path,key,column=2L) {
  if (!file.exists(path)) return(NA_real_)
  fields <- strsplit(trimws(readLines(path,warn=FALSE)),'[[:space:]]+')
  rows <- Filter(function(x) length(x)>=column && identical(x[1],key),fields)
  if (length(rows)!=1L) return(NA_real_)
  suppressWarnings(as.numeric(rows[[1]][column]))
}
write_status <- function(path,analysis,status,note='',source=NA_character_) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  fwrite(data.table(analysis=analysis,status=status,note=note,source=source,timestamp=as.character(Sys.time())),path,sep='\t')
}
load_cfg <- function(config_file) {
  e <- new.env(parent=baseenv()); sys.source(normalizePath(config_file),envir=e); as.list(e)
}
make_covariate_design <- function(dt,vars) {
  miss <- setdiff(vars,names(dt)); if (length(miss)) annex_stop('Missing covariates: ',paste(miss,collapse=', '))
  terms <- vapply(vars,function(v) {
    if (v %in% c('SEX','SMOKING_STATUS','ALCOHOL_DRINKER_STATUS') || is.character(dt[[v]]) || is.factor(dt[[v]])) paste0('factor(`',v,'`)') else paste0('`',v,'`')
  },character(1))
  f <- as.formula(paste('~',paste(terms,collapse=' + ')))
  C <- model.matrix(f,data=dt)
  if (any(!is.finite(C))) annex_stop('Non-finite fixed-effect design')
  C
}
finite_inverse <- function(H,tol=1e-8) {
  H <- (H+t(H))/2
  ee <- eigen(H,symmetric=TRUE)
  cutoff <- max(abs(ee$values))*tol
  if (!is.finite(cutoff) || cutoff<=0) return(NULL)
  keep <- ee$values>cutoff
  if (!all(keep)) return(NULL)
  ee$vectors %*% diag(1/ee$values,nrow=length(ee$values)) %*% t(ee$vectors)
}
numeric_gradient <- function(fun,x,rel_step=1e-5) {
  g <- numeric(length(x))
  for (j in seq_along(x)) {
    h <- rel_step*max(1,abs(x[j])); xp<-xm<-x; xp[j]<-xp[j]+h; xm[j]<-xm[j]-h
    fp<-fun(xp); fm<-fun(xm); g[j]<-(fp-fm)/(2*h)
  }
  g
}


# Write a GCTA-compatible GRM from a standardized feature matrix.  This is used
# for fresh protein, Nightingale and disease-history kernels.  Only the lower
# triangle is written, matching GCTA's binary GRM format.
write_gcta_grm <- function(X, ids, prefix, block_rows=192L, feature_count=ncol(X)) {
  if (!is.matrix(X) || !is.numeric(X)) annex_stop('GRM feature object must be a numeric matrix')
  if (nrow(X) != length(ids) || ncol(X) < 1L) annex_stop('GRM dimensions/IDs do not match')
  if (any(!is.finite(X))) annex_stop('GRM feature matrix contains non-finite values')
  if (anyDuplicated(ids) || anyNA(ids)) annex_stop('GRM IDs are invalid')
  dir.create(dirname(prefix), recursive=TRUE, showWarnings=FALSE)
  targets <- paste0(prefix,c('.grm.bin','.grm.N.bin','.grm.id'))
  if (any(file.exists(targets))) annex_stop('Refusing to overwrite GRM: ',prefix)
  fwrite(data.table(FID=ids,IID=ids),targets[3],sep='\t',col.names=FALSE)
  conK <- file(targets[1],'wb'); conN <- file(targets[2],'wb')
  on.exit({try(close(conK),silent=TRUE);try(close(conN),silent=TRUE)},add=TRUE)
  N <- nrow(X); P <- ncol(X); B <- as.integer(block_rows)
  nbuf <- rep(as.numeric(feature_count),1000000L)
  for (s in seq.int(1L,N,by=B)) {
    ee <- min(N,s+B-1L); idx <- s:ee
    K <- tcrossprod(X[idx,,drop=FALSE],X[seq_len(ee),,drop=FALSE])/P
    for (ii in seq_along(idx)) {
      i <- idx[ii]
      writeBin(as.numeric(K[ii,seq_len(i)]),conK,size=4,endian='little')
      left <- i
      while (left>0L) { q <- min(left,length(nbuf)); writeBin(nbuf[seq_len(q)],conN,size=4,endian='little'); left <- left-q }
    }
    message('  GRM rows ',s,'-',ee,' / ',N)
  }
  close(conK); close(conN); on.exit(NULL,add=FALSE)
  invisible(prefix)
}

weighted_summary <- function(x,w) {
  ok <- is.finite(x)&is.finite(w)&w>0
  if (!any(ok)) return(list(mean=NA_real_,se=NA_real_,n=0L,neff=NA_real_))
  x <- x[ok]; w <- w[ok]
  mu <- sum(w*x)/sum(w); neff <- sum(w)^2/sum(w^2)
  vv <- sum(w*(x-mu)^2)/sum(w)
  list(mean=mu,se=if(neff>1)sqrt(vv/neff) else NA_real_,n=length(x),neff=neff)
}

save_vector_plot <- function(p, stem, width, height) {
  dir.create(dirname(stem),recursive=TRUE,showWarnings=FALSE)
  ggplot2::ggsave(paste0(stem,'.pdf'),p,width=width,height=height,device='pdf')
  if (requireNamespace('svglite',quietly=TRUE)) {
    ggplot2::ggsave(paste0(stem,'.svg'),p,width=width,height=height,device=svglite::svglite)
  }
}
