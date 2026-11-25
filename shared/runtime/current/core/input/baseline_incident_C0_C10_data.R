# ============================================================
# Shared baseline/incident data loader for non-temporal paper analyses
# ============================================================
#
# Canonical disease representation:
#   cumulative input: (C0, C10)
#   incident target:  D0_10 = C10 - C0
#
# Used by prediction and localization so both analyses share exactly the same
# participants, ordinary fixed effects, disease traits, protein matrix and fold map.
# This file constructs data only; it contains no REML implementation.

load_baseline_incident_C0_C10_data <- function(cfg, code, load_proteome=TRUE) {
  if (!requireNamespace("data.table",quietly=TRUE)) stop("data.table is required")
  if (!grepl("^[A-Z][0-9][0-9]$",code)) stop("Invalid ICD-10 code: ",code)
  need <- function(n) if(is.null(cfg[[n]]))stop("config missing ",n) else cfg[[n]]
  input_root <- need("INPUT_BUILD_ROOT")
  disease_root <- need("DISEASE_TRAIT_ROOT")
  fold_file <- need("SHARED_FOLD_MAP")

  canonical_file <- file.path(input_root,"01_canonical_proteome","X_normalized_unresidualized.rds")
  paper_file <- file.path(input_root,"03_paper_cohort","paper_cohort_fixed_effects.rds")
  fixed_file <- file.path(input_root,"03_paper_cohort","fixed_effect_design.tsv.gz")
  geometry_file <- file.path(input_root,"04_analysis_geometry","geometry.rds")
  trait_file <- file.path(disease_root,paste0(code,".rds"))
  files <- c(canonical_file,paper_file,fixed_file,geometry_file,trait_file,fold_file)
  miss <- files[!file.exists(files)]
  if(length(miss))stop("Missing canonical baseline/incident input(s): ",paste(miss,collapse=", "))

  paper <- readRDS(paper_file)
  eid <- as.character(paper$eid)
  if(length(eid)!=paper$N || anyDuplicated(eid))stop("Malformed paper cohort")

  cc <- data.table::fread(fixed_file,colClasses=list(character="eid"))
  if(!"eid"%in%names(cc)||anyDuplicated(cc$eid))stop("Malformed fixed-effect design")
  jc <- match(eid,cc$eid); if(anyNA(jc))stop("Paper cohort missing from fixed-effect design")
  C <- as.matrix(cc[jc,setdiff(names(cc),"eid"),with=FALSE]); storage.mode(C)<-"double"
  if(qr(C)$rank!=paper$rankC)stop("Fixed-effect rank differs from paper cohort")

  d <- readRDS(trait_file)
  if(!all(c("eid","C0","C10")%in%names(d)))stop("Disease trait object lacks eid/C0/C10")
  jd <- match(eid,as.character(d$eid)); if(anyNA(jd))stop("Paper cohort IDs missing from disease traits")
  Y <- cbind(C0=as.numeric(d$C0[jd]),C10=as.numeric(d$C10[jd]))
  if(any(!is.finite(Y))||any(!Y%in%c(0,1))||any(Y[,"C0"]>Y[,"C10"]))stop("Invalid cumulative C0/C10 traits")
  D0_10 <- as.numeric(Y[,"C10"]-Y[,"C0"])
  if(any(!D0_10%in%c(0,1)))stop("C10-C0 is not binary")

  fm <- data.table::fread(fold_file,colClasses=list(character="eid",integer="fold"))
  if(!all(c("eid","fold")%in%names(fm))||anyDuplicated(fm$eid))stop("Malformed shared fold map")
  jf <- match(eid,fm$eid); if(anyNA(jf))stop("Paper cohort IDs missing from shared fold map")
  fold <- as.integer(fm$fold[jf])

  geom <- readRDS(geometry_file)
  if(is.null(geom$P)||is.null(geom$raw_trace_mean)||!is.finite(geom$raw_trace_mean)||geom$raw_trace_mean<=0)
    stop("Malformed canonical protein geometry")

  out <- list(
    code=code,eid=eid,Y_cumulative=Y,D0_10=D0_10,C=C,fold=fold,
    canonical_row_index=as.integer(paper$row_index),
    protein_names=NULL,X=NULL,P=as.integer(geom$P),
    full_kernel_denominator=as.numeric(geom$P)*as.numeric(geom$raw_trace_mean),
    raw_trace_mean=as.numeric(geom$raw_trace_mean),
    disease_trait_object=d,
    files=list(canonical_X=canonical_file,paper_cohort=paper_file,fixed_effect_design=fixed_file,
               analysis_geometry=geometry_file,disease_traits=trait_file,shared_fold_map=fold_file),
    representation="cumulative_C0_C10__fitted_interval_C0_and_C10minusC0"
  )
  if(load_proteome) {
    X0 <- readRDS(canonical_file)
    jx <- out$canonical_row_index
    if(length(jx)!=length(eid)||any(!is.finite(jx)))stop("Invalid canonical protein row index")
    if(is.null(rownames(X0))||!identical(as.character(rownames(X0)[jx]),eid))stop("Canonical proteome row order mismatch")
    X <- X0[jx,,drop=FALSE]
    if(ncol(X)!=out$P||any(!is.finite(X)))stop("Canonical proteome geometry mismatch")
    out$X <- X
    out$protein_names <- colnames(X)
  }
  out
}
