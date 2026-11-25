#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ============================================================
# Sources of variation in PPC1-PPC10
# ============================================================
#
# For each PPC:
#
#   A. Individual-variable scan
#      Descriptive / interpretable associations.
#
#   B. Six-block leave-one-block-out decomposition
#
#      Blocks:
#
#        1. demographics_lifestyle
#        2. genetic_ancestry
#        3. sampling_context
#        4. blood_cells
#        5. serum_biomarkers
#        6. prevalent_disease
#
#      For each block b:
#
#        unique incremental R2_b =
#
#          R2(all six blocks)
#            -
#          R2(all blocks except b)
#
#      Thus every block is tested conditional on ALL OTHER
#      measured sources of variation.
#
# Prevalent disease:
#
#   direct 3-character ICD10 prefix with first occurrence
#   <= BASELINE_PROTEIN_DATE.
#
# ============================================================


# ============================================================
# 1. Files / settings -- fresh v15 annex inputs
# ============================================================

if (!nzchar(Sys.getenv("SLURM_JOB_ID")) ||
    !grepl("^compute-", unname(Sys.info()[["nodename"]]))) {
  stop("Submit this analysis through Slurm; do not run on a login node.")
}

args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=1L) stop("Usage: Rscript 01_ppc_covariate_architecture.R annex_config.R")
cfg_env <- new.env(parent=baseenv()); sys.source(normalizePath(args[1]),envir=cfg_env); cfg <- as.list(cfg_env)

PHENO_FILE <- file.path(cfg$INPUT_BUILD_ROOT,"02_natural_ppcs","PPC1_to_PPC20_scores.tsv.gz")
COVAR_FILE <- cfg$ANNEX_EXTENDED_COVARIATES
BLOCK_FILE <- cfg$ANNEX_EXTENDED_COVARIATE_BLOCKS
QC_FILE <- cfg$ANNEX_EXTENDED_COVARIATE_QC
FIRST_OCCURRENCE_FILE <- cfg$ANNEX_FIRST_OCCURRENCE_RDS
OUT <- file.path(cfg$ANNEX_PPC_ROOT,"ppc_covariate_architecture")
EXPECTED_N <- 43738L
N_PPCS <- 10L
MAX_MISSING <- 0.10
BLOCK_MAX_MISSING <- 0.20
MIN_DISEASE_PREVALENCE <- 0.01
ICD_PREFIX_LENGTH <- 3L

used_files <- c(PHENO_FILE,COVAR_FILE,BLOCK_FILE,QC_FILE,FIRST_OCCURRENCE_FILE)
if (!all(file.exists(used_files))) stop("Missing fresh/raw PPC covariate input: ",paste(used_files[!file.exists(used_files)],collapse=", "))

dir.create(OUT,recursive=TRUE); writeLines("Analysis not yet complete",file.path(OUT,"INCOMPLETE"))
fwrite(data.table(file=normalizePath(used_files),md5=unname(tools::md5sum(used_files))),file.path(OUT,"analysis_input_hashes.tsv"),sep="\t")
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1L])
if (!is.na(script_file) && file.exists(script_file)) file.copy(script_file,file.path(OUT,"analysis_script.R"))
capture.output(sessionInfo(),file=file.path(OUT,"sessionInfo.txt"))

# ============================================================
# 2. Helpers
# ============================================================

is_categorical_variable <- function(x) {

  if (
    is.character(x) ||
    is.factor(x)
  ) {
    return(TRUE)
  }

  n_unique <- uniqueN(
    x,
    na.rm = TRUE
  )

  n_unique <= 30
}


make_term <- function(
    dt,
    v
) {

  if (
    is_categorical_variable(
      dt[[v]]
    )
  ) {

    paste0(
      "factor(`",
      v,
      "`)"
    )

  } else {

    paste0(
      "scale(`",
      v,
      "`)"
    )
  }
}


make_formula <- function(
    response,
    variables,
    dt
) {

  if (!length(variables)) {
    return(
      as.formula(
        paste(
          response,
          "~ 1"
        )
      )
    )
  }

  terms <- vapply(
    variables,
    function(v) {
      make_term(
        dt,
        v
      )
    },
    character(1)
  )

  as.formula(
    paste(
      response,
      "~",
      paste(
        terms,
        collapse = " + "
      )
    )
  )
}


# ============================================================
# 3. Read PPC scores
# ============================================================

message("Reading corrected natural PPC1-PPC10 scores...")
pheno <- fread(PHENO_FILE)

# Current v15 natural-PPC export contains IID + PPC1...PPC20.
# Accept eid as a backwards-compatible participant-ID name.
if (!"IID" %in% names(pheno)) {
  if ("eid" %in% names(pheno)) {
    pheno[, IID := as.character(eid)]
  } else {
    stop("The PPC score file lacks a participant ID column (IID/eid).")
  }
}

pheno[, IID := as.character(IID)]

ppc_names <- paste0("PPC", seq_len(N_PPCS))

if (!all(ppc_names %in% names(pheno))) {
  stop(
    "The PPC score file lacks required PPC columns: ",
    paste(setdiff(ppc_names, names(pheno)), collapse = ", ")
  )
}

if (anyNA(pheno$IID) || anyDuplicated(pheno$IID) || nrow(pheno) != EXPECTED_N) {
  stop("PPC sample IDs/count do not match the prepared basis.")
}
ppc_dt <- pheno[, c("IID", ppc_names), with = FALSE]
setnames(ppc_dt, "IID", "eid")
if (any(!is.finite(as.matrix(ppc_dt[, ..ppc_names])))) {
  stop("Non-finite PPC scores.")
}
message("PPC sample N = ", nrow(ppc_dt))

# ============================================================
# 4. Read extended covariates / blocks / QC
# ============================================================

message(
  "Reading extended covariates..."
)

cov <- fread(
  COVAR_FILE
)

cov[
  ,
  eid :=
    as.character(eid)
]

if (anyNA(cov$eid) || anyDuplicated(cov$eid)) stop("Duplicate/missing covariate IDs.")

blocks <- fread(
  BLOCK_FILE
)

qc <- fread(
  QC_FILE
)

usable_variables <- qc[
  is.finite(
    missing_fraction
  ) &
    missing_fraction <=
      MAX_MISSING &
    n_unique > 1,
  variable
]

blocks <- blocks[
  variable %in%
    usable_variables
]


# ============================================================
# 5. Merge PPCs and covariates
# ============================================================

d <- merge(
  ppc_dt,
  cov,
  by = "eid",
  all.x = TRUE,
  sort = FALSE
)

message(
  "Merged PPC sample N = ",
  nrow(d)
)

if (
  !"BASELINE_PROTEIN_DATE" %in%
    names(d)
) {
  stop(
    "BASELINE_PROTEIN_DATE is required to define prevalent disease."
  )
}

d[
  ,
  BASELINE_PROTEIN_DATE :=
    as.IDate(
      BASELINE_PROTEIN_DATE
    )
]


# ============================================================
# 6. Build prevalent ICD10 disease matrix
# ============================================================
#
# Based on the same first-occurrence representation used by the
# temporal pipeline:
#
#   fo_date_<ICD>
#
# We collapse detailed codes to 3-character ICD prefixes.
#
# Example:
#
#   fo_date_E110
#   fo_date_E111
#   fo_date_E119
#
# become:
#
#   PREV_E11
#
# and:
#
#   PREV_E11 = 1
#
# if ANY matching first-occurrence date is
# <= BASELINE_PROTEIN_DATE.
#
# ============================================================

message(
  "Reading first-occurrence data..."
)

fo <- as.data.table(
  readRDS(
    FIRST_OCCURRENCE_FILE
  )
)

if (
  !"eid" %in%
    names(fo)
) {
  setnames(
    fo,
    1L,
    "eid"
  )
}

fo[
  ,
  eid :=
    as.character(eid)
]

if (anyNA(fo$eid) || anyDuplicated(fo$eid)) stop("Duplicate/missing first-occurrence IDs.")

fo_cols <- grep(
  "^fo_date_",
  names(fo),
  value = TRUE
)

if (!length(fo_cols)) {
  stop(
    "No fo_date_* columns found in first-occurrence RDS."
  )
}

fo_codes <- sub(
  "^fo_date_",
  "",
  fo_cols
)

# Remove punctuation if present and normalize case.
fo_codes_clean <- toupper(
  gsub(
    "[^A-Z0-9]",
    "",
    fo_codes
  )
)

icd_prefix <- substr(
  fo_codes_clean,
  1L,
  ICD_PREFIX_LENGTH
)

prefix_map <- data.table(
  column = fo_cols,
  code = fo_codes_clean,
  prefix = icd_prefix
)

# Require something that resembles a 3-character ICD10 code:
# one letter + two characters/numbers.
prefix_map <- prefix_map[
  grepl(
    "^[A-Z][0-9][0-9]$",
    prefix
  )
]

message(
  "Candidate ICD prefixes = ",
  uniqueN(
    prefix_map$prefix
  )
)


# ------------------------------------------------------------
# Align FO data to the PPC sample
# ------------------------------------------------------------

fo <- fo[
  d[
    ,
    .(
      eid,
      BASELINE_PROTEIN_DATE
    )
  ],
  on = "eid"
]

stopifnot(
  identical(
    fo$eid,
    d$eid
  )
)


# ------------------------------------------------------------
# Efficiently generate one binary prevalent variable per prefix
# ------------------------------------------------------------

message(
  "Constructing prevalent disease indicators..."
)

disease_list <- vector(
  "list",
  length(
    unique(
      prefix_map$prefix
    )
  )
)

prefixes <- sort(
  unique(
    prefix_map$prefix
  )
)

for (
  ii in seq_along(prefixes)
) {

  prefix <- prefixes[ii]

  if (
    ii %% 25L ==
      0L
  ) {
    message(
      "  ICD prefix ",
      ii,
      " / ",
      length(prefixes)
    )
  }

  # data.table does not use !! tidy evaluation; reset explicitly.
  cols <- prefix_map[
    prefix ==
      prefixes[ii],
    column
  ]

  M <- fo[
    ,
    ..cols
  ]

  # Convert all matching first-occurrence columns to numeric
  # IDate representation.
  #
  # Dates in the RDS are handled the same way as in the
  # temporal scripts: as.IDate().
  date_mat <- matrix(
    NA_real_,
    nrow = nrow(M),
    ncol = ncol(M)
  )

  for (
    jj in seq_along(cols)
  ) {

    date_mat[
      ,
      jj
    ] <- as.numeric(
      as.IDate(
        M[[jj]]
      )
    )
  }

  baseline_num <- as.numeric(
    fo$BASELINE_PROTEIN_DATE
  )

  prevalent <- rowSums(
    date_mat <=
      baseline_num,
    na.rm = TRUE
  ) > 0

  disease_list[[ii]] <- data.table(
    eid =
      fo$eid,

    value =
      as.integer(
        prevalent
      )
  )

  setnames(
    disease_list[[ii]],
    "value",
    paste0(
      "PREV_",
      prefix
    )
  )
}


# ------------------------------------------------------------
# Assemble prevalence table
# ------------------------------------------------------------

prev_dt <- data.table(
  eid = d$eid
)

for (
  ii in seq_along(
    disease_list
  )
) {

  v <- setdiff(
    names(
      disease_list[[ii]]
    ),
    "eid"
  )

  prev_dt[
    ,
    (v) :=
      disease_list[[ii]][[v]]
  ]
}


# ------------------------------------------------------------
# Filter to common prevalent diseases
# ------------------------------------------------------------

disease_cols_all <- setdiff(
  names(prev_dt),
  "eid"
)

prevalence_dt <- rbindlist(
  lapply(
    disease_cols_all,
    function(v) {

      data.table(
        variable = v,

        ICD =
          sub(
            "^PREV_",
            "",
            v
          ),

        prevalence =
          mean(
            prev_dt[[v]] == 1L,
            na.rm = TRUE
          ),

        n_prevalent =
          sum(
            prev_dt[[v]] == 1L,
            na.rm = TRUE
          ),

        n =
          sum(
            !is.na(
              prev_dt[[v]]
            )
          )
      )
    }
  )
)

prevalence_dt <- prevalence_dt[
  prevalence >=
    MIN_DISEASE_PREVALENCE
]

setorder(
  prevalence_dt,
  -prevalence
)

disease_covars <-
  prevalence_dt$variable

message(
  "Prevalent ICD prefixes with prevalence >= ",
  MIN_DISEASE_PREVALENCE,
  ": ",
  length(
    disease_covars
  )
)

print(
  prevalence_dt[
    1:min(
      .N,
      30
    )
  ]
)

fwrite(
  prevalence_dt,
  file.path(
    OUT,
    "prevalent_ICD10_prefixes_used.tsv"
  ),
  sep = "\t"
)


# ------------------------------------------------------------
# Keep selected diseases only and merge
# ------------------------------------------------------------

prev_use <- prev_dt[
  ,
  c(
    "eid",
    disease_covars
  ),
  with = FALSE
]

d <- merge(
  d,
  prev_use,
  by = "eid",
  all.x = TRUE,
  sort = FALSE
)

stopifnot(
  identical(
    d$eid,
    ppc_dt$eid
  )
)


# ============================================================
# 7. Define six analysis blocks
# ============================================================

demographic_covars <- intersect(
  c(
    "SEX",
    "AGE",
    "BMI",
    "SMOKING_STATUS",
    "ALCOHOL_DRINKER_STATUS"
  ),
  names(d)
)

genetic_pc_covars <- intersect(
  paste0(
    "GENETIC_PC",
    1:20
  ),
  names(d)
)

sampling_covars <- intersect(
  blocks[
    block ==
      "sampling_context",
    variable
  ],
  names(d)
)

blood_covars <- intersect(
  blocks[
    block ==
      "blood_cells",
    variable
  ],
  names(d)
)

serum_covars <- intersect(
  blocks[
    block ==
      "serum_biomarkers",
    variable
  ],
  names(d)
)


# ------------------------------------------------------------
# Drop redundant representations where desired
# ------------------------------------------------------------

sampling_covars <- setdiff(
  sampling_covars,
  c(
    "ASSESSMENT_MONTH_DERIVED",
    "BLOOD_DRAW_HOUR"
  )
)


analysis_blocks <- list(

  demographics_lifestyle =
    demographic_covars,

  genetic_ancestry =
    genetic_pc_covars,

  sampling_context =
    sampling_covars,

  blood_cells =
    blood_covars,

  serum_biomarkers =
    serum_covars,

  prevalent_disease =
    disease_covars
)


message(
  "\nVariables per block:"
)

print(
  data.table(
    block =
      names(
        analysis_blocks
      ),

    n_variables =
      lengths(
        analysis_blocks
      )
  )
)


# ============================================================
# 8. Join actual laboratory variables to the ORIGINAL natural-PPC cohort.
# Do not substitute the 31,082-person paper subset or a different core model.
raw <- fread(cfg$LAB_ASSESSMENT_FILE,select=c('eid','30901-0.0','30902-0.0'),colClasses='character')
stopifnot(!anyDuplicated(raw$eid));ii<-match(d$eid,raw$eid)
d[,LAB_PLATE:=sub('^0+','',raw[['30901-0.0']][ii])]
d[,LAB_WELL:=raw[['30902-0.0']][ii]]
batch<-fread(file.path(cfg$LAB_METADATA_ROOT,'olink_batch_number.dat'),colClasses='character');batch[,PlateID:=sub('^0+','',PlateID)]
d[,LAB_BATCH:=batch$Batch[match(d$LAB_PLATE,batch$PlateID)]]
dates<-fread(file.path(cfg$LAB_METADATA_ROOT,'olink_processing_start_date.dat'),colClasses='character');dates[,PlateID:=sub('^0+','',PlateID)]
lots<-fread(file.path(cfg$LAB_METADATA_ROOT,'olink_panel_lot_number.dat'),colClasses='character')
lab_variables<-c('LAB_PLATE','LAB_WELL','LAB_BATCH')
for(panel in sort(unique(dates$Panel))){
 dd<-dates[Panel==panel];nm<-paste0('LAB_PROCESSING_',make.names(panel))
 set(d,j=nm,value=as.numeric(as.IDate(dd$Processing_StartDate[match(d$LAB_PLATE,dd$PlateID)])));lab_variables<-c(lab_variables,nm)
 ll<-lots[Panel==panel];nm<-paste0('LAB_LOT_',make.names(panel))
 set(d,j=nm,value=ll$Panel_Lot_Nr[match(d$LAB_BATCH,ll$Batch)]);lab_variables<-c(lab_variables,nm)
}
ranges<-dates[,.(first=min(as.IDate(Processing_StartDate)),last=max(as.IDate(Processing_StartDate))),by=PlateID]
ii<-match(d$LAB_PLATE,ranges$PlateID)
d[,LAB_COLLECTION_TO_FIRST:=as.numeric(ranges$first[ii]-as.IDate(BASELINE_PROTEIN_DATE))/365.25]
d[,LAB_COLLECTION_TO_LAST:=as.numeric(ranges$last[ii]-as.IDate(BASELINE_PROTEIN_DATE))/365.25]
lab_variables<-c(lab_variables,'LAB_COLLECTION_TO_FIRST','LAB_COLLECTION_TO_LAST')
# Match the old variable eligibility rules. Record invariant lots explicitly.
lab_qc<-rbindlist(lapply(lab_variables,function(v)data.table(variable=v,missing_fraction=mean(is.na(d[[v]])),n_unique=uniqueN(d[[v]],na.rm=TRUE))))
fwrite(lab_qc,file.path(OUT,'laboratory_variable_QC.tsv'),sep='\t')
lab_variables<-lab_qc[missing_fraction<=MAX_MISSING & n_unique>1,variable]
analysis_blocks$laboratory_factors<-lab_variables
# Match the original block-specific missingness filter (20%) and constant check.
block_list<-lapply(analysis_blocks,function(vv)vv[vapply(vv,function(v)mean(is.na(d[[v]]))<=BLOCK_MAX_MISSING&&uniqueN(d[[v]],na.rm=TRUE)>1,logical(1))])
fwrite(rbindlist(lapply(names(block_list),function(b)data.table(block=b,variable=block_list[[b]]))),file.path(OUT,'block_variables_used.tsv'),sep='\t')
allvars<-unique(unlist(block_list,use.names=FALSE));keep<-complete.cases(d[,c(ppc_names,allvars),with=FALSE]);dd<-d[keep]
Y<-scale(as.matrix(dd[,..ppc_names]));sst<-colSums(scale(Y,center=TRUE,scale=FALSE)^2)
# A multi-response QR fit is algebraically the same OLS fit as ten lm calls.
# Full and all seven reduced fits use precisely the same complete-case rows.
fit_matrix<-function(vars,dat=dd,yy=Y){X<-model.matrix(make_formula(ppc_names[1],vars,dat),data=dat);q<-qr(X);list(rss=colSums(qr.resid(q,yy)^2),rank=q$rank)}
full<-fit_matrix(allvars);n<-nrow(dd);fullr2<-1-full$rss/sst
results<-rbindlist(lapply(names(block_list),function(b){
 reduced<-fit_matrix(setdiff(allvars,block_list[[b]]));df<-full$rank-reduced$rank
 delta<-pmax(0,reduced$rss-full$rss);F<-if(df>0)delta/df/(full$rss/(n-full$rank))else rep(NA_real_,10)
 data.table(PPC=ppc_names,block=b,n=n,n_block_variables=length(block_list[[b]]),block_variables=paste(block_list[[b]],collapse=';'),n_full_variables=length(allvars),full_r2=fullr2,full_adj_r2=1-(full$rss/(n-full$rank))/(sst/(n-1)),reduced_r2=1-reduced$rss/sst,reduced_adj_r2=1-(reduced$rss/(n-reduced$rank))/(sst/(n-1)),incremental_r2=delta/sst,partial_r2=delta/reduced$rss,F=F,p=if(df>0)pf(F,df,n-full$rank,lower.tail=FALSE)else NA_real_)
}))
results[,unique_r2:=incremental_r2]
fwrite(results,file.path(OUT,'PPC1_PPC10_leave_one_block_out_R2.tsv'),sep='\t')
fwrite(unique(results[,.(PPC,n,full_r2,full_adj_r2)]),file.path(OUT,'PPC1_PPC10_full_model_R2.tsv'),sep='\t')
# Independently replay the original SIX-block fit before accepting the new one.
# Adding laboratory variables can change the common sample, so replay on its
# original complete cases, rather than comparing two differently selected samples.
oldvars<-setdiff(allvars,lab_variables);oldkeep<-complete.cases(d[,c(ppc_names,oldvars),with=FALSE]);od<-d[oldkeep];oy<-scale(as.matrix(od[,..ppc_names]));of<-fit_matrix(oldvars,od,oy)
fwrite(data.table(PPC=ppc_names,n=nrow(od),replayed_full_r2=1-of$rss/colSums(oy^2)),file.path(OUT,'original_six_block_replay.tsv'),sep='\t')
# 9. Add each eligible laboratory VARIABLE to the original individual scan.
# As originally, adjust only for demographics/lifestyle and ancestry; numerical
# variables are linear and categorical variables enter as factors, not splines.
core<-c(demographic_covars,genetic_pc_covars)
scan<-rbindlist(lapply(lab_variables,function(v){
 needed<-unique(c(ppc_names,core,v));z<-d[complete.cases(d[,..needed])];yy<-scale(as.matrix(z[,..ppc_names]));f0<-fit_matrix(core,z,yy);f1<-fit_matrix(c(core,v),z,yy)
 df<-f1$rank-f0$rank;delta<-pmax(0,f0$rss-f1$rss);ff<-delta/df/(f1$rss/(nrow(z)-f1$rank))
 data.table(variable=v,PPC=ppc_names,categorical=is_categorical_variable(z[[v]]),n=nrow(z),beta_std=NA_real_,se_std=NA_real_,p=pf(ff,df,nrow(z)-f1$rank,lower.tail=FALSE),partial_r2=delta/f0$rss,block='laboratory_factors')
}))
fwrite(scan,file.path(OUT,'laboratory_individual_associations.tsv'),sep='\t')
# Independent lm replay checks the matrix implementation for one PPC and term.
v<-lab_variables[1];z<-d[complete.cases(d[,c('PPC1',core,v),with=FALSE])];f<-lm(make_formula('PPC1',c(core,v),z),data=z)
stopifnot(abs(sum(resid(f)^2)/sum((z$PPC1-mean(z$PPC1))^2)-fit_matrix(c(core,v),z,matrix(z$PPC1,ncol=1))$rss/sum((z$PPC1-mean(z$PPC1))^2))<1e-8)
fwrite(data.table(N_natural_PPC=nrow(d),N_joint=n,N_original_joint=nrow(od),n_laboratory_variables=length(lab_variables),n_full_terms=full$rank),file.path(OUT,'matched_analysis_coverage.tsv'),sep='\t')
file.remove(file.path(OUT,'INCOMPLETE'));writeLines('Completed same-framework block and individual laboratory analyses.',file.path(OUT,'COMPLETE'))
