suppressPackageStartupMessages(library(data.table))

read_master_codes <- function(path=MANUSCRIPT_CODE_LIST) {
  if (!file.exists(path)) stop("Missing manuscript code list: ",path)
  z <- trimws(readLines(path,warn=FALSE))
  unique(z[grepl("^[A-Z][0-9]{2}$",z)])
}

read_master_table <- function() {
  codes <- read_master_codes()
  out <- data.table(code=codes)

  # Descriptions are a frozen reference input when available.
  if (file.exists(ICD_DESCRIPTION_FILE)) {
    x <- fread(ICD_DESCRIPTION_FILE)
    code_col <- intersect(c("code","ICD10_code","ICD10"),names(x))[1]
    desc_col <- intersect(c("description","Description","phenotype","name"),names(x))[1]
    if (!is.na(code_col) && !is.na(desc_col)) {
      z <- unique(x[,.(code=as.character(get(code_col)),description=as.character(get(desc_col)))],by="code")
      out <- merge(out,z,by="code",all.x=TRUE,sort=FALSE)
    }
  }
  if (!"description" %in% names(out)) out[,description:=code]
  out[is.na(description)|!nzchar(description),description:=code]

  # Incident counts come from the same current disease-trait objects used by
  # the primary analyses, so no legacy disease table is required.
  out[,n_incident:=NA_real_]
  for (i in seq_len(nrow(out))) {
    f <- file.path(DISEASE_TRAIT_ROOT,paste0(out$code[i],".rds"))
    if (!file.exists(f)) next
    d <- tryCatch(readRDS(f),error=function(e)NULL)
    if (is.null(d) || is.null(d$C0) || is.null(d$C10)) next
    y <- as.numeric(d$C10)-as.numeric(d$C0)
    out$n_incident[i] <- sum(as.numeric(d$C0)==0 & y==1,na.rm=TRUE)
  }
  out
}

first_existing <- function(paths){hit<-paths[file.exists(paths)];if(length(hit))hit[1] else NA_character_}
valid_nonempty <- function(f){length(f)==1L&&!is.na(f)&&file.exists(f)&&is.finite(file.info(f)$size)&&file.info(f)$size>0}
weighted_mean_safe <- function(x,w){ok<-is.finite(x)&is.finite(w)&w>0;if(!any(ok))return(NA_real_);sum(x[ok]*w[ok])/sum(w[ok])}
safe_mean <- function(x){x<-x[is.finite(x)];if(length(x))mean(x)else NA_real_}
safe_median <- function(x){x<-x[is.finite(x)];if(length(x))median(x)else NA_real_}
safe_quantile <- function(x,p){x<-x[is.finite(x)];if(length(x))as.numeric(quantile(x,p,names=FALSE))else NA_real_}

incident_case_weighted_summary <- function(estimate,se,n_incident,conf_level=.95){
  ok<-is.finite(estimate)&is.finite(se)&se>=0&is.finite(n_incident)&n_incident>0
  if(!any(ok))return(list(n=0L,mean=NA_real_,se=NA_real_,lo=NA_real_,hi=NA_real_))
  estimate<-estimate[ok];se<-se[ok];a<-n_incident[ok]/sum(n_incident[ok]);mu<-sum(a*estimate);mu_se<-sqrt(sum(a^2*se^2));z<-qnorm(1-(1-conf_level)/2)
  list(n=length(estimate),mean=mu,se=mu_se,lo=mu-z*mu_se,hi=mu+z*mu_se)
}
incident_case_weighted_mean <- function(estimate,n_incident) weighted_mean_safe(estimate,n_incident)
incident_case_weighted_empirical_summary <- function(estimate,n_incident){
  ok<-is.finite(estimate)&is.finite(n_incident)&n_incident>0
  if(!any(ok))return(list(n=0L,mean=NA_real_,se=NA_real_,sd=NA_real_,n_eff=NA_real_))
  x<-estimate[ok];w<-n_incident[ok];a<-w/sum(w);mu<-sum(a*x);v<-sum(a*(x-mu)^2);ne<-1/sum(a^2);sdw<-sqrt(max(0,v));list(n=length(x),mean=mu,se=sdw/sqrt(ne),sd=sdw,n_eff=ne)
}
weighted_cor_safe <- function(x,y,w){ok<-is.finite(x)&is.finite(y)&is.finite(w)&w>0;if(sum(ok)<3)return(NA_real_);x<-x[ok];y<-y[ok];w<-w[ok]/sum(w[ok]);mx<-sum(w*x);my<-sum(w*y);vx<-sum(w*(x-mx)^2);vy<-sum(w*(y-my)^2);if(vx<=0||vy<=0)return(NA_real_);sum(w*(x-mx)*(y-my))/sqrt(vx*vy)}

require_columns <- function(x,cols,label="table"){miss<-setdiff(cols,names(x));if(length(miss))stop(label," is missing: ",paste(miss,collapse=", "),call.=FALSE);invisible(TRUE)}
safe_cor_test <- function(x,y,method="pearson"){ok<-is.finite(x)&is.finite(y);if(sum(ok)<3)return(list(r=NA_real_,p=NA_real_,n=sum(ok)));tt<-tryCatch(suppressWarnings(cor.test(x[ok],y[ok],method=method,exact=FALSE)),error=function(e)NULL);if(is.null(tt))return(list(r=NA_real_,p=NA_real_,n=sum(ok)));list(r=unname(tt$estimate),p=tt$p.value,n=sum(ok))}
format_p_compact <- function(p){if(!is.finite(p))return("NA");if(p<1e-4)return(format(p,scientific=TRUE,digits=2));formatC(p,format="f",digits=3)}
write_metric_full <- function(section,metric,value=NA_real_,se=NA_real_,p=NA_real_,n=NA_integer_,unit=NA_character_,source=NA_character_,note=NA_character_){data.table(section=as.character(section),metric=as.character(metric),value=as.numeric(value),se=as.numeric(se),p=as.numeric(p),n=as.integer(n),unit=as.character(unit),source=as.character(source),note=as.character(note))}

weighted_rms_deviation <- function(x,w=NULL,center=NULL){ok<-is.finite(x);if(!is.null(w))ok<-ok&is.finite(w)&w>0;if(!any(ok))return(NA_real_);x<-x[ok];if(is.null(w)){if(is.null(center)||!is.finite(center))center<-mean(x);return(sqrt(mean((x-center)^2)))};w<-w[ok];w<-w/sum(w);if(is.null(center)||!is.finite(center))center<-sum(w*x);sqrt(sum(w*(x-center)^2))}
weighted_rms <- function(x,w=NULL){ok<-is.finite(x);if(!is.null(w))ok<-ok&is.finite(w)&w>0;if(!any(ok))return(NA_real_);x<-x[ok];if(is.null(w))return(sqrt(mean(x^2)));w<-w[ok]/sum(w[ok]);sqrt(sum(w*x^2))}

# Backwards-compatible compact metric row used by the original
# manuscript figure scripts.
write_metric <- function(section, metric, value,
                         n = NA_integer_,
                         note = NA_character_) {
  data.table::data.table(
    section = as.character(section),
    metric = as.character(metric),
    value = as.numeric(value),
    n = as.integer(n),
    note = as.character(note)
  )
}

# Figure readers rebuild transformations in memory from canonical analysis inputs.
# Standalone collectors may still export review tables, but plots never consume them.
write_figure_collection <- function(...) {
  if (isTRUE(get0(".figure_read_only", inherits=TRUE, ifnotfound=FALSE)))
    return(invisible(NULL))
  data.table::fwrite(...)
}
load_current_figure_data <- function(collector, variables, inputs=list()) {
  env <- new.env(parent=globalenv())
  env$.figure_read_only <- TRUE
  if (length(inputs)) list2env(inputs,envir=env)
  script <- file.path(MANUSCRIPT_ROOT,"collect",collector)
  if (!file.exists(script)) stop("Missing canonical figure reader: ",script)
  message("Reading existing analysis sources through ",collector," (in memory)")
  sys.source(script,envir=env)
  setNames(lapply(variables,function(n) {
    if (!exists(n,envir=env,inherits=FALSE)) return(data.table::data.table())
    data.table::copy(get(n,envir=env,inherits=FALSE))
  }),variables)
}
