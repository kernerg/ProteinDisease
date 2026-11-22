source('design.R')
canonical_loader <- load_baseline_incident_C0_C10_data
load_baseline_incident_C0_C10_data <- function(cfg,code,load_proteome=TRUE){
  d <- canonical_loader(cfg,code,load_proteome=load_proteome)
  a <- readRDS(Sys.getenv("PD_ANALYSIS_BUNDLE"))
  m <- fread('selected_pooled_class_members.tsv',data.table=FALSE)
  stopifnot(identical(as.character(d$eid),as.character(a$eid)),identical(as.integer(d$fold),as.integer(a$fold)))
  stopifnot(isTRUE(all.equal(unname(d$Y_cumulative),
                            unname(a$Y[[code]][,c(1,3),drop=FALSE]),
                            check.attributes=FALSE)))
  d$C <- expanded_design(a,m,code)$C
  stopifnot(nrow(d$C)==length(d$eid),all(is.finite(d$C)),qr(d$C)$rank==ncol(d$C))
  d
}
