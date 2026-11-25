# An explicit earlier-design branch, isolated from current primary outputs.
source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'),'shared/design.R'))
primary_design_function <- expanded_design
expanded_design <- function(a, members, code, fit_rows=seq_along(a$eid), original=TRUE) {
  primary_design_function(a, members, code, fit_rows=fit_rows, original=TRUE)
}
