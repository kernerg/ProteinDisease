suppressPackageStartupMessages(library(data.table))
z <- rbindlist(lapply(c('E11','N18','I10'),function(cd)
  fread(file.path('06_temporal/primary/interval_components',paste0(cd,'_00.tsv')))))
stopifnot(nrow(z)==3L,all(is.finite(z$early)),all(is.finite(z$late)),
          all(z$rP_status %in% c('passed','Unbounded interval PDV outside correction eligibility')),
          z[rP_status=='passed',all(is.finite(rP))],sum(z$rP_status=='passed')>=2L)
writeLines('Corrected temporal pilot passed; out-of-range PDV exclusions explicitly flagged',
           '06_temporal/primary/interval_components/PILOT_VALIDATED')
