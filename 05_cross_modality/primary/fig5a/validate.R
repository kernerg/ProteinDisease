suppressPackageStartupMessages(library(data.table))
stopifnot(file.exists('05_cross_modality/primary/protein_snp_comparison/ENGINE_VALIDATED'))
for (code in c('E11','N18','I10')) {
  z <- fread(file.path('05_cross_modality/primary/protein_snp_comparison/results',paste0(code,'_00.tsv')))
  stopifnot(nrow(z)==1L,z$fit_ok,z$N==31082L,is.finite(z$incident),
            is.finite(z$prevalent),z$additional_fixed_rank>=1L)
}
writeLines('Expanded fixed-effect SNP pilot passed','05_cross_modality/primary/protein_snp_comparison/PILOT_VALIDATED')
