#!/usr/bin/env Rscript
# Join estimates of the same full interval from the two expanded-design fits.
library(data.table)
args <- commandArgs(TRUE)
if (length(args) != 3L) stop("Supply the bivariate summary, trivariate summary and output TSV.")
bivariate <- fread(args[1], select = c("code", "PDV"))
trivariate <- fread(args[2], select = c("code", "full_interval_PDV"))
stopifnot(nrow(bivariate) == 125L, !anyDuplicated(bivariate$code),
          !anyDuplicated(trivariate$code), setequal(bivariate$code, trivariate$code))
matched <- merge(bivariate, trivariate, by = "code")
setnames(matched, c("PDV", "full_interval_PDV"), c("pdv_bivariate", "pdv_trivariate"))
stopifnot(all(is.finite(matched$pdv_bivariate)), all(is.finite(matched$pdv_trivariate)))
fwrite(matched, args[3], sep = "\t")
