#!/usr/bin/env Rscript
# Rebuild cohort and covariate summaries from licensed prepared SourceData.
source(file.path(Sys.getenv("PD_EXPANDED_CODE_ROOT"), "shared/section_paths.R"))
pd_require_compute()
pd_work_directory("tables/supplementary/cohort_details/medication_review")
library(data.table)
a <- readRDS(pd_result_file("shared/intermediates/analysis_bundle.rds"))
d <- fread(pd_source_file("raw/ukb/lifestyle/telomere_source.tsv"), colClasses = list(character = "eid"))
stopifnot(!anyDuplicated(d$eid), length(a$codes) == 125L)
v <- as.numeric(d$lTL[match(as.character(a$eid), d$eid)])
ok <- is.finite(v)
C <- a$C[ok, , drop = FALSE]
stopifnot("AGE" %in% colnames(C), sum(ok) > 0)
C <- cbind(C, AGE2 = (C[, "AGE"] - mean(C[, "AGE"]))^2)
terms <- c(setdiff(colnames(C), "(Intercept)"), "LTL")
# Canonical categorical dummy columns are tested as a block by prefix.
blocks <- split(terms, sub("^(SEX|SMOK[^0-9]*|ALCOHOL[^0-9]*).*", "\\1", terms))
D <- cbind(C, LTL = v[ok])
test <- function(code) {
  y <- a$Y[[code]][ok, 3] - a$Y[[code]][ok, 1]
  full <- lm.fit(D, y)
  do.call(rbind, lapply(names(blocks), function(term) {
    reduced <- lm.fit(D[, !colnames(D) %in% blocks[[term]], drop = FALSE], y)
    df <- full$rank - reduced$rank
    ss <- sum(full$residuals^2)
    p <- if (df > 0 && ss > 0)
      pf(max(0, sum(reduced$residuals^2) - ss)/df/(ss/full$df.residual), df, full$df.residual,
        lower.tail = FALSE) else NA_real_
    data.table(code, term, N = length(y), incident = sum(y), p)
  }))
}
z <- rbindlist(lapply(a$codes, test))
s <- z[is.finite(p), .(diseases = .N, min_p = min(p), leading_disease = code[which.min(p)], global_p = min(1,
  .N * min(p))), by = term]
s[, q := p.adjust(global_p, method = "BY")]
fwrite(z, "nonmedication_disease_tests.tsv", sep = "\t")
fwrite(s, "nonmedication_global_screen.tsv", sep = "\t")
fwrite(data.table(eid = as.character(a$eid), LTL = v), "telomere_aligned.tsv", sep = "\t")
print(s[term == "LTL"])
print(colnames(D))
