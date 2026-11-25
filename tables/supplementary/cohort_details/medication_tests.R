#!/usr/bin/env Rscript
# Rebuild cohort and covariate summaries from licensed prepared SourceData.
source(file.path(Sys.getenv("PD_EXPANDED_CODE_ROOT"), "shared/section_paths.R"))
pd_require_compute()
pd_work_directory("tables/supplementary/cohort_details/medication_review")
library(data.table)
a <- readRDS(pd_result_file("shared/intermediates/analysis_bundle.rds"))
m <- fread("pooled_class_members.tsv")
stopifnot(length(a$codes) == 125L, all(m$panel_indicator %in% colnames(a$M)), identical(rownames(a$M),
  as.character(a$eid)))
C <- cbind(a$C, AGE2 = (a$C[, "AGE"] - mean(a$C[, "AGE"]))^2)
m <- m[drug_class != "review_unclassified"]
z <- rbindlist(lapply(a$codes, function(cd) {
  v <- m[ICD10 == cd]
  if (!nrow(v))
    return(NULL)
  y <- a$Y[[cd]][, 3] - a$Y[[cd]][, 1]
  f <- glm.fit(C, y, family = binomial())
  stopifnot(f$converged)
  mu <- f$fitted.values
  wt <- sqrt(mu * (1 - mu))
  q <- qr(C * wt)
  rbindlist(lapply(unique(v$drug_class), function(k) {
    g <- v[drug_class == k]
    x <- rowSums(a$M[, unique(g$panel_indicator), drop = FALSE]) > 0
    n <- sum(x)
    cases <- sum(y[x])
    expected <- sum(mu[x])
    info <- sum(qr.resid(q, wt * x)^2)
    eligible <- n >= 20 && cases >= 5 && sum(y) - cases >= 5 && expected >= 5 && info > 0
    data.table(ICD10 = cd, drug_class = k, N = length(y), users = n, exposed_cases = cases,
      expected_exposed_cases = expected, status = if (eligible)
        "tested" else "insufficient_support", conditional_members = any(g$mapping_status == "conditional"),
      p = if (eligible)
        2 * pnorm(-abs(cases - expected)/sqrt(info)) else NA_real_)
  }))
}))
z[status == "tested", q_BY := p.adjust(p, method = "BY")]
z[, passes := !is.na(q_BY) & q_BY < 0.05]
fwrite(z, "pooled_associations.tsv", sep = "\t")
fwrite(merge(data.table(ICD10 = a$codes), z[, .(classes_tested = sum(status == "tested"), passing_classes = paste(drug_class[passes],
  collapse = "; ")), by = ICD10], by = "ICD10", all.x = TRUE), "pooled_disease_summary.tsv", sep = "\t")
print(z[, .N, by = .(status, passes)])
