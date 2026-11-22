# Estimate the proteomic variance share of the frozen natural PPCs.
# The original PCA cohort can include participants outside the PDV cohort.
library(data.table)
source_root <- Sys.getenv("PD_SOURCE_ROOT")
stopifnot(nzchar(source_root))
pca <- readRDS(file.path(source_root, "intermediate/protein_space",
                         "02_natural_ppcs/PCA_normalized_unresidualized.rds"))
scores <- pca$scores
ids <- rownames(scores)
stopifnot(!is.null(ids), !anyDuplicated(ids), ncol(scores) >= 10L)
groups <- fread(file.path(source_root, "intermediate/pdv",
                         "bivariate_unbounded_lowrank_reml_group_jackknife",
                         "50groups_seed20261007/participant_groups.tsv"))
deletion <- groups$delete_group[match(ids, as.character(groups$eid))]
# Preserve the shared deletions where available. The original analysis
# assigned the remaining PCA participants to balanced groups with this seed.
set.seed(20261010)
missing <- which(is.na(deletion))
deletion[missing] <- sample(rep(1:50, length.out = length(missing)))
stopifnot(setequal(deletion, 1:50))
group_sum <- rowsum(scores, deletion)
group_squares <- rowsum(scores^2, deletion)
group_n <- tabulate(deletion, 50)
total_sum <- colSums(scores)
total_squares <- colSums(scores^2)
n <- nrow(scores)

# Subtract each deleted group's sufficient statistics. Recenter the retained
# scores while holding the PCA loadings fixed, as in the manuscript analysis.
replicates <- rbindlist(lapply(0:50, function(group) {
  retained_n <- n
  retained_sum <- total_sum
  retained_squares <- total_squares
  if (group > 0L) {
    retained_n <- n - group_n[group]
    retained_sum <- total_sum - group_sum[group, ]
    retained_squares <- total_squares - group_squares[group, ]
  }
  axis_ss <- retained_squares - retained_sum^2 / retained_n
  stopifnot(sum(axis_ss) > 0)
  fraction <- axis_ss[1:10] / sum(axis_ss)
  data.table(replicate = group,
             metric = c(paste0("PPC", 1:10), paste0("cumulative_PPC1_", 1:10)),
             fraction = c(fraction, cumsum(fraction)))
}))
summary <- replicates[, {
  deleted <- fraction[replicate > 0L]
  .(fraction = fraction[replicate == 0L],
    SE = sqrt(49 / 50 * sum((deleted - mean(deleted))^2)))
}, by = metric]
stopifnot(max(abs(summary$fraction[1:10] - pca$variance$variance_fraction[1:10])) < 1e-7)
out <- "02_pdv/primary/proteomic_axes"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
fwrite(replicates, file.path(out, "replicate_variance_fractions.tsv"), sep = "\t")
fwrite(summary, file.path(out, "variance_fraction_SE.tsv"), sep = "\t")
