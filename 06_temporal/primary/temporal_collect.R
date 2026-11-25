library(data.table)
library(ggplot2)
library(patchwork)
root <- "06_temporal/primary/interval_components"
codes <- readLines("fold_jobs/codes.txt")
need <- CJ(code = codes, replicate = 0:50)
need[, path := file.path(root, sprintf("%s_%02d.tsv", code, replicate))]
fwrite(need[!file.exists(path)], file.path(root, "missing.tsv"), sep = "\t")
stopifnot(all(file.exists(need$path)))
z <- rbindlist(lapply(need$path, fread))
stopifnot(nrow(z) == nrow(need), !anyDuplicated(z[, .(code, replicate)]), all(is.finite(z$early)),
  all(is.finite(z$late)))
setorder(z, code, replicate)
if ("full_interval_PDV" %in% names(z)) {
  full_interval <- z[replicate == 0L, .(code, full_interval_PDV)]
  if (all(is.finite(full_interval$full_interval_PDV))) {
    fwrite(full_interval, file.path(root, "full_interval_summary.tsv"), sep = "\t")
  }
}
z[, delta := late - early]
jk <- function(v) sqrt(49/50 * sum((v - mean(v))^2))
s <- z[, .(early = early[1], early_se = jk(early[-1]), late = late[1], late_se = jk(late[-1]), delta = delta[1],
  delta_se = jk(delta[-1]), rP = rP[1], rP_se = if (all(is.finite(rP))) jk(rP[-1]) else NA_real_,
  rP_status = rP_status[1], valid_rP_deletions = sum(is.finite(rP[-1])), n_incident = n_incident[1]),
  by = code]
s[, q_interval_difference := p.adjust(2 * pnorm(-abs(delta/delta_se)), method = "BH")]
s[, q_rP_gt_zero := p.adjust(pnorm(rP/rP_se, lower.tail = FALSE), method = "BH")]
s[, q_rP_eq_one := p.adjust(2 * pnorm(-abs((rP - 1)/rP_se)), method = "BH")]
fwrite(s, file.path(root, "disease_summary.tsv"), sep = "\t")
w <- z[, .(early = weighted.mean(early, n_incident), late = weighted.mean(late, n_incident), delta = weighted.mean(delta,
  n_incident)), by = replicate]
rp_codes <- s[is.finite(rP_se), code]
rw <- z[code %in% rp_codes, .(rP = weighted.mean(rP, n_incident)), by = replicate]
w <- merge(w, rw, by = "replicate", all.x = TRUE)
fwrite(w, file.path(root, "weighted_deletions.tsv"), sep = "\t")
ws <- melt(w, id.vars = "replicate")[, .(estimate = value[replicate == 0], jackknife_se = jk(value[replicate !=
  0])), by = variable]
fwrite(ws, file.path(root, "weighted_summary.tsv"), sep = "\t")
clip <- function(x) pmax(0, pmin(1, x))
a <- ggplot(s, aes(clip(early), clip(late))) + geom_abline(linetype = "dashed", color = "grey60") +
  geom_point(color = "#654297", alpha = 0.75) + coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  scale_x_continuous(labels = scales::label_percent()) + scale_y_continuous(labels = scales::label_percent()) +
  labs(x = "PDV, years 0–5", y = "PDV, years 5–10", tag = "a") + theme_classic()
b <- s[is.finite(q_rP_gt_zero) & q_rP_gt_zero < 0.05]
setorder(b, rP)
b[, rank := seq_len(.N)]
p <- ggplot(b, aes(rank, pmin(1, pmax(-1, rP)))) + geom_point(color = "#654297") + geom_hline(yintercept = 1,
  linetype = "dashed", color = "grey60") + labs(x = "Diseases ranked by proteomic correlation",
  y = expression(r[P]), tag = "b") + theme_classic()
ggsave(file.path(root, "Fig6_expanded.pdf"), a + p, width = 10, height = 4, device = cairo_pdf)
ggsave(file.path(root, "Fig6_expanded.png"), a + p, width = 10, height = 4, dpi = 240)
