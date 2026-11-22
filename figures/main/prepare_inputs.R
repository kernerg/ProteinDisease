#!/usr/bin/env Rscript
# Convert aggregate fit tables to the schemas used by the main figure renderers.
# Run from the checkout root. Inputs and generated files stay outside the checkout.
library(data.table)
args <- commandArgs(TRUE)
if (length(args) != 3L || !args[1] %in% c("3", "4", "5", "6")) {
  stop("Usage: Rscript figures/main/prepare_inputs.R <3|4|5|6> <run-directory> <figure-input-directory>")
}
figure <- args[1]
run <- normalizePath(args[2], mustWork = TRUE)
out <- args[3]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
read_result <- function(...) fread(file.path(run, ...))
write_panel <- function(data, filename) fwrite(data, file.path(out, filename), sep = "\t")
codes <- readLines(file.path(run, "fold_jobs/codes.txt"))
stopifnot(length(codes) == 125L, !anyDuplicated(codes))
check_diseases <- function(data) {
  stopifnot(nrow(data) == length(codes), setequal(data$code, codes))
  data
}
collect_diseases <- function(path_for_code) {
  rbindlist(lapply(codes, function(code) fread(path_for_code(code))))
}
file.copy("figures/metadata/highlight_diseases.tsv", out, overwrite = TRUE)
if (figure == "3") {
  pdv <- check_diseases(read_result("02_pdv/primary/disease_summary.tsv"))
  counts <- check_diseases(collect_diseases(function(code) {
    file.path(run, "02_pdv/primary/disease_fits", paste0(code, "_00.tsv"))
  }))
  pdv <- merge(pdv, counts[, .(code, n_incident)], by = "code")
  # Match the two-sided Wald tests used by the manuscript figure.
  pdv[, q_PDV_detection := p.adjust(2 * pnorm(-abs(PDV / jackknife_se)), "BH")]
  setorder(pdv, PDV, code)
  write_panel(pdv[, .(code, disease_rank = seq_len(.N), PDV_0to10 = PDV,
                     n_incident_0to10 = n_incident, q_PDV_detection)], "fig3a.tsv")
  # The disease fractions use the ratio of case-weighted components within
  # each shared deletion. Gray bars use fixed natural PCA directions.
  axes <- paste0("PPC", 1:10)
  proteomic <- read_result("02_pdv/primary/proteomic_axes", "variance_fraction_SE.tsv")
  disease <- read_result("02_pdv/primary/proteomic_axes", "weighted_SE.tsv")
  disease <- disease[liability_model == "all_fixed_effects"]
  make_axis_rows <- function(data, label, fraction_column, se_column) {
    selected <- data[metric %in% axes]
    stopifnot(nrow(selected) == 10L, setequal(selected$metric, axes))
    selected <- selected[match(axes, metric)]
    stopifnot(all(is.finite(selected[[fraction_column]])), all(is.finite(selected[[se_column]])))
    data.table(PPC_number = 1:10, quantity = label,
               fraction = selected[[fraction_column]], SE_fraction = selected[[se_column]])
  }
  write_panel(rbind(
    make_axis_rows(proteomic, "Proteomic variance", "fraction", "SE"),
    make_axis_rows(disease, "Disease-associated component", "point_fraction", "SE_fraction")
  ), "fig3b.tsv")
}
if (figure == "4") {
  localization <- check_diseases(read_result("03_localization/primary/summary", "disease_summary.tsv"))
  setorder(localization, P50, code)
  write_panel(localization[, .(code, P50_final = P50, disease_rank = seq_len(.N), n_incident)], "fig4a.tsv")
  calibration <- check_diseases(collect_diseases(function(code) {
    file.path(run, "03_localization/primary/disease_fits", code, "localization_calibration.tsv")
  }))
  prediction <- check_diseases(read_result("04_prediction/primary/uncertainty", "disease_summary.tsv")[method == "HYBRID"])
  prediction <- merge(merge(prediction, localization[, .(code, PDV)], by = "code"), calibration, by = "code")
  write_panel(prediction[, .(code, R2 = estimate, PDV_heldout_0to10 = PDV * calibration_factor)], "fig4b.tsv")
  clinical <- read_result("04_prediction/primary/clinical_comparison", "Fig4c_baseline_augmented_liability.tsv")
  stopifnot(nrow(clinical) == 26L, !anyDuplicated(clinical$code))
  write_panel(clinical, "fig4c.tsv")
}
if (figure == "5") {
  estimates <- check_diseases(read_result("05_cross_modality/primary/protein_snp_comparison", "Fig5a_expanded_values.tsv"))
  write_panel(estimates[, .(code, N = 31082L, n_incident, protein = PDV, snp = incident, protein_se = jackknife_se, snp_se = incident_se)], "fullcohort_panel_a_inputs.tsv")
  points <- collect_diseases(function(code) file.path(run, "05_cross_modality/primary/joint_models", "results", paste0(code, ".tsv")))
  stopifnot(nrow(points) == 2250L)
  write_panel(points, "points.tsv")
  # The canonical collector requires all 50 deletions and supplies paired SEs.
  write_panel(read_result("05_cross_modality/primary/joint_models", "summary_with_jackknife_se.tsv"), "summary_with_jackknife_se.tsv")
}
if (figure == "6") {
  temporal <- check_diseases(read_result("06_temporal/primary/interval_components", "disease_summary.tsv"))
  clip <- function(x) pmin(1, pmax(0, x))
  write_panel(temporal[, .(code, x = clip(early), y = clip(late))], "Fig6a_expanded_point_estimates.tsv")
  display <- temporal[is.finite(q_rP_gt_zero) & q_rP_gt_zero < 0.05]
  setorder(display, rP, code)
  write_panel(display[, .(code, rP_display = clip(rP), rank = seq_len(.N))], "Fig6b_expanded_point_estimates.tsv")
}
