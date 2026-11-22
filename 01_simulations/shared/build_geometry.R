# A geometry is the simulated protein matrix, covariates and their kernel
# eigendecomposition. Several independent disease replicates reuse it.

build_geometry_from_manifest <- function(args, simulation_root_key, write_summary = FALSE) {
  # The manifest fixes dimensions, correlation settings and random seeds.
  if (length(args) != 3L) {
    stop("Usage: Rscript 01_build_geometry.R config.R DESIGN TASK_ID")
  }
  config <- sim_read_config(args[1])
  design <- tolower(args[2])
  task_id <- suppressWarnings(as.numeric(args[3]))
  manifest_path <- file.path(config[[simulation_root_key]], design,
                             "manifests", "geometry_manifest.tsv")
  if (!file.exists(manifest_path)) {
    stop("Run the design manifest stage first. Missing file: ", manifest_path)
  }
  manifest <- fread(manifest_path)
  if (!is.finite(task_id) || task_id != floor(task_id) ||
      task_id < 1 || task_id > nrow(manifest)) {
    stop("TASK_ID must identify a row in the geometry manifest.")
  }
  scenario <- manifest[as.integer(task_id)]

  # Both simulation families use the same geometry store. Preserve an
  # existing geometry so a resubmitted job uses the original random draw.
  output_path <- sim_geometry_file(config, scenario$geometry_id)
  if (file.exists(output_path)) {
    message("Reusing geometry: ", output_path)
    return(invisible(output_path))
  }

  # Generate standardized synthetic proteins and project out the simulated
  # covariates. The helper normalizes the projected kernel for the REML fits.
  message("Building ", scenario$geometry_id, " with ", scenario$N,
          " participants and ", scenario$P, " proteins")
  geometry <- sim_build_geometry_object(
    N = scenario$N,
    P = scenario$P,
    module_count = scenario$module_count,
    module_rho = scenario$module_rho,
    seed = scenario$seed,
    geometry_id = scenario$geometry_id
  )

  # Publish a complete RDS after serialization. Replicate jobs consume this
  # file, and the optional summary exposes the kernel checks without loading it.
  dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
  temporary_path <- tempfile(pattern = "geometry-", tmpdir = dirname(output_path))
  on.exit(unlink(temporary_path), add = TRUE)
  saveRDS(geometry, temporary_path, compress = FALSE)
  if (!file.rename(temporary_path, output_path)) stop("Failed to save ", output_path)
  if (write_summary) {
    diagnostics <- c("geometry_id", "N", "P", "rank", "n_eff", "n_perp",
                     "kernel_trace", "orthonormality_error")
    summary <- as.data.table(geometry[diagnostics])
    summary[, file := output_path]
    fwrite(summary, paste0(output_path, ".summary.tsv"), sep = "\t")
  }
  message("Saved geometry: ", output_path)
  invisible(output_path)
}
