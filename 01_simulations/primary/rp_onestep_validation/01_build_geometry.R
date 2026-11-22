#!/usr/bin/env Rscript
# Build the geometry for one simulation manifest row.
script_arg <- grep("^--file=", commandArgs(), value = TRUE)[1]
here <- dirname(normalizePath(sub("^--file=", "", script_arg)))
helpers <- file.path(here, "..", "..", "shared")
source(file.path(helpers, "simulation_helpers.R"))
source(file.path(helpers, "build_geometry.R"))
build_geometry_from_manifest(commandArgs(TRUE), "SIMULATION_RP_ONESTEP_ROOT", write_summary = FALSE)
