#!/usr/bin/env Rscript
# Draw Figure 3 after collecting the section's analysis results.
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])
package_root <- dirname(dirname(normalizePath(script)))
source(file.path(package_root, "shared/plot_section.R"))
plot_paper_section(3L, commandArgs(trailingOnly=TRUE), package_root)
