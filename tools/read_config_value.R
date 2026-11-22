# Print one scalar configuration value for the shell submission wrappers.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Supply a configuration file and variable name.")
config <- new.env(parent = baseenv())
sys.source(normalizePath(args[1]), envir = config)
value <- get(args[2], envir = config, inherits = FALSE)
stopifnot(length(value) == 1L, !is.na(value))
cat(value, "\n", sep = "")
