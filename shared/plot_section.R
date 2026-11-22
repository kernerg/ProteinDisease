# Draw a section's main figure from collected numerical results.
# Fits and figures are separate stages: plotting never retrains a model.
plot_paper_section <- function(figure_number, arguments, package_root) {
  if ('--help' %in% arguments) {
    cat('Usage: Rscript SECTION/plot.R RESULTS [OUTPUT_DIRECTORY] [--prepared]\n',
        'Use --prepared only to redraw existing aggregate figure-input tables.\n')
    return(invisible(NULL))
  }
  prepared <- '--prepared' %in% arguments
  arguments <- arguments[arguments != '--prepared']
  if (length(arguments) < 1L || length(arguments) > 2L) {
    stop('Supply RESULTS, optionally OUTPUT_DIRECTORY and --prepared. See --help.')
  }
  results <- normalizePath(arguments[1], mustWork = TRUE)
  output <- if (length(arguments) == 2L) arguments[2] else file.path(results, 'figures/main')
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  output <- normalizePath(output)
  previous <- getwd()
  on.exit(setwd(previous), add = TRUE)
  setwd(package_root)

  run_script <- function(script, ...) {
    status <- system2(file.path(R.home('bin'), 'Rscript'),
                      shQuote(c(script, ...)))
    if (status != 0L) stop('Figure stage failed: ', script)
  }
  if (figure_number == 2L) {
    run_script('figures/main/fig02.R', results, output)
  } else {
    inputs <- file.path(results, 'figure-inputs')
    if (!prepared) {
      run_script('figures/main/prepare_inputs.R', as.character(figure_number), results, inputs)
    }
    run_script(sprintf('figures/main/fig%02d.R', figure_number), inputs, output)
  }
  message('Saved Figure ', figure_number, ' in ', output)
}
