# Reuse a spectral geometry only when the participant order, actual covariate
# matrix, protein-source version and kernel normalization all agree.
# This helper never writes a cache and never changes the fitting/calibration.
protein_geometry_or_cache <- function(features,covariates,analysis,cache_file) {
  if(!is.null(cache_file)&&file.exists(cache_file)) {
    cached<-readRDS(cache_file)
    source<-file.info(analysis$d$files$canonical_X)
    matches<-identical(cached$covariates,covariates)&&
      identical(cached$eid,as.character(analysis$eid))&&
      identical(cached$protein_rows,analysis$d$canonical_row_index)&&
      identical(cached$denominator,analysis$d$full_kernel_denominator)&&
      identical(cached$protein_file,normalizePath(analysis$d$files$canonical_X))&&
      identical(cached$source_bytes,source$size)&&
      identical(cached$source_modified,as.numeric(source$mtime))&&
      identical(cached$geometry_function,paste(deparse(body(geometry)),collapse='\n'))&&
      isTRUE(cached$validated)
    if(matches){message('Reusing validated protein geometry: ',basename(cache_file));return(cached$geometry)}
    message('Cached geometry does not match this design; computing the requested geometry')
  }
  geometry(features,covariates)
}
