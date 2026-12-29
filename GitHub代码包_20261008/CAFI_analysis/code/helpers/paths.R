# Portable review package. The licensed source-data root is read-only.
cafi_paths <- function() {
  root <- Sys.getenv('CAFI_REVISION_ROOT',unset=getwd())
  root <- normalizePath(root,mustWork=TRUE)
  original <- Sys.getenv('CAFI_ORIGINAL_ROOT',unset='')
  if(!nzchar(original))stop('Set CAFI_ORIGINAL_ROOT to a separate licensed data directory')
  original <- normalizePath(original,mustWork=TRUE)
  stopifnot(file.exists(file.path(root,'code/data_helpers.R')),root!=original)
  if(startsWith(paste0(root,'/'),paste0(original,'/')) || startsWith(paste0(original,'/'),paste0(root,'/')))
    stop('Analysis and licensed data directories must be separate, non-nested locations')
  Sys.setenv(CAFI_REVISION_ROOT=root,CAFI_ORIGINAL_ROOT=original)
  setwd(root)
  list(revision=root,original=original)
}
cafi_output <- function(relative_path) {
  stopifnot(length(relative_path)==1L,!is.na(relative_path))
  if(grepl('^[/~]|^[A-Za-z]:|(^|[/\\\\])\\.\\.([/\\\\]|$)',relative_path))
    stop('Output must be a relative path confined to the analysis root')
  root<-cafi_paths()$revision
  destination<-file.path(root,relative_path)
  dir.create(dirname(destination),recursive=TRUE,showWarnings=FALSE)
  resolved_parent<-normalizePath(dirname(destination),mustWork=TRUE)
  if(!startsWith(paste0(resolved_parent,'/'),paste0(root,'/')))
    stop('An output symlink points outside the analysis root')
  destination
}
