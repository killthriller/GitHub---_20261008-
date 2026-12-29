cafi_assert_final_data <- function(root=Sys.getenv('CAFI_REVISION_ROOT')) {
  stopifnot(file.exists(file.path(normalizePath(root), 'code/data_helpers.R')))
  file<-file.path(root,'verification/DATA_READY.json')
  if(!file.exists(file))stop('Data are not finalized: DATA_READY.json is missing')
  ready<-jsonlite::fromJSON(file)
  stopifnot(identical(ready$status,'ready'),
    setequal(ready$files$path,c('data/baseline.rds','data/harmonised_long.rds','data/dictionary.rds')))
  actual<-vapply(ready$files$path,function(p)digest::digest(file=file.path(root,p),algo='sha256'),character(1))
  stopifnot(identical(unname(actual),unname(ready$files$sha256)))
  invisible(ready)
}
