# Run inside the project root, or pass analysis archive and work folder as arguments.
options(width=170,digits=12,stringsAsFactors=FALSE,warn=1)
cfg <- commandArgs(trailingOnly=TRUE)
base <- if(length(cfg)>=1L)normalizePath(cfg[1]) else normalizePath(Sys.getenv("CAFI_REVISION_ROOT","."))
raw_base <- normalizePath(Sys.getenv("CAFI_ORIGINAL_ROOT",dirname(base)),mustWork=TRUE)
dest <- if(length(cfg)>=2L)cfg[2] else "CAFI_sensitivity_run"
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
dest <- normalizePath(dest)
cache <- file.path(dest,"local")
out <- file.path(dest,"res")
for (p in c(cache,out)) dir.create(p,showWarnings=FALSE,recursive=TRUE)
loc <- function(...)file.path(base,...)
rd <- function(...)readRDS(loc(...))
wd <- function(z,n) {
 stopifnot(!any(c("id","spouse","house","pid","raw_id","mergeid","hhid","id_raw") %in% names(z)))
 write.csv(z,file.path(out,paste0(n,".csv")),row.names=FALSE,na="",fileEncoding="UTF-8")
}
if (requireNamespace("data.table",quietly=TRUE)) data.table::setDTthreads(2L)
cohs <- c("CHARLS","HRS","SHARE","KLoSA")
