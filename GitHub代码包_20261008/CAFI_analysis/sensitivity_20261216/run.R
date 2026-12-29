# Recompute post hoc CAFI diagnostics in a new, private folder from a completed archive.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)<2||length(args)>3)stop("Supply the completed analysis root, a new private output directory and optionally 1 to 6 local workers.")
inside <- function(child,parent) child==parent||startsWith(child,paste0(parent,"/"))
sd <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
d <- normalizePath(args[1],mustWork=TRUE)
w <- if(length(args)==3L)as.integer(args[3]) else 1L
stopifnot(!is.na(w),w%in%1:6)
r <- normalizePath(Sys.getenv("CAFI_ORIGINAL_ROOT",dirname(d)),mustWork=TRUE)
if(file.exists(args[2]))stop("Use a new directory. No files have been changed.")
o <- file.path(normalizePath(dirname(args[2]),mustWork=TRUE),basename(args[2]))
stopifnot(!inside(o,d),!inside(o,sd),file.exists(file.path(d,"models/trajectory/mclust_EEE.rds")),file.exists(file.path(r,"Harmonized SHARE/H_SHARE_f2.dta")))
Sys.setenv(CAFI_ORIGINAL_ROOT=r,VECLIB_MAXIMUM_THREADS=1,OPENBLAS_NUM_THREADS=1,OMP_NUM_THREADS=1,RESUME_MIX="0")
pk <- c("data.table","mclust","lme4","lmerTest","splines","catboost","pROC","haven","tidyselect","survival")
p <- data.frame(package=pk,version=vapply(pk,function(j)as.character(packageVersion(j)),character(1)))
stopifnot(dir.create(o,mode="0700"))
dir.create(file.path(o,"log"));dir.create(file.path(o,"local"));dir.create(file.path(o,"res"))
write.csv(p,file.path(o,"log","versions.csv"),row.names=FALSE)
writeLines(c(R.version.string,R.version$platform),file.path(o,"log","R_version.txt"))
call_r <- function(script,j=NULL) {
  outfile <- file.path(o,"log",paste0(script,if(length(j))paste0("_",j),".txt"))
  a <- c("--vanilla",shQuote(file.path(sd,paste0(script,".R"))),shQuote(d),shQuote(o),j)
  ans <- system2(file.path(R.home("bin"),"Rscript"),a,stdout=outfile,stderr=outfile)
  if(ans!=0)stop("Failure in ",script,". Check private log ",basename(outfile))
  TRUE
}
message("Fitting outcome-free mixture candidates")
rr <- parallel::mclapply(1:18,function(i)call_r("01_mixtures",i),mc.cores=if(.Platform$OS.type=="windows")1 else w,mc.preschedule=FALSE)
stopifnot(all(vapply(rr,isTRUE,logical(1))))
for(n in c("02_select","03_associations","04_longitudinal","05_prediction","06_measurement","07_band_inference")){
 message(n)
 call_r(n)
}
stopifnot(length(list.files(file.path(o,"res"),pattern="[.]csv$"))==27L)
message("Done. Only aggregate CSV results are in res/. Keep all logs and local/ private.")
