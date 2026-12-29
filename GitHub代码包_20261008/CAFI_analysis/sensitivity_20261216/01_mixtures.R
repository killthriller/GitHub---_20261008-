# No outcome is read. Refit candidate mixtures to the two original OLS coefficients.
sd <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(sd,"config.R"))
suppressPackageStartupMessages(library(mclust))
x0 <- rd("models/trajectory/mclust_EEE.rds")
x <- x0$data
stopifnot(identical(colnames(x),c("intercept","slope")),nrow(x)==60095,!anyDuplicated(rownames(x)))
stopifnot(identical(x,rd("models/trajectory/mclust_VVV.rds")$data))
hs <- c(123L,11L,29L,47L,83L,101L,137L,191L,233L,307L,401L)
ks <- c(511L,607L,733L,811L,907L,1013L)
key <- function(model,g,b)file.path(cache,sprintf("mc_%s_%02d_%s.rds",model,g,b))
ctrl <- emControl(tol=c(1e-9,sqrt(.Machine$double.eps)),itmax=c(5000L,5000L))
canonical <- function(cls) {
 means <- tapply(x[,2],cls,mean)
 match(as.character(cls),names(sort(means)))
}
runone <- function(model,g,id,seed,z) {
 path <- key(model,g,id)
 if(file.exists(path) && Sys.getenv("RESUME_MIX")=="1") return(invisible(NULL))
 start <- proc.time()[3]
 ans <- tryCatch({
 f <- me(x,model,z,control=ctrl,warn=FALSE)
 stopifnot(isTRUE(attr(f,"returnCode")==0),all(is.finite(f$parameters$mean)),all(f$parameters$pro>0))
 ep <- estep(x,model,f$parameters)
 ll <- sum(dens(x,model,f$parameters,logarithm=TRUE))
 stopifnot(is.finite(ll),abs(ep$loglik-ll)<1e-5,max(abs(rowSums(ep$z)-1))<1e-7)
 a <- max.col(ep$z,ties.method="first")
 bic1 <- bic(model,ll,nrow(x),2,g)
 sep <- if(g>1)min(dist(t(f$parameters$mean))) else NA_real_
 ev <- min(vapply(seq_len(g),function(k) min(eigen(f$parameters$variance$sigma[,,k],symmetric=TRUE,only.values=TRUE)$values),0))
 stopifnot(ev>0)
 row <- data.frame(model=model,k=g,start=id,seed=seed,converged=TRUE,iterations=unname(attr(f,"info")[1]),logLik=ll,BIC=bic1,
              occupied=length(unique(a)),min_MAP_n=min(tabulate(a,nbins=g)),p_max_mean=mean(apply(ep$z,1L,max)),min_center_distance=sep,min_eigenvalue=ev,reason="")
 list(row=row,cls=canonical(a),par=f$parameters)
 },error=function(e)list(row=data.frame(model=model,k=g,start=id,seed=seed,converged=FALSE,iterations=NA,logLik=NA,BIC=NA,occupied=NA,min_MAP_n=NA,p_max_mean=NA,min_center_distance=NA,min_eigenvalue=NA,reason=conditionMessage(e))))
 saveRDS(ans,path,compress=FALSE)
 cat(model,g,id,round(ans$row$BIC,3),ans$row$occupied,ans$row$reason,round(proc.time()[3]-start,2),"s\n")
 flush.console()
 invisible(NULL)
}
if(length(cfg)>2){
 i <- as.integer(cfg[3])
 if(i<=length(hs)) {
   seed <- hs[i]; set.seed(seed); a <- x[sample.int(nrow(x),2000L),,drop=FALSE]
   h <- hc(a,modelName="VVV",use="SVD")
   ids <- hclass(h,1:6)
   for(g in (if(i==1)1:6 else 2:6))for(model in c("EEE","VVV")){
     runone(model,g,paste0("HC",seed),seed,{
       p <- mstep(a,model,z=unmap(ids[,g]),warn=FALSE)$parameters
       stopifnot(!is.null(p$mean))
       estep(x,model,p,warn=FALSE)$z
     })
   }
 } else if(i<=length(hs)+length(ks)){
   j <- i-length(hs); seed <- ks[j]
   for(g in 2:6) {
     set.seed(seed+100*g)
     kvals <- if(j<=3)x else scale(x)
     z0 <- unmap(kmeans(kvals,g,iter.max=200,algorithm="Lloyd")$cluster)
     for(model in c("EEE","VVV"))runone(model,g,paste0(if(j<=3)"KM" else "KZ",seed),seed,z0)
   }
 } else {
   # Additional diagnostic starts only for the original four/five-component question.
   z <- x0$z
   stopifnot(max(abs(x0$parameters$mean[,1]-x0$parameters$mean[,2]))<1e-6)
   runone("EEE",4,"Merged",123L,cbind(z[,1]+z[,2],z[,3:5]))
   runone("EEE",5,"Continued",123L,z)
 }
}
