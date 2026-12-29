# Read only intercepts and slopes. No outcome, status, follow-up or treatment variable.
sd <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
cfg_main <- commandArgs(trailingOnly=TRUE)
stopifnot(length(cfg_main)==2)
source(file.path(sd,"01_mixtures.R"))
suppressPackageStartupMessages(library(data.table))
loadall <- function() {
 ff <- list.files(cache,pattern="^mc_(EEE|VVV)_.*[.]rds$",full.names=TRUE)
 rbindlist(lapply(ff,function(n)readRDS(n)$row))
}
z <- loadall()
stopifnot(nrow(z[!grepl("^SP",start)])==174L)
winner <- function(t) {
 r <- t[converged==TRUE & is.finite(BIC)][order(-BIC,start)][1L]
 readRDS(key(r$model,r$k,r$start))
}
# Twice bisect the most populous fitted component along each of its two covariance axes.
# Splits are separate initialisations. The fitted model always uses unscaled intercept and slope.
for(family in c("EEE","VVV")) for(g in 2:6){
 hist <- loadall()
 bef <- winner(hist[model==family & k==g-1L])
 pr <- bef$par; whichp <- which.max(pr$pro)
 post <- estep(x,family,pr)$z
 mat <- eigen(pr$variance$sigma[,,whichp],symmetric=TRUE)
 for (j in 1:2) {
   s <- drop(sweep(x,2,pr$mean[,whichp])%*%mat$vectors[,j])/sqrt(mat$values[j])
   w <- plogis(2*s)
   z2 <- cbind(post,post[,whichp]*(1-w)); z2[,whichp] <- post[,whichp]*w
   runone(family,g,paste0("SP",j),NA_integer_,z2)
 }
}
meta <- loadall()
stopifnot(nrow(meta)==194L)
setorder(meta,model,k,start)
solutions <- list()
ref0 <- canonical(x0$classification)
jacc <- function(ref,other){
 tab <- table(ref,other)
 jj <- tab/(outer(rowSums(tab),colSums(tab),"+")-tab)
 apply(jj,1L,max)
}
meta[,c("ARI_best_k","ARI_original","J1","J2","J3","J4"):=NA_real_]
for(family in c("EEE","VVV")) for(g in 1:6) {
 win <- winner(meta[model==family & k==g]); lab <- paste0(substr(family,1,1),g)
 solutions[[lab]] <- win
 for(j in which(meta$model==family & meta$k==g & meta$converged)){
   cl <- readRDS(key(family,g,meta$start[j]))$cls
   meta$ARI_best_k[j] <- if(length(unique(cl))==1 && length(unique(win$cls))==1) 1 else adjustedRandIndex(win$cls,cl)
   meta$ARI_original[j] <- adjustedRandIndex(ref0,cl)
   meta[j,c("J1","J2","J3","J4"):=as.list(as.numeric(jacc(ref0,cl)))]
 }
}
meta[,near_best:=converged & max(BIC,na.rm=TRUE)-BIC<=1,by=.(model,k)]
sums <- meta[,{
 a <- .SD[converged==TRUE][order(-BIC,start)]
 b <- a[1]
 list(attempted=.N,converged_n=nrow(a),start=b$start,logLik=b$logLik,BIC=b$BIC,within_1=sum(a$near_best),
      occupied=b$occupied,smallest=b$min_MAP_n,posterior=b$p_max_mean,ARI_original=b$ARI_original,
      ARI_best_median=median(a$ARI_best_k),ARI_best_min=min(a$ARI_best_k),ARI_near_min=min(a$ARI_best_k[a$near_best]),
      min_eigenvalue=b$min_eigenvalue)
},by=.(model,k)]
print(sums)
wd(meta,"mixture_starts");wd(sums,"mixture_summary")
# Freeze membership for every best fit before joining any outcome information.
saveRDS(list(solution=solutions,ids=rownames(x),orig=ref0),file.path(cache,"assignment_lock.rds"))
print(tools::md5sum(file.path(cache,"assignment_lock.rds")))
