# Selected source-variable checks, agreement across the original seeds and group centres.
sd <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(sd,"config.R"))
suppressPackageStartupMessages({library(data.table);library(mclust);library(haven)})
lock <- readRDS(file.path(cache,"assignment_lock.rds"))
x <- rd("models/trajectory/mclust_EEE.rds")
a <- fread(loc("results/trajectory/trajectory_assignments_EEE.csv"))
s <- fread(loc("results/trajectory/trajectory_seed_stability_EEE.csv"))
stopifnot(!anyDuplicated(a$id),setequal(rownames(x$data),a$id),identical(rownames(x$data),lock$ids))
ref <- a$trajectory[match(rownames(x$data),a$id)]
stopifnot(identical(ref,paste0("G",lock$orig)))
jacc <- function(group) {
  tab <- table(ref,group)
  j <- tab/(outer(rowSums(tab),colSums(tab),"+")-tab)
  apply(j,1L,max)
}
ss <- rbindlist(lapply(seq_len(nrow(s)),function(i){
  set.seed(s$seed[i])
  f <- Mclust(x$data,G=x$G,modelNames=x$modelName,verbose=FALSE)
  out <- data.frame(seed=s$seed[i],occupied=length(unique(f$classification)),BIC=f$bic,ARI=adjustedRandIndex(ref,f$classification))
  cbind(out,as.data.frame(t(jacc(f$classification))))
}))
stopifnot(max(abs(ss$ARI-s$ARI))<1e-5,all(ss$occupied==s$occupied))
wd(ss,"seed_overlap")
print(ss)
fits <- c(list(G=list(par=x$parameters,cls=lock$orig)),lock$solution[c("E4","E5","E6","V6")])
cc <- rbindlist(lapply(names(fits),function(model){
 f <- fits[[model]]
 p <- f$par
 z <- if(model=="G")x$z else estep(x$data,p$variance$modelName,p)$z
 ac <- max.col(z,ties.method="first")
 rbindlist(lapply(seq_along(p$pro),function(i){
  v <- p$variance$sigma[,,i]
  num <- sum(ac==i)
  cls <- if(num) unique(f$cls[ac==i]) else NA
  stopifnot(length(cls)==1)
  data.frame(solution=model,component=i,allocation=if(!num)NA else paste0(if(model=="G")"G" else paste0(model,"."),cls),
   weight=p$pro[i],intercept=p$mean[1,i],slope=p$mean[2,i],sd_intercept=sqrt(v[1,1]),sd_slope=sqrt(v[2,2]),covariance=v[1,2],
   n_MAP=num,mean_max_p=if(num) mean(z[ac==i,i]) else NA)
 }))
}))
wd(cc,"centres")
print(cc[solution=="G"])
z <- as.data.table(rd("data/harmonised_long.rds"))
q <- z[cohort=="SHARE" & observed_visit & !is.na(CAFI)]
sh <- read_dta(file.path(raw_base,"Harmonized SHARE/H_SHARE_f2.dta"),col_select=c("mergeid","country","isocountry","h4rcaany","h5rcaany","r6rcaany","r7rcaany","h6rcaany","h7rcaany"))
stopifnot(!anyDuplicated(sh$mergeid))
ca <- rbindlist(lapply(4:7,function(i) {
 v <- q[wave==i]; re <- match(v$raw_id,sh$mergeid)
 stopifnot(!anyNA(re))
 h <- as.numeric(sh[[paste0("h",i,"rcaany")]][re])
 r <- if(i>=6) as.numeric(sh[[paste0("r",i,"rcaany")]][re]) else rep(NA_real_,nrow(v))
 stopifnot(isTRUE(all.equal(h,v$item_care,check.attributes=FALSE)))
 ok <- !is.na(h)&!is.na(r)
 data.frame(wave=i,n=nrow(v),joint_valid=sum(!is.na(h)),joint_yes=sum(h==1,na.rm=TRUE),
   both_observed=if(i>=6)sum(ok) else NA,joint_only_yes=if(i>=6)sum(h[ok]==1&r[ok]==0) else NA,
   individual_only_yes=if(i>=6)sum(h[ok]==0&r[ok]==1) else NA)
}))
wd(ca,"care_measurement")
print(ca)
k <- read_dta(file.path(raw_base,"H_KLoSA/H_KLoSA_e2.dta"),col_select=c("pid","r4cesd10a","r5cesd10b","r6cesd10b","r7cesd10b"))
stopifnot(!anyDuplicated(k$pid))
ka <- rbindlist(lapply(4:7,function(i){
 v <- z[cohort=="KLoSA" & wave==i & observed_visit & !is.na(CAFI)]
 re <- match(v$raw_id,as.character(k$pid)); stopifnot(!anyNA(re))
 var <- paste0("r",i,"cesd10",if(i==4)"a" else "b")
 val <- as.numeric(k[[var]][re])
 stopifnot(isTRUE(all.equal(as.numeric(val>=10),v$item_depression,check.attributes=FALSE)),all(is.na(v$item_institution)))
 data.frame(wave=i,variable=var,n=nrow(v),valid=sum(!is.na(val)),positive=sum(val>=10,na.rm=TRUE))
}))
wd(ka,"mood_measurement")
print(ka)
bl <- as.data.table(rd("data/baseline.rds"))[cohort %in% cohs]
b <- bl[cohort=="SHARE"]
idk <- match(b$raw_id,sh$mergeid); stopifnot(!anyNA(idk),!anyDuplicated(idk))
b[,iso:=as.integer(sh$isocountry[idk])]
ad <- b[,.(total=.N,unknown=sum(is.na(target_lastwave)),unknown_fraction=mean(is.na(target_lastwave))),by=iso]
pp <- as.data.table(rd("results/prediction/target_lastwave/saved_probabilities.rds"))[scenario=="LOCO_SHARE"&weighting=="unweighted"&algorithm=="CatBoost"]
rr <- pp[feature_set=="routine"]; ff <- pp[feature_set=="routine_CAFI"]
idx <- match(ff$id,b$id)
stopifnot(!anyNA(idx),all(ff$outcome==b$target_lastwave[idx]),all(ff$outcome==rr$outcome[match(ff$id,rr$id)]))
ff[,iso:=b$iso[idx]]
ff[,other:=rr$raw[match(id,rr$id)]]
AUC <- function(p,y)(sum(rank(p)[y==1])-sum(y)*(sum(y)+1)/2)/(sum(y)*sum(y==0))
summary1 <- merge(ad,ff[,.(known=.N,events=sum(outcome),AUC_routine=AUC(other,outcome),AUC_full=AUC(raw,outcome),delta=AUC(raw,outcome)-AUC(other,outcome),EO=mean(raw)/mean(outcome)),by=iso],by="iso")
stopifnot(nrow(summary1)==16,all(summary1$total==summary1$known+summary1$unknown),min(summary1$events)>5)
wd(summary1,"share_subsets")
dc <- bl[,.(n=.N,valid=sum(!is.na(item_doctor)),yes=sum(item_doctor==1,na.rm=TRUE),fraction=mean(item_doctor,na.rm=TRUE)),by=cohort]
wd(dc,"doctor_baseline")
print(dc)
sl <- fread(loc("results/trajectory/landmark_logistic_OR.csv"))[term=="slope_per_005"]
stopifnot(nrow(sl)==2,all(sl$converged))
wd(sl,"slope_OR")
