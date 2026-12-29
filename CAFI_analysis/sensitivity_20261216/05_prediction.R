sd <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(sd,"config.R"))
source(file.path(sd,"households.R"))
source(file.path(sd,"scores.R"))
source(loc("code/helpers/prediction_core.R"))
source(loc("code/helpers/prediction_models.R"))
suppressPackageStartupMessages(library(splines))
seg <- if(length(cfg)>=3L)cfg[3] else "all"
ss <- c("internal",paste0("LOCO_",cohs))
roles <- c("train","early_stop","calibration","test")
routine <- c("age","sex","chronic_count","smoking","drinking","married","education")
tbl <- as.data.table(rd("data/baseline.rds"))[cohort%in%cohs]
tbl <- tbl[order(id)]
tbl[,y:=as.integer(target_lastwave)]
tbl[,cluster:=hh(id)]
for(v in names(variants)) tbl[,(v):=rescore(tbl,variants[[v]])]
stopifnot(nrow(tbl)==96828,!anyDuplicated(tbl$id))
allb <- tbl[!is.na(y)]
stopifnot(nrow(allb)==86982,sum(allb$y)==13372)
mfest <- as.data.table(rd("results/prediction/target_lastwave/participant_split_manifest.rds"))
pscores <- as.data.table(rd("results/prediction/target_lastwave/saved_probabilities.rds"))[algorithm=="CatBoost"&weighting=="unweighted"&feature_set%in%c("routine","routine_CAFI")]
d1 <- as.data.table(rd("data/landmark_three_wave.rds"))[!is.na(outcome)]
d1[,cluster:=hh(id)]
d1[,y:=as.integer(outcome)]
test1 <- as.data.table(rd("models/trajectory/landmark_prediction.rds")$test)
# A shared rank plan for a weighted AUC with half credit for ties.
auc_fn <- function(p,y){
 stopifnot(!anyNA(p),!anyNA(y),all(y%in%0:1),length(unique(y))==2)
 ord <- order(p)
 labels <- y[ord]
 ends <- which(!duplicated(p[ord],fromLast=TRUE))
 function(weights){
   w <- weights[ord]; d <- cumsum(w*labels)[ends]; s <- cumsum(w)[ends]-d
   sum(diff(c(0,d))*(s-0.5*diff(c(0,s))))/(d[length(d)]*s[length(s)])
 }
}
getp <- function(sc0) {
 a <- pscores[scenario==sc0 & feature_set=="routine"]
 b <- pscores[scenario==sc0 & feature_set=="routine_CAFI"]
 i <- match(a$id,b$id)
 stopifnot(all(a$outcome==b$outcome[i]),all(a$cohort==b$cohort[i]),setequal(a$id,b$id),!anyDuplicated(a$id))
 data.table(id=a$id,cohort=a$cohort,cluster=hh(a$id),y=a$outcome,p0=a$raw,p1=b$raw[i])
}
stat <- function(d,flag,B=0L,w=rep(1,nrow(d))) {
 stopifnot(all(is.finite(w)),all(w>0),!anyNA(d$cluster),!anyDuplicated(d$id))
 A <- auc_fn(d$p0,d$y); Z <- auc_fn(d$p1,d$y)
 one <- rep(1,nrow(d))
 stopifnot(max(abs(c(A(one)-cp_auc(d$p0,d$y),Z(one)-cp_auc(d$p1,d$y))))<1e-10)
 hs <- unique(d$cluster); h <- match(d$cluster,hs)
 strata <- split(seq_along(hs),as.character(d$cohort[match(hs,d$cluster)]))
 stopifnot(all(d$cohort==d$cohort[match(d$cluster,d$cluster)]))
 ci <- c(NA_real_,NA_real_)
 if(B>0){
  boots <- replicate(B,{
   j <- unlist(lapply(strata,function(ix)ix[sample.int(length(ix),length(ix),replace=TRUE)]),use.names=FALSE)
   wt <- w*tabulate(j,nbins=length(hs))[h]
   Z(wt)-A(wt)
  })
  ci <- quantile(boots,c(.025,.975),names=FALSE)
 }
 data.frame(test=flag,n=nrow(d),events=sum(d$y),households=length(hs),AUC_ref=A(w),AUC_aug=Z(w),delta=Z(w)-A(w),lower=ci[1],upper=ci[2],
   E_O_aug=sum(w*d$p1)/sum(w*d$y),Brier_aug=weighted.mean((d$y-d$p1)^2,w),B=B)
}
newfit <- function(d,fs,seed){
 ix <- setNames(lapply(roles,function(r)which(d$partition==r)),roles)
 stopifnot(all(lengths(ix)>0),length(unique(d$id))==nrow(d))
 # In-memory training using exactly the original modelling function and preprocessing.
 p <- cp_prep(as.data.frame(d[ix$train]),fs)
 mat <- lapply(ix,function(i)cp_bake(p,as.data.frame(d[i])))
 y <- lapply(ix,function(i)d$y[i])
 f <- cp_fit_model("CatBoost",mat$train,y$train,mat$early_stop,y$early_stop,1,tempfile("temp_model_"),as.integer(seed))
 list(pred=cp_predict_model(f,mat$test),iter=f$best_iteration)
}
pull_split <- function(d,sc0) {
 z <- mfest[scenario==sc0];stopifnot(!anyDuplicated(z$id))
 p <- z$partition[match(d$id,z$id)]
 stopifnot(!anyNA(p),all(levels(factor(p)) %in% roles))
 p
}
# Household randomisation by study, without stratifying on outcome.
group_split <- function(d,seed,landmark=FALSE){
 set.seed(seed)
 H <- unique(d[,.(cohort,cluster)])
 H[,k:=sample.int(.N),by=cohort]
 H[,f:=k/.N,by=cohort]
 if(landmark)H[,role:=ifelse(f<=.7,"train","test")] else H[,role:=as.character(cut(f,breaks=c(0,.7,.8,.9,1),labels=roles))]
 p <- H$role[match(d$cluster,H$cluster)]
 stopifnot(!anyNA(p),nrow(unique(data.table(cl=d$cluster,p)))==nrow(H))
 p
}
if(seg %in% c("all","repeat")){
 bz <- lz <- list(); persons <- list()
 for(j in 1:10){
  seed <- 20261216L+j
  z <- copy(allb); z[,partition:=group_split(z,seed)]
  f0 <- newfit(z,routine,seed)
  f1 <- newfit(z,c(routine,"CAFI"),seed)
  te <- z[partition=="test"]
  te[,c("p0","p1"):=list(f0$pred,f1$pred)]
  bz[[j]] <- cbind(seed=seed,train_n=sum(z$partition=="train"),stop_n=sum(z$partition=="early_stop"),cal_n=sum(z$partition=="calibration"),it0=f0$iter,it1=f1$iter,stat(te,"Baseline"))
  z2 <- copy(d1); z2[,partition:=group_split(z2,seed+1000L,TRUE)]
  tr <- z2[partition=="train"];t2 <- z2[partition=="test"]
  r0 <- glm(y~latest_per_01+age3+sex+cohort,data=tr,family=binomial())
  r1 <- glm(y~latest_per_01+slope_per_005+age3+sex+cohort,data=tr,family=binomial())
  stopifnot(r0$converged,r1$converged)
  t2[,c("p0","p1"):=list(predict(r0,newdata=t2,type="response"),predict(r1,newdata=t2,type="response"))]
  lz[[j]] <- cbind(seed=seed+1000L,train_n=nrow(tr),stop_n=NA,cal_n=NA,it0=NA,it1=NA,stat(t2,"Landmark"))
  cat("Household split",j,bz[[j]]$delta,lz[[j]]$delta,"\n")
 }
 wd(rbindlist(c(bz,lz))[,c("lower","upper","B"):=NULL],"household_splits")
}
if(seg %in% c("all","boot")){
 set.seed(20261216L)
 rawlist <- lapply(ss,function(sc)stat(getp(sc),sc,2000L))
 t0 <- test1[,.(id,cohort,cluster=hh(id),y=outcome,p0=p_latest,p1=p_change)]
 rawlist[[6]] <- stat(t0,"Landmark",2000L)
 print(rbindlist(rawlist))
 wd(rbindlist(rawlist),"household_bootstrap")
 ccount <- function(pa,task){
  pa[,cluster:=hh(id)]; pa[,partner:=pairs$spouse[match(id,pairs$id)]]
  stopifnot(!anyDuplicated(pa$id))
  r <- pa[partition=="test"]
  r[,.(task=task,test_n=.N,household_train=sum(cluster %in% pa[partition=="train"]$cluster),household_dev=sum(cluster%in%pa[partition!="test"]$cluster),
      spouse_train=sum(partner%in%pa[partition=="train"]$id),spouse_dev=sum(partner%in%pa[partition!="test"]$id)),by=cohort]
 }
 wd(rbindlist(list(ccount(copy(bm),"Baseline"),ccount(copy(lm),"Landmark"))),"original_overlap")
}

if(seg %in% c("all","omit")){
 vals <- list()
 for(j in 2:5) {
   sc <- ss[j]; seed <- 20260924L+j*101L
   z <- allb[match(mfest[scenario==sc]$id,allb$id)]
   stopifnot(!anyNA(z$id),!anyDuplicated(z$id))
   z[,partition:=pull_split(z,sc)]
   stopifnot(all(z$partition==cp_split(as.data.frame(z),sc,seed)))
   for(nm in names(variants)){
     subz <- z[!is.na(get(nm))]
     f0 <- newfit(subz,routine,seed)
     f1 <- newfit(subz,c(routine,"CAFI"),seed)
     te <- subz[partition=="test"]
     te[,p0:=f0$pred]; te[,p1:=f1$pred]
     companion <- stat(te,sc)
     fiterr <- NA_real_
     if(nm=="Original"){
       pp <- getp(sc)
       jj <- match(te$id,pp$id)
       stopifnot(!anyNA(jj),all(te$y==pp$y[jj]))
       fiterr <- max(abs(te$p0-pp$p0[jj]),abs(te$p1-pp$p1[jj]))
       cat(sc,"verification max gap",fiterr,"\n");stopifnot(fiterr<1e-6)
     }
     subz[,CAFI:=get(nm)]
     f2 <- if(nm=="Original")f1 else newfit(subz,c(routine,"CAFI"),seed)
     te[,p1:=f2$pred]
     res <- stat(te,sc)
     vals[[paste(sc,nm)]] <- data.frame(cohort=cohs[j-1L],variant=nm,n_all=nrow(subz),n_test=nrow(te),events=sum(te$y),base=res$AUC_ref,full=companion$AUC_aug,reduced=res$AUC_aug,increment_full=companion$delta,increment_reduced=res$delta,delta_reduced_full=res$delta-companion$delta,n_ref=f0$iter,n_full=f1$iter,n_reduced=f2$iter)
     cat(sc,nm,nrow(subz),nrow(te),companion$delta,res$delta,"\n")
   }
 }
 wd(rbindlist(vals),"omission_auc")
}
if(seg %in% c("all","missing")){
 profile <- tbl[,.(n=.N,age_mean=mean(age),age_sd=sd(age),female_n=sum(sex=="Female"),female_fraction=mean(sex=="Female"),CAFI_mean=mean(CAFI),CAFI_sd=sd(CAFI)),by=.(cohort,status=ifelse(is.na(y),"Unknown","Known"))]
 wd(profile,"baseline_status")
 # Fit one model for ascertainment within each cohort. Evaluate existing prediction pairs only.
 sx <- as.data.table(haven::read_dta(file.path(raw_base,"Harmonized SHARE/H_SHARE_f2.dta"),col_select=c("mergeid","isocountry")))
 mp <- list()
 for(cc in cohs){
  b <- tbl[cohort==cc]; b[,known:=as.integer(!is.na(y))]
  if(cc=="SHARE") {
    b[,nation:=factor(sx$isocountry[match(raw_id,sx$mergeid)])]
    stopifnot(!anyNA(b$nation))
    mo <- glm(known~ns(age,3)+sex+ns(CAFI,3)+nation,b,family=binomial())
  } else mo <- glm(known~ns(age,3)+sex+ns(CAFI,3),b,family=binomial())
  stopifnot(mo$converged,all(is.finite(coef(mo))))
  p <- getp(paste0("LOCO_",cc))
  jj <- match(p$id,b$id)
  stopifnot(all(b$known[jj]==1),all(p$y==b$y[jj]))
  pi0 <- fitted(mo)[jj]
  w <- 1/pi0
  eff <- sum(w)^2/sum(w^2)
  st <- stat(p,cc,w=w)
  top <- quantile(w,.99,names=FALSE)
  tr <- stat(p,cc,w=pmin(w,top))
  xp <- stat(p,cc)
  mp[[cc]] <- data.frame(cohort=cc,n_total=nrow(b),known=nrow(p),unknown=sum(!b$known),p_min=min(pi0),median_w=median(w),p99_w=top,max_w=max(w),ESS=eff,delta_original=xp$delta,weighted_ref=st$AUC_ref,weighted_aug=st$AUC_aug,weighted_delta=st$delta,capped_delta=tr$delta)
 }
 wd(rbindlist(mp),"ascertainment")
 print(rbindlist(mp))
}

