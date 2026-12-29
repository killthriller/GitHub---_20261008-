sd <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(sd,"config.R"))
source(file.path(sd,"households.R"))
suppressPackageStartupMessages({library(lme4);library(lmerTest)})
m <- readRDS(file.path(root,"models/longitudinal/LMM_CAFI_full_model.rds"))
D <- model.frame(m)
id <- as.character(D$id)
X <- getME(m,"X")
Y <- getME(m,"y")
V <- as.matrix(vcov(m))
b <- fixef(m)
e <- as.numeric(Y-X%*%b)
u <- as.numeric(VarCorr(m)$id[1,1])
v <- sigma(m)^2
# For each participant, V_i = v I + u 11^T. Use the closed form inverse.
inc <- match(id,unique(id))
count <- tabulate(inc)
blockinv <- function(z) (z - (u/(v+u*count[inc]))*rowsum(z,inc,reorder=FALSE)[inc,,drop=FALSE])/v
check <- solve(crossprod(X,blockinv(X)))
stopifnot(max(abs(V-check))<1e-9)
H <- X*as.numeric(blockinv(matrix(e,ncol=1)))
stopifnot(max(abs(V%*%colSums(H)))<1e-6)
house_id <- pairs$house[match(id,pairs$id)]
stopifnot(!anyNA(house_id))
rob <- function(unit) V%*%crossprod(rowsum(H,unit,reorder=FALSE))%*%V
coh <- levels(D$country)
make <- function(sex,t) {
 x <- data.frame(country=factor(coh,levels=coh),gender_en=factor(sex,levels=levels(D$gender_en)),time=t,baseline_age_c=0)
 model.matrix(~time*country*gender_en+baseline_age_c+time:baseline_age_c,data=x)[,names(b)]
}
men <- make("Male",1)-make("Male",0)
women <- make("Female",1)-make("Female",0)
ctr <- men-women
M <- ctr[2:4,]-ctr[c(1,1,1),]

entry <- function(type,vv){
 con <- rbind(women,men,ctr)
 effect <- drop(con%*%b)
 se <- sqrt(diag(con%*%vv%*%t(con)))
 p <- 2*pnorm(-abs(effect/se))
 vals <- data.frame(covariance=type,cohort=rep(coh,3),contrast=rep(c("Female","Male","Male minus female"),each=4),estimate=effect,SE=se,
     lower=effect-qnorm(.975)*se,upper=effect+qnorm(.975)*se,p=p,holm=c(rep(NA_real_,8),p.adjust(p[9:12],"holm")))
 psi <- M%*%b
 a <- as.numeric(t(psi)%*%solve(M%*%vv%*%t(M),psi))
 list(sex=vals,inter=data.frame(covariance=type,chisq=a,df=3,p=pchisq(a,3,lower.tail=FALSE)))
}
ee <- list(entry("Model",V),entry("Participant",rob(inc)),entry("Household",rob(house_id)))
sx <- rbindlist(lapply(ee,"[[","sex")); iw <- rbindlist(lapply(ee,"[[","inter"))
print(sx[contrast=="Male minus female"]);print(iw)
wd(sx,"slope_inference");wd(iw,"interaction_wald")


source(file.path(sd,"scores.R"))
wd(avtbl,"score_rules")
xx <- as.data.table(rd("data/harmonised_long.rds"))[cohort%in%cohs & observed_visit & !cumulative_conflict & !is.na(CAFI)]
xx[, time:=interview_time-interview_time[wave_index==1L],by=id]
xx <- xx[is.finite(time)&time>=0&!cumulative_time_conflict&!is.na(sex)]
stopifnot(nrow(xx)==nrow(D), identical(id,xx$id),max(abs(D$time-xx$time))<1e-9,identical(as.numeric(Y),xx$CAFI))
ss <- lapply(variants,function(v)rescore(xx,v))
long <- list()
for(nm in names(ss)[-1]){
 keep <- !is.na(ss[[nm]])
 for(both in c("Original",nm)) {
  d <- D[keep,,drop=FALSE]
  d$CAFI <- ss[[both]][keep]
  fit <- if(all(keep)&&both=="Original") m else lme4::lmer(CAFI~time*country*gender_en+baseline_age_c+time:baseline_age_c+(1|id),d,REML=FALSE)
  stopifnot(!lme4::isSingular(fit), is.null(fit@optinfo$conv$lme4$messages))
  M0 <- rbind(women,men)
  est <- drop(M0%*%fixef(fit))
  err <- sqrt(diag(M0%*%as.matrix(vcov(fit))%*%t(M0)))
  long[[paste(nm,both)]] <- data.frame(sample=nm,score=both,cohort=rep(coh,2),sex=rep(c("Female","Male"),each=4),n=length(unique(d$id)),visits=nrow(d),estimate=est,lower=est-qnorm(.975)*err,upper=est+qnorm(.975)*err)
  cat(nm,both,nrow(d),range(est),"\n")
 }
}
wd(rbindlist(long),"omission_slopes")

