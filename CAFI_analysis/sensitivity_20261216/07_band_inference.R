# Additional post hoc diagnostics. Change only the number of members required per side
# in a cohort x CAFI interval. Also compare model and household sandwich uncertainty.
sd <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(sd,"config.R"))
source(file.path(sd,"households.R"))
suppressPackageStartupMessages({library(survival);library(splines)})
dd <- as.data.table(rd("results/四队列轨迹生存分析_20260926/data/landmark_survival_audit.rds"))[!is.na(outcome)]
ss <- fread(loc("results/四队列轨迹生存分析_20260926/data/conventional_24month_analysis.csv"),showProgress=FALSE)
dd[,y:=as.integer(outcome)];ss[,y:=as.integer(event)]
sets <- list(OR=dd,HR=ss)
fit <- function(z,form,tp,wanted,gr,adj,num) {
 z <- as.data.frame(z)
 if(tp=="OR"){
    m <- glm(form,z,family=binomial())
    stopifnot(m$converged,nobs(m)==nrow(z),is.finite(coef(m)[wanted]))
    scr <- model.matrix(m)*as.numeric(z$y-fitted(m))
    mat <- vcov(m)
    stopifnot(!anyNA(mat),identical(colnames(mat),colnames(scr)))
    rb <- mat%*%crossprod(rowsum(scr,z$cluster,reorder=FALSE))%*%mat
 } else {
    m <- coxph(form,data=z,cluster=cluster,ties="efron",robust=TRUE)
    stopifnot(m$n==nrow(z),m$nevent==sum(z$y))
    rb <- vcov(m);mat <- m$naive.var;dimnames(mat)<-dimnames(rb)
 }
 b <- unname(coef(m)[wanted])
 lo <- function(M)exp(b-sqrt(M[wanted,wanted])*qnorm(.975))
 hi <- function(M)exp(b+sqrt(M[wanted,wanted])*qnorm(.975))
 data.frame(measure=tp,target=gr,adjustment=adj,min_per_side=num,
   target_n=sum(z$cl==gr),target_events=sum(z$cl==gr & z$y==1),ref_n=sum(z$cl=="G2"),ref_events=sum(z$cl=="G2" & z$y==1),
   total_n=nrow(z),households=length(unique(z$cluster)),ratio=exp(b),model_low=lo(mat),model_high=hi(mat),hh_low=lo(rb),hh_high=hi(rb))
}
res <- list()
for(tp in names(sets)){
 z <- copy(sets[[tp]])
 z[,cluster:=hh(id)]
 z[,cl:=relevel(factor(trajectory),"G2")]
 z[,band:=pmin(19L,as.integer(floor(latest_CAFI*20+1e-10)))]
 z[,stratum:=interaction(cohort,band,drop=TRUE)]
 for(gr in c("G1","G3","G4")){
  f <- if(tp=="OR") y~cl+age3+sex+cohort+latest_per_01 else Surv(followup_years,y)~cl+age3+sex+strata(cohort)+latest_per_01
  for(a in c("Linear","Spline")){
   g <- if(a=="Linear")f else update(f,.~.-latest_per_01+ns(latest_per_01,3))
   res[[paste(tp,gr,a)]] <- fit(z,g,tp,paste0("cl",gr),gr,a,NA)
  }
  cp <- z[as.character(cl)%in%c(gr,"G2")]
  cp[,exposed:=as.integer(cl==gr)]
  bins <- cp[,.(n_target=sum(exposed),n_ref=sum(!exposed)),by=.(stratum)]
  h <- if(tp=="OR") y~exposed+age3+sex+latest_per_01+stratum else Surv(followup_years,y)~exposed+age3+sex+latest_per_01+strata(stratum)
  for(t0 in c(10,20,30)){
    subd <- droplevels(cp[stratum%in%bins[n_target>=t0&n_ref>=t0]$stratum])
    stopifnot(nrow(subd[,.(ev=sum(y)),by=exposed])==2L,min(subd[,.(ev=sum(y)),by=exposed]$ev)>=10)
    res[[paste(tp,gr,t0)]] <- fit(subd,h,tp,"exposed",gr,"Bands",t0)
  }
 }
}
z1 <- rbindlist(res)
w <- fread(file.path(out,"within_support.csv"))
r <- fread(file.path(out,"group_associations.csv"))[solution=="G"]
stopifnot(max(abs(merge(z1[min_per_side==20],w,by.x=c("measure","target"),by.y=c("measure","group"))[,ratio.x-ratio.y]))<1e-6,
          max(abs(merge(z1[is.na(min_per_side)],r,by.x=c("measure","target","adjustment"),by.y=c("measure","group","adjustment"))[,ratio.x-ratio.y]))<1e-6)
wd(z1,"group_inference")
print(z1[target=="G4"])
