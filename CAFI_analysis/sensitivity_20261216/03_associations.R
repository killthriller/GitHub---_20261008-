# Use the allocations frozen in 02_select.R before reading mortality data.
sd <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(sd,"config.R"))
suppressPackageStartupMessages({library(data.table);library(survival);library(splines);library(mclust)})
lock <- readRDS(file.path(cache,"assignment_lock.rds"))
aud <- as.data.table(rd("results/四队列轨迹生存分析_20260926/data/landmark_survival_audit.rds"))
ss <- fread(loc("results/四队列轨迹生存分析_20260926/data/conventional_24month_analysis.csv"),showProgress=FALSE)
v <- as.data.table(rd("data/landmark_three_wave.rds"))
stopifnot(setequal(v$id,lock$ids),setequal(v$id,aud$id),!anyDuplicated(aud$id),!anyDuplicated(ss$id),!anyDuplicated(v$id))
v <- v[match(lock$ids,id)]
aud <- aud[match(lock$ids,id)]
stopifnot(all(as.character(aud$trajectory)==paste0("G",lock$orig)),all(abs(v$latest_CAFI-aud$latest_CAFI)<1e-7),
         all(ss$trajectory==as.character(aud$trajectory[match(ss$id,aud$id)])))
dd <- aud[!is.na(outcome)]
stopifnot(nrow(dd)==58564L,nrow(ss)==44249L,sum(ss$event)==2376L,sum(dd$outcome)==3443L)
dd[,y:=as.integer(outcome)];ss[,y:=as.integer(event)]
flow <- aud[!is.na(outcome) & cohort!="CHARLS",.(known=.N,no_date_alive=sum(!conventional_eligible & outcome==0),no_year_dead=sum(!conventional_eligible&outcome==1&is.na(death_year)),year_only_dead=sum(!conventional_eligible&outcome==1&!is.na(death_year)&is.na(death_month)),same_month_dead=sum(death_same_landmark_month,na.rm=TRUE),dated=sum(conventional_eligible),dated_deaths=sum(conventional_eligible & outcome==1),later_deaths=sum(conventional_eligible & outcome==1 & followup_years>2,na.rm=TRUE)),by=cohort]
flow[,death24:=dated_deaths-later_deaths]
stopifnot(sum(flow$death24)==2376L,all(flow$known-flow$dated==flow$no_year_dead+flow$no_date_alive+flow$year_only_dead+flow$same_month_dead))
wd(flow,"dated_flow")
wald <- function(m,prefix="^cl"){
 ix <- grep(prefix,names(coef(m)))
 b <- coef(m)[ix]; se <- sqrt(diag(vcov(m))[ix])
 stopifnot(all(is.finite(b)),all(is.finite(se)))
 data.frame(group=sub(prefix,"",names(b)),ratio=exp(b),lower=exp(b-qnorm(.975)*se),upper=exp(b+qnorm(.975)*se),p=2*pnorm(-abs(b/se)),row.names=NULL)
}
sets <- list(OR=dd,HR=ss)
newgroup <- list()
comparisons <- list()
outdist <- obinned <- common <- byband <- list()
for(key in c("G","E4","E5","E6","V6")){
 cls <- if(key=="G") lock$orig else lock$solution[[key]]$cls
 lab <- if(key=="G")paste0("G",cls) else paste0(key,".",cls)
 ref <- names(sort(table(lab),decreasing=TRUE))[1]
 v[,allocation:=lab]
 newgroup[[key]] <- v[,.(solution=key,ref=ref,n=.N,known=sum(!is.na(outcome)),deaths=sum(outcome==1,na.rm=TRUE),
    visit1=mean(CAFI1),visit2=mean(CAFI2),visit3=mean(CAFI3),mean_slope=mean(slope)),by=allocation][order(mean_slope)]
 for(tp in names(sets)){
   z <- copy(sets[[tp]])
   z[,cl:=relevel(factor(lab[match(id,v$id)]),ref)]
   stopifnot(!anyNA(z$cl))
   a <- if(tp=="OR")glm(y~cl+age3+sex+cohort+latest_per_01,z,family=binomial()) else coxph(Surv(followup_years,y)~cl+age3+sex+strata(cohort)+latest_per_01,z,ties="efron")
   a3 <- update(a,. ~ . - latest_per_01 + ns(latest_per_01,df=3))
   stopifnot(if(tp=="OR") nobs(a)==nrow(z)&&nobs(a3)==nrow(z) else a$n==nrow(z)&&a3$n==nrow(z))
   for(typ in c("Linear","Spline")){
     est <- as.data.table(wald(if(typ=="Linear")a else a3))
     obs <- z[,.(n=.N,events=sum(y)),by=.(group=as.character(cl))]
     est <- merge(est,obs,by="group")
     comparisons[[paste(key,tp,typ)]] <- cbind(solution=key,measure=tp,adjustment=typ,reference=ref,est)
   }
   if(key!="G")next
   # Width 0.05, left-inclusive with 1 in last interval. Remove floating point boundary noise.
   z[,band:=pmin(19L,as.integer(floor(latest_CAFI*20+1e-10)))]
   z[,stratum:=interaction(cohort,band,drop=TRUE)]
   for(co in c("Pooled",unique(as.character(z$cohort)))){
    f <- if(co=="Pooled")z else z[cohort==co]
    q <- as.numeric(quantile(f[cl=="G2"]$latest_CAFI,.99))
    outdist[[paste(tp,co)]] <- f[,.(measure=tp,cohort=co,n=.N,events=sum(y),p025=quantile(latest_CAFI,.025),q1=quantile(latest_CAFI,.25),median=median(latest_CAFI),q3=quantile(latest_CAFI,.75),p975=quantile(latest_CAFI,.975),G2_p99=q,above_G2_p99=sum(latest_CAFI>q),fraction_above=mean(latest_CAFI>q)),by=.(group=cl)][order(group)]
   }
   obinned[[tp]] <- z[,.(participants=.N,events=sum(y)),by=.(measure=rep(tp,nrow(z)),cohort,band,group=cl)]
   for(gr in c("G1","G3","G4")){
    cp <- z[as.character(cl)%in%c(gr,"G2")]
    cp[,exposed:=as.integer(cl==gr)]
    bins <- cp[,.(n_target=sum(exposed),n_ref=sum(!exposed)),by=.(stratum,cohort,band)]
    bins[,use:=n_target>=20&n_ref>=20]
    byband[[paste(tp,gr)]] <- cbind(measure=tp,group=gr,bins[use==TRUE,.(cohort,band,n_target,n_ref)])
    subd <- droplevels(cp[stratum%in%bins[use==TRUE]$stratum])
    tab <- subd[,.(persons=.N,deaths=sum(y)),by=exposed]
    fit0 <- data.frame(group=gr,ratio=NA,lower=NA,upper=NA,p=NA)
    if(nrow(tab)==2L && min(tab$deaths)>=10L) {
      fm <- if(tp=="OR")glm(y ~ exposed+age3+sex+latest_per_01+stratum,data=subd,family=binomial()) else coxph(Surv(followup_years,y)~exposed+age3+sex+latest_per_01+strata(stratum),data=subd,ties="efron")
      if(tp=="OR") stopifnot(nobs(fm)==nrow(subd),fm$converged,all(is.finite(coef(fm)))) else stopifnot(fm$n==nrow(subd),fm$nevent==sum(subd$y))
      fit0 <- wald(fm,"^exposed"); fit0$group <- gr
    }
    common[[paste(tp,gr)]] <- cbind(measure=tp,reference="G2",fit0,bands=sum(bins$use),cohorts=length(unique(subd$cohort)),target_all=sum(cp$exposed),target_kept=sum(subd$exposed),target_events=sum(subd$exposed*subd$y),ref_all=sum(!cp$exposed),ref_kept=sum(!subd$exposed),ref_events=sum((!subd$exposed)*subd$y))
   }
 }
}
wd(rbindlist(newgroup),"alternative_groups")
wd(rbindlist(comparisons),"group_associations")
wd(rbindlist(outdist),"latest_distribution")
wd(rbindlist(byband),"retained_bands")
wd(rbindlist(common),"within_support")
btab <- rbindlist(obinned)
btab[,c("lower","upper"):=list(band*.05,(band+1L)*.05)]
# Do not publish sparse cell-specific event profiles.
btab[,events:=ifelse(participants<5|events<5|(participants-events)<5,NA_integer_,as.integer(events))]
wd(btab[order(measure,cohort,band,group)],"latest_bands")
print(rbindlist(newgroup));print(rbindlist(common))
print(rbindlist(comparisons)[measure=="OR"&adjustment=="Linear"])
