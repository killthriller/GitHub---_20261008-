options(stringsAsFactors = FALSE)
Sys.setenv(OMP_NUM_THREADS='2', OPENBLAS_NUM_THREADS='2')
suppressPackageStartupMessages(library(survival))
project <- normalizePath(Sys.getenv("CAFI_ORIGINAL_ROOT"),mustWork=TRUE)
out <- file.path(Sys.getenv('CAFI_REVISION_ROOT'),'results/四队列轨迹生存分析_20260926')
.libPaths(c(file.path(out,'_rlib'),.libPaths()))
write_table <- function(x,name) write.csv(x,file.path(out,'tables',name),row.names=FALSE,na='',fileEncoding='UTF-8')
all <- readRDS(file.path(out,'data/landmark_survival_audit.rds'))
factorize <- function(x) {
  x$trajectory <- factor(x$trajectory,levels=c('G2','G1','G3','G4'))
  x$cohort <- factor(x$cohort,levels=c('CHARLS','HRS','SHARE','KLoSA'))
  x$sex <- factor(x$sex,levels=c('Female','Male'))
  x
}
all <- factorize(all)
d <- droplevels(all[all$conventional_eligible,])
b <- all[!is.na(all$outcome),]
stopifnot(nrow(d)==44249L, sum(d$event)==2642L, nrow(b)==58564L)
# Source audit: SHARE uses an enriched all-wave tracker for global death dates.
# Long-tail ascertainment cannot be equated to the survivors' wave-7 interview window.
# Use the common supported 24-month exploratory horizon; retain the full-date inputs
# and earlier long-tail results separately for audit, not manuscript inference.
d$event <- as.integer(d$event==1 & d$followup_years<=2+1e-8)
d$followup_years <- pmin(d$followup_years,2)
stopifnot(sum(d$event)==2376L)
write.csv(d,file.path(out,'data/conventional_24month_analysis.csv'),row.names=FALSE,na='')
extract <- function(fit,model,scope,kind='cox') {
  z <- summary(fit)$coefficients
  be <- z[,1]; se <- z[,2]
  if(kind=='cox') se <- z[,'se(coef)']
  n <- if(kind=='cox') fit$n else nobs(fit)
  events <- if(kind=='cox') fit$nevent else sum(fit$y)
  data.frame(model=model,scope=scope,term=rownames(z),beta=be,se=se,
    estimate=exp(be),CI_low=exp(be-qnorm(.975)*se),CI_high=exp(be+qnorm(.975)*se),
    p_value=z[,ncol(z)],n=n,events=events,row.names=NULL)
}
cox_rows <- or_rows <- ph_rows <- list(); cox_models <- or_models <- list()
for(scope in c('HRS','SHARE','KLoSA','Pooled')) {
  z <- if(scope=='Pooled') d else droplevels(d[d$cohort==scope,])
  for(model in c('M1','M2')) {
    rhs <- 'trajectory + age3 + sex'
    if(model=='M2') rhs <- paste(rhs,'+ latest_per_01')
    if(scope=='Pooled') rhs <- paste(rhs,'+ strata(cohort)')
    fit <- coxph(as.formula(paste('Surv(followup_years,event) ~',rhs)),data=z,
                 ties='efron',x=TRUE,model=TRUE)
    key <- paste(scope,model,sep='_'); cox_models[[key]] <- fit
    cox_rows[[key]] <- extract(fit,model,scope)
    ph <- cox.zph(fit,terms=TRUE,global=TRUE)
    ph_rows[[key]] <- data.frame(model=model,scope=scope,term=rownames(ph$table),
      chisq=ph$table[,'chisq'],df=ph$table[,'df'],p_value=ph$table[,'p'],row.names=NULL)
    if(scope=='Pooled') {
      pdf(file.path(out,'figures',paste0('Cox_PH_diagnostics_',model,'.pdf')),width=10,height=8)
      par(mfrow=c(2,2)); plot(ph); dev.off()
    }
  }
}
for(scope in c('CHARLS','HRS','SHARE','KLoSA','Pooled')) {
  z <- if(scope=='Pooled') b else droplevels(b[b$cohort==scope,])
  for(model in c('M1','M2')) {
    rhs <- 'trajectory + age3 + sex'
    if(model=='M2') rhs <- paste(rhs,'+ latest_per_01')
    if(scope=='Pooled') rhs <- paste(rhs,'+ cohort')
    fit <- glm(as.formula(paste('outcome ~',rhs)),family=binomial(),data=z)
    key<-paste(scope,model,sep='_');or_models[[key]]<-fit
    or_rows[[key]]<-extract(fit,model,scope,kind='logistic')
  }
}
write_table(do.call(rbind,cox_rows),'cox_HR.csv')
write_table(do.call(rbind,or_rows),'logistic_OR.csv')
write_table(do.call(rbind,ph_rows),'Cox_PH_checks.csv')
saveRDS(cox_models,file.path(out,'data/conventional_cox_models.rds'))
saveRDS(or_models,file.path(out,'data/four_cohort_logistic_models.rds'))

# Fixed 24-month sensitivity is prespecified for comparison with the older output;
# it is never used to force unknown CHARLS events into a two-year endpoint.
d24 <- d
d24$event <- as.integer(d$event==1 & d$followup_years<=2+1e-8)
d24$followup_years <- pmin(d$followup_years,2)
stopifnot(sum(d24$event)==2376L)
hr24<-ph24<-list()
for(model in c('M1','M2')) {
  rhs<-'trajectory + age3 + sex + strata(cohort)'
  if(model=='M2')rhs<-paste(rhs,'+ latest_per_01')
  fit<-coxph(as.formula(paste('Surv(followup_years,event) ~',rhs)),data=d24,ties='efron',x=TRUE)
  hr24[[model]]<-extract(fit,model,'Pooled')
  ph<-cox.zph(fit)
  ph24[[model]]<-data.frame(model=model,term=rownames(ph$table),p_value=ph$table[,'p'])
}
write_table(do.call(rbind,hr24),'Cox_24month_sensitivity.csv')
write_table(do.call(rbind,ph24),'Cox_24month_PH_checks.csv')

# KM describes the selected observed-date population through 24 months.
# A cohort's latest surviving interview is never used as the death ascertainment boundary.
curve_rows <- risk_rows <- km_summary <- list()
for(scope in c('HRS','SHARE','KLoSA','Pooled')) {
  z <- if(scope=='Pooled') d else d[d$cohort==scope,]
  for(g in paste0('G',1:4)) {
    zz <- z[z$trajectory==g,]
    fit <- survfit(Surv(followup_years,event)~1,data=zz,conf.type='log-log')
    key <- paste(scope,g,sep='_')
    curve_rows[[key]]<-data.frame(scope=scope,trajectory=g,
      time=c(0,fit$time),survival=c(1,fit$surv),lower=c(1,fit$lower),upper=c(1,fit$upper),
      n_risk=c(nrow(zz),fit$n.risk),n_event=c(0,fit$n.event))
    times <- seq(0,ceiling(max(z$followup_years)*2)/2,by=.5)
    risk_rows[[key]]<-data.frame(scope=scope,trajectory=g,time=times,
      n_risk=vapply(times,function(t)sum(zz$followup_years>=t-1e-8),integer(1)))
    km_summary[[key]]<-data.frame(scope=scope,trajectory=g,n=nrow(zz),deaths=sum(zz$event),
      median_observed_time=median(zz$followup_years),max_time=max(zz$followup_years))
  }
}
write_table(do.call(rbind,curve_rows),'KM_curves.csv')
write_table(do.call(rbind,risk_rows),'KM_risk.csv')
write_table(do.call(rbind,km_summary),'KM_group_summary.csv')

# Prespecified 0-1 and 1-2-year effects address nonconstant hazards within 24 months.
# Age, sex and (in M2) latest CAFI effects are also allowed to differ by period.
sp <- survSplit(Surv(followup_years,event)~.,data=d,cut=1,episode='period',
                start='start',id='split_record')
period_names <- c('0-1 year','1-2 years')
tvrows <- list(); tvmodels <- list()
for(model in c('M1','M2')) {
  terms <- character()
  for(k in 1:2) {
    for(g in c('G1','G3','G4')) {
      nm<-paste0('trajectory',g,'_p',k);sp[[nm]]<-as.integer(sp$trajectory==g & sp$period==k);terms<-c(terms,nm)
    }
    for(v in c('age','male',if(model=='M2')'cafi')) {
      nm<-paste0(v,'_p',k)
      base<-switch(v,age=(sp$age3-70)/10,male=as.integer(sp$sex=='Male'),cafi=sp$latest_per_01)
      sp[[nm]]<-base*as.integer(sp$period==k);terms<-c(terms,nm)
    }
  }
  f<-as.formula(paste('Surv(start,followup_years,event) ~',paste(terms,collapse=' + '),'+ strata(cohort,period)'))
  fit<-coxph(f,data=sp,ties='efron',x=TRUE)
  tvmodels[[model]]<-fit
  tab<-extract(fit,model,'Pooled')
  tab$period<-period_names[as.integer(sub('.*_p','',tab$term))]
  tvrows[[model]]<-tab
}
write_table(do.call(rbind,tvrows),'Cox_period_specific_HR.csv')
write_table(aggregate(event~period+trajectory,data=sp,FUN=sum),'Cox_period_events.csv')
saveRDS(tvmodels,file.path(out,'data/cox_period_specific_models.rds'))

# Unverified CHARLS date-imputation sensitivity excluded from the review package.

# Prespecified age-shape check; original score and group assignments are unchanged.
age_checks<-list()
for(model in c('M1','M2')) {
  rhs<-'trajectory + splines::ns(age3,df=3) + sex + strata(cohort)'
  if(model=='M2')rhs<-paste(rhs,'+ latest_per_01')
  fit<-coxph(as.formula(paste('Surv(followup_years,event) ~',rhs)),data=d,ties='efron')
  age_checks[[model]]<-extract(fit,model,'Pooled')
}
write_table(do.call(rbind,age_checks),'Cox_age_spline_sensitivity.csv')
writeLines(capture.output(sessionInfo()),file.path(out,'verification/conventional_sessionInfo.txt'))
cat('Three-cohort dated KM/Cox N=',nrow(d),' deaths=',sum(d$event),'\n')
cat('Four-cohort binary outcome N=',nrow(b),' deaths=',sum(b$outcome),'\n')
print(do.call(rbind,ph_rows)[do.call(rbind,ph_rows)$scope=='Pooled',])
