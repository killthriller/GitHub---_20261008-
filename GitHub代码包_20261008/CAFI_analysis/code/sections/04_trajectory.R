# 原主脚本 1148–1435 行逐块修订：个体 lm 系数 -> mclust 的两步思路保留。
# 起点为 source_backup 中的最初原脚本；不调用或读取前两版代码、结果。
# 核心改动：前三轮实际活访谈构建暴露，第三轮后第四轮二分类死亡；不虚构死亡时间。
suppressPackageStartupMessages({library(dplyr);library(tidyr);library(ggplot2);library(mclust);library(pROC)})
revision_root <- normalizePath(Sys.getenv('CAFI_REVISION_ROOT',unset=getwd()),mustWork=TRUE)
stopifnot(file.exists(file.path(revision_root, 'code/data_helpers.R')))
traj_dir <- file.path(revision_root,'results','trajectory');traj_fig <- file.path(traj_dir,'figures')
dir.create(traj_fig,recursive=TRUE,showWarnings=FALSE)
traj_model <- file.path(revision_root,'models','trajectory');dir.create(traj_model,recursive=TRUE,showWarnings=FALSE)
traj_write <- function(x,name) write.csv(x,file.path(traj_dir,name),row.names=FALSE,na='')
traj_save <- function(p,name,width=10,height=6) {
  ggsave(file.path(traj_fig,paste0(name,'.png')),p,width=width,height=height,dpi=300,bg='white')
  ggsave(file.path(traj_fig,paste0(name,'.pdf')),p,width=width,height=height,device=grDevices::pdf,bg='white',useDingbats=FALSE)
}
# 等待上游明确交付并锁定输入，文件存在本身不表示定稿。
ready_path <- file.path(revision_root,'verification','DATA_READY.json')
stopifnot(file.exists(ready_path))
ready <- jsonlite::fromJSON(ready_path)
stopifnot(identical(ready$status,'ready'))
input_manifest <- ready$files
input_manifest$sha256_at_start <- vapply(input_manifest$path,function(p) digest::digest(file=file.path(revision_root,p),algo='sha256'),character(1))
stopifnot(all(input_manifest$sha256==input_manifest$sha256_at_start))
all_data <- readRDS(file.path(revision_root,'data','harmonised_long.rds'))
dictionary <- readRDS(file.path(revision_root,'data','dictionary.rds'))
main_cohorts <- c('CHARLS','HRS','SHARE','KLoSA')
item_columns <- dictionary$items
stopifnot(length(item_columns)==28L,all(item_columns %in% names(all_data)),!anyDuplicated(all_data[c('id','wave_index')]))
# 原 1157–1170：不再按非缺失行号产生0/2/4/6；要求最初三轮均有真实在世评分。
pre_landmark <- all_data %>% dplyr::filter(cohort %in% main_cohorts,wave_index %in% 1:3)
feasibility_raw <- pre_landmark %>% dplyr::group_by(id,cohort) %>%
 dplyr::summarise(n_valid=sum(observed_visit & !cumulative_conflict & !cumulative_time_conflict & is.finite(CAFI) & is.finite(interview_time)),.groups='drop')
keep_ids <- feasibility_raw$id[feasibility_raw$n_valid==3L]
data_long <- pre_landmark %>% dplyr::filter(id %in% keep_ids) %>% dplyr::arrange(id,wave_index)
wide <- data_long %>% dplyr::select(id,cohort,wave_index,CAFI,interview_time,age,sex,nextwave_outcome) %>%
 tidyr::pivot_wider(names_from=wave_index,values_from=c(CAFI,interview_time,age,sex,nextwave_outcome))
wide <- wide %>% dplyr::filter(interview_time_1 < interview_time_2,interview_time_2 < interview_time_3,is.finite(age_3),sex_3 %in% c('Female','Male'))
data_long <- data_long %>% dplyr::filter(id %in% wide$id) %>% dplyr::group_by(id) %>%
 dplyr::mutate(t=interview_time-interview_time[wave_index==1]) %>% dplyr::ungroup()
# 原 1172–1180：同样为每个个体拟合OLS，仅使用前三轮实际时间。
lm_coef <- data_long %>% dplyr::group_by(id) %>% dplyr::summarise(intercept=coef(lm(CAFI~t))[1],slope=coef(lm(CAFI~t))[2],.groups='drop')
landmark <- wide %>% dplyr::transmute(id,cohort,age3=age_3,sex=factor(sex_3,levels=c('Female','Male')),latest_CAFI=CAFI_3,
 CAFI1=CAFI_1,CAFI2=CAFI_2,CAFI3=CAFI_3,time1=interview_time_1,time2=interview_time_2,time3=interview_time_3,
 outcome=nextwave_outcome_3) %>% dplyr::left_join(lm_coef,by='id') %>%
 dplyr::mutate(cohort=factor(cohort,levels=main_cohorts),latest_per_01=latest_CAFI/.1,slope_per_005=slope/.05)
stopifnot(!anyDuplicated(landmark$id),all(is.finite(landmark$slope)),all(landmark$outcome %in% c(0,1) | is.na(landmark$outcome)))
# 原评分项目的三轮共同实测敏感性：每人使用三轮均观察到的相同原项目。
# 分母门槛基于该队列前三轮共可测目录，而非全队列固定减为18项。
avail <- dictionary$measurable_domains
stopifnot(all(c('cohort','wave_index','domain') %in% names(avail)))
common_columns <- lapply(main_cohorts,function(cc) {
 a <- avail[avail$cohort==cc & avail$wave_index %in% 1:3,]
 names(which(table(a$domain)==3L))
}); names(common_columns) <- main_cohorts
common_inventory <- do.call(rbind,lapply(main_cohorts,function(cc) data.frame(cohort=cc,item=common_columns[[cc]])))
traj_write(common_inventory,'three_wave_common_measurable_items.csv')
landmark$n_common_expected <- 0L;landmark$n_common_observed <- 0L
landmark$paired_CAFI1 <- landmark$paired_CAFI2 <- landmark$paired_CAFI3 <- NA_real_
landmark$same_observed_items <- FALSE
for (cc in main_cohorts) {
 ii <- which(as.character(landmark$cohort)==cc); ids <- landmark$id[ii]
 if(!length(ii)) next
 mats <- lapply(1:3,function(w) {
   d <- data_long[data_long$wave_index==w,];d <- d[match(ids,d$id),]
   stopifnot(identical(as.character(d$id),as.character(ids)))
   as.matrix(d[,item_columns,drop=FALSE])
 })
 shared <- Reduce('&',lapply(mats,is.finite))
 measured_common <- item_columns %in% common_columns[[cc]]
 shared[,!measured_common] <- FALSE
 nobs <- rowSums(shared); expected <- sum(measured_common)
 eligible <- expected>0 & nobs>=ceiling(.7*expected) & nobs>0
 landmark$n_common_expected[ii] <- expected; landmark$n_common_observed[ii] <- nobs
 for(w in 1:3) {
  m <- mats[[w]]; m[!shared] <- 0
  val <- rowSums(m)/pmax(1,nobs);val[!eligible] <- NA_real_
  landmark[[paste0('paired_CAFI',w)]][ii] <- val
 }
 landmark$same_observed_items[ii] <- rowSums(is.finite(mats[[1]]) != is.finite(mats[[2]]))==0L & rowSums(is.finite(mats[[2]]) != is.finite(mats[[3]]))==0L
}
# 三点OLS闭式表达，用于共同项目敏感性；与主分析lm方法核验一致。
slope3 <- function(y1,y2,y3,t1,t2,t3) {
 tx <- cbind(t1,t2,t3); yy <- cbind(y1,y2,y3)
 xx <- tx-rowMeans(tx); rowSums(xx*(yy-rowMeans(yy)))/rowSums(xx^2)
}
stopifnot(max(abs(slope3(landmark$CAFI1,landmark$CAFI2,landmark$CAFI3,landmark$time1,landmark$time2,landmark$time3)-landmark$slope))<1e-10)
landmark$paired_slope <- with(landmark,slope3(paired_CAFI1,paired_CAFI2,paired_CAFI3,time1,time2,time3))
saveRDS(landmark,file.path(revision_root,'data','landmark_three_wave.rds'))
traj_write(landmark,'landmark_three_wave.csv')
flow <- all_data %>% dplyr::filter(wave_index==1,cohort %in% main_cohorts) %>% dplyr::count(cohort,name='baseline_n') %>%
 dplyr::left_join(landmark %>% dplyr::group_by(cohort) %>% dplyr::summarise(three_wave_n=dplyr::n(),known_outcome=sum(!is.na(outcome)),deaths=sum(outcome==1,na.rm=TRUE),unknown_outcome=sum(is.na(outcome)),.groups='drop'),by='cohort')
traj_write(flow,'three_wave_feasibility.csv')
traj_write(landmark %>% dplyr::mutate(outcome_availability=ifelse(is.na(outcome),'unknown','known')) %>%
 dplyr::group_by(cohort,outcome_availability) %>% dplyr::summarise(n=dplyr::n(),mean_age3=mean(age3),female_fraction=mean(sex=='Female'),mean_first_CAFI=mean(CAFI1),mean_latest_CAFI=mean(CAFI3),mean_slope=mean(slope),.groups='drop'),'landmark_known_unknown_profile.csv')
cat('Trajectory landmark sample: ',nrow(landmark),'; known outcome: ',sum(!is.na(landmark$outcome)),'\n',sep='')
# 原 1214–1262死亡构建 / 1266–1338 KM：不把访谈年当死亡时间，也不对未知结局造0。
# 第三轮landmark至第四轮结果是二分类区间结局，以下以Logistic OR替代虚构Cox HR。
known <- landmark %>% dplyr::filter(!is.na(outcome))
or_table <- function(fit,analysis) {
 tab <- as.data.frame(coef(summary(fit)));term <- rownames(tab)
 data.frame(analysis=analysis,term=term,beta=tab[,1],se=tab[,2],OR=exp(tab[,1]),CI_low=exp(tab[,1]-qnorm(.975)*tab[,2]),
   CI_high=exp(tab[,1]+qnorm(.975)*tab[,2]),p_value=tab[,4],n=nobs(fit),deaths=sum(fit$y),converged=fit$converged)
}
fit_latest <- glm(outcome~latest_per_01+age3+sex+cohort,data=known,family=binomial())
fit_change <- glm(outcome~latest_per_01+slope_per_005+age3+sex+cohort,data=known,family=binomial())
stopifnot(fit_latest$converged,fit_change$converged,all(is.finite(coef(fit_latest))),all(is.finite(coef(fit_change))))
or_results <- rbind(or_table(fit_latest,'latest_score'),or_table(fit_change,'latest_score_plus_change'))
traj_write(or_results,'landmark_logistic_OR.csv')
saveRDS(list(latest=fit_latest,change=fit_change),file.path(traj_model,'landmark_fullsample_models.rds'))
# 敏感性1：相同原项目三轮重算；敏感性2：原有效项目观察掩码三轮完全一致。
sensitivity_status <- list()
for (sense in c('paired_original_items','identical_observed_items')) {
 dd <- if(sense=='paired_original_items') known %>% dplyr::filter(is.finite(paired_slope),is.finite(paired_CAFI3)) %>%
   dplyr::mutate(latest_per_01=paired_CAFI3/.1,slope_per_005=paired_slope/.05) else known %>% dplyr::filter(same_observed_items)
 composition <- dd %>% dplyr::group_by(cohort,.drop=FALSE) %>% dplyr::summarise(n=dplyr::n(),deaths=sum(outcome),survivors=sum(outcome==0),.groups='drop')
 traj_write(composition,paste0(sense,'_composition.csv'))
 enough <- nrow(composition)==4L && all(composition$deaths>=5 & composition$survivors>=5)
 status <- 'not_estimated_sparse_cohort_strata'
 if(enough) {
  fm <- glm(outcome~latest_per_01+slope_per_005+age3+sex+cohort,data=dd,family=binomial())
  if(fm$converged && all(is.finite(coef(fm)))) {
    or_results <- rbind(or_results,or_table(fm,sense));saveRDS(fm,file.path(traj_model,paste0(sense,'.rds')));status <- 'estimated'
  } else status <- 'not_estimated_model_nonconvergence'
 }
 sensitivity_status[[sense]] <- data.frame(analysis=sense,n=nrow(dd),deaths=sum(dd$outcome),status=status)
}
traj_write(or_results,'landmark_logistic_OR.csv');traj_write(dplyr::bind_rows(sensitivity_status),'landmark_sensitivity_status.csv')
# 独立预测增益检验：按cohort/outcome分层70/30，测试集不参与拟合或选择。
set.seed(42024)
stratum <- interaction(known$cohort,known$outcome,drop=TRUE)
train_idx <- unlist(lapply(split(seq_len(nrow(known)),stratum),function(ii) sample(ii,floor(.7*length(ii)))),use.names=FALSE)
train <- known[train_idx,];test <- known[-train_idx,]
train_latest <- glm(outcome~latest_per_01+age3+sex+cohort,data=train,family=binomial())
train_change <- glm(outcome~latest_per_01+slope_per_005+age3+sex+cohort,data=train,family=binomial())
test$p_latest <- as.numeric(predict(train_latest,test,type='response'));test$p_change <- as.numeric(predict(train_change,test,type='response'))
stopifnot(!any(train$id %in% test$id),all(is.finite(test$p_latest)),all(is.finite(test$p_change)))
auc_value <- function(y,p) as.numeric(pROC::auc(pROC::roc(y,p,levels=c(0,1),direction='<',quiet=TRUE)))
metrics <- data.frame(model=c('latest_score','latest_score_plus_change'),n=nrow(test),deaths=sum(test$outcome),
 AUC=c(auc_value(test$outcome,test$p_latest),auc_value(test$outcome,test$p_change)),
 Brier=c(mean((test$p_latest-test$outcome)^2),mean((test$p_change-test$outcome)^2)))
# 预先排序后用抽样权重计算含ties的配对AUC，避免每次bootstrap重新排序。
auc_plan <- function(p) {oo<-order(p); list(order=oo,tie=cumsum(c(TRUE,diff(p[oo])!=0)))}
weighted_auc <- function(y,weights,plan) {
 yy<-y[plan$order]; ww<-weights[plan$order];grp<-plan$tie
 pos<-as.numeric(rowsum(ww*(yy==1),grp,reorder=FALSE));neg<-as.numeric(rowsum(ww*(yy==0),grp,reorder=FALSE))
 sum(pos*(cumsum(neg)-.5*neg))/(sum(pos)*sum(neg))
}
p0<-auc_plan(test$p_latest);p1<-auc_plan(test$p_change);yy<-test$outcome
stopifnot(abs(weighted_auc(yy,rep(1,length(yy)),p0)-metrics$AUC[1])<1e-12)
# 有ties的独立小样本检查，确保bootstrap权重实现与直接重复样本AUC相同。
ty<-c(0,0,1,1,0,1);tp<-c(.1,.4,.4,.9,.9,.1);tw<-c(2,1,3,1,2,1);ti<-rep(seq_along(ty),tw)
stopifnot(abs(weighted_auc(ty,tw,auc_plan(tp))-auc_value(ty[ti],tp[ti]))<1e-12)
set.seed(20240924);cases<-which(yy==1);controls<-which(yy==0)
boot_delta<-replicate(1000,{
 ii<-c(sample(cases,length(cases),replace=TRUE),sample(controls,length(controls),replace=TRUE)); ww<-tabulate(ii,nbins=length(yy))
 weighted_auc(yy,ww,p1)-weighted_auc(yy,ww,p0)
})
paired <- data.frame(comparison='latest_score_plus_change minus latest_score',n=nrow(test),deaths=sum(yy),
 delta_auc=metrics$AUC[2]-metrics$AUC[1],CI_low=unname(quantile(boot_delta,.025)),CI_high=unname(quantile(boot_delta,.975)),
 bootstrap_replicates=1000,bootstrap='Outcome-stratified paired participant bootstrap; percentile 95% CI')
traj_write(metrics,'landmark_test_performance.csv');traj_write(paired,'landmark_incremental_auc.csv')
traj_write(data.frame(id=known$id,cohort=known$cohort,outcome=known$outcome,partition=ifelse(seq_len(nrow(known)) %in% train_idx,'train','test')),'landmark_prediction_partitions.csv')
traj_write(test %>% dplyr::select(id,cohort,outcome,p_latest,p_change),'landmark_test_predictions.csv')
saveRDS(list(train_models=list(latest=train_latest,change=train_change),test=test,delta_auc_bootstrap=boot_delta),file.path(traj_model,'landmark_prediction.rds'))
rocs <- list('Latest score'=pROC::roc(yy,test$p_latest,levels=c(0,1),direction='<',quiet=TRUE),'Latest score + change'=pROC::roc(yy,test$p_change,levels=c(0,1),direction='<',quiet=TRUE))
traj_save(pROC::ggroc(rocs,legacy.axes=TRUE)+geom_abline(slope=1,intercept=0,linetype='dashed',color='grey60')+
 labs(title='Third-wave landmark prediction',subtitle='Independent 30% test set',color='Model',x='False-positive rate',y='Sensitivity')+theme_minimal(base_size=12)+theme(legend.position='bottom'),'Trajectory_incremental_ROC',8,6)
# 原 1182–1212：保留截距/斜率高斯混合；暴露建模纳入第四轮未知者，不利用死亡选择分组。
# 1–6成分是预设候选集；上限选中不代表已证明全局最佳。
X <- as.matrix(landmark[,c('intercept','slope')]);rownames(X)<-landmark$id
mixture_status <- list()
for (model_name in c('VVV','EEE')) {
 cat('Exposure-only mclust ',model_name,' K=1:6 ...\n',sep='')
 set.seed(123)
 fit_mclust <- mclust::Mclust(X,G=1:6,modelNames=model_name,verbose=FALSE)
 saveRDS(fit_mclust,file.path(traj_model,paste0('mclust_',model_name,'.rds')))
 bic_values <- as.matrix(fit_mclust$BIC)
 bic_table <- data.frame(components=as.integer(rownames(bic_values)),BIC=as.numeric(bic_values[,model_name]),model=model_name)
 traj_write(bic_table,paste0('trajectory_BIC_',model_name,'.csv'))
 occupied <- sort(unique(fit_mclust$classification))
 class_params <- landmark %>% dplyr::mutate(class=fit_mclust$classification) %>% dplyr::group_by(class) %>%
   dplyr::summarise(mean_intercept=mean(intercept),mean_slope=mean(slope),n=dplyr::n(),.groups='drop') %>% dplyr::arrange(mean_slope) %>%
   dplyr::mutate(trajectory=paste0('G',seq_len(dplyr::n())))
 assignment <- class_params$trajectory[match(fit_mclust$classification,class_params$class)]
 post <- fit_mclust$z
 if(is.null(dim(post))) post <- matrix(post,ncol=1)
 assigned_probability <- apply(post,1,max)
 groups <- landmark %>% dplyr::mutate(trajectory=factor(assignment,levels=class_params$trajectory),classification_probability=assigned_probability)
 traj_write(groups %>% dplyr::select(id,cohort,trajectory,classification_probability),paste0('trajectory_assignments_',model_name,'.csv'))
 traj_desc <- groups %>% dplyr::group_by(trajectory) %>% dplyr::summarise(N=dplyr::n(),known_n=sum(!is.na(outcome)),Deaths=sum(outcome==1,na.rm=TRUE),
  Mortality_rate=100*sum(outcome==1,na.rm=TRUE)/sum(!is.na(outcome)),CAFI1=mean(CAFI1),CAFI2=mean(CAFI2),CAFI3=mean(CAFI3),mean_intercept=mean(intercept),mean_slope=mean(slope),
  mean_posterior=mean(classification_probability),fraction_posterior_below_06=mean(classification_probability<.6),.groups='drop')
 traj_write(traj_desc,paste0('Trajectory_summary_mclust_',model_name,'.csv'))
 if(model_name=='VVV') traj_write(traj_desc,'Trajectory_summary_mclust.csv')
 composition <- groups %>% dplyr::count(trajectory,cohort,name='n') %>% dplyr::group_by(trajectory) %>% dplyr::mutate(within_group_fraction=n/sum(n)) %>% dplyr::ungroup()
 traj_write(composition,paste0('trajectory_cohort_composition_',model_name,'.csv'))
 # 原 1424–1435摘要保留；死亡比例仅已知结局分母。
 trajectory_curve <- groups %>% dplyr::select(id,trajectory,CAFI1,CAFI2,CAFI3,time1,time2,time3) %>%
  tidyr::pivot_longer(c(CAFI1,CAFI2,CAFI3),names_to='wave_name',values_to='CAFI') %>%
  dplyr::mutate(wave_index=as.integer(sub('CAFI','',wave_name)),elapsed=ifelse(wave_index==1,0,ifelse(wave_index==2,time2-time1,time3-time1))) %>%
  dplyr::group_by(trajectory,wave_index) %>% dplyr::summarise(elapsed=mean(elapsed),mean_CAFI=mean(CAFI),se=sd(CAFI)/sqrt(dplyr::n()),.groups='drop')
 traj_write(trajectory_curve,paste0('trajectory_curve_data_',model_name,'.csv'))
 curve <- ggplot(trajectory_curve,aes(elapsed,mean_CAFI,color=trajectory,group=trajectory))+geom_line(linewidth=1.2)+geom_point(size=3)+
  geom_errorbar(aes(ymin=mean_CAFI-1.96*se,ymax=mean_CAFI+1.96*se),width=.07)+
  labs(title=paste0('Exploratory three-wave patterns (',model_name,')'),subtitle=paste0(fit_mclust$G,' mixture components; ',length(occupied),' occupied groups'),
   x='Mean years from first visit',y='Observed mean CAFI',color='Group',caption='Groups ordered by mean slope. Classification uncertainty and stability must be considered.\nFourth-wave mortality is not used to select components or assign groups.')+
  theme_minimal(base_size=12)+theme(legend.position='bottom')
 traj_save(curve,paste0('Trajectory_patterns_',model_name),10,7)
 traj_save(ggplot(bic_table,aes(components,BIC))+geom_line()+geom_point(size=2)+scale_x_continuous(breaks=1:6)+
   labs(x='Mixture components',y='BIC (higher is better)',title=paste('BIC by number of components:',model_name))+theme_minimal(base_size=12),paste0('Trajectory_BIC_',model_name),8,5)
 # 全样本探索组的调整OR不是独立测试预测评估，未计入分类不确定性。
 kg <- groups %>% dplyr::filter(!is.na(outcome))
 if(length(occupied)>1L) {
  group_model <- glm(outcome~trajectory+latest_per_01+age3+sex+cohort,data=kg,family=binomial())
  gt <- or_table(group_model,paste0('exploratory_',model_name));traj_write(gt,paste0('Trajectory_landmark_OR_',model_name,'.csv'))
  saveRDS(group_model,file.path(traj_model,paste0('trajectory_landmark_OR_',model_name,'.rds')))
  gp <- gt[grepl('^trajectory',gt$term),]
  gp$label <- sub('trajectory','',gp$term)
  forest <- ggplot(gp,aes(OR,reorder(label,OR)))+geom_vline(xintercept=1,linetype='dashed',color='grey50')+
   geom_errorbar(aes(xmin=CI_low,xmax=CI_high),orientation='y',width=.15)+geom_point(size=3,color='#E63946')+scale_x_log10()+
   labs(title=paste('Exploratory groups and later mortality:',model_name),subtitle=paste0('Reference ',class_params$trajectory[1],'; adjusted for latest CAFI, age, sex and cohort'),x='Odds ratio (95% CI)',y='Group',
    caption='Binary fourth-wave outcome; not a hazard ratio. Classification uncertainty is not incorporated.')+theme_minimal(base_size=12)
  traj_save(forest,paste0('Trajectory_landmark_OR_',model_name),10,6)
 }
 # 十个随机初值检查使用相同暴露及固定选中成分数；不依据死亡挑选种子。
 stability <- lapply(c(11L,29L,47L,83L,101L,137L,191L,233L,307L,401L),function(ss) {
   set.seed(ss)
   fs <- tryCatch(mclust::Mclust(X,G=fit_mclust$G,modelNames=model_name,verbose=FALSE),error=function(e)e)
   if(inherits(fs,'error')) return(data.frame(seed=ss,components=fit_mclust$G,occupied=NA_integer_,ARI=NA_real_,status=conditionMessage(fs)))
   data.frame(seed=ss,components=fs$G,occupied=length(unique(fs$classification)),ARI=mclust::adjustedRandIndex(fit_mclust$classification,fs$classification),status='fitted')
 })
 stability <- dplyr::bind_rows(stability);traj_write(stability,paste0('trajectory_seed_stability_',model_name,'.csv'))
 mixture_status[[model_name]] <- data.frame(model=model_name,selected_components=fit_mclust$G,occupied_groups=length(occupied),
   selected_candidate_upper_bound=fit_mclust$G==6L,mean_posterior=mean(assigned_probability),minimum_seed_ARI=min(stability$ARI,na.rm=TRUE),maximum_seed_ARI=max(stability$ARI,na.rm=TRUE),
   role='exploratory exposure-only intercept/slope mixture; not an independent-test predictor')
}
traj_write(dplyr::bind_rows(mixture_status),'trajectory_model_status.csv')
# 原 1266–1423 KM/Cox章节：历史文件保留，新版明确停止虚构随访时间。
traj_write(data.frame(original_analysis=c('Kaplan-Meier','Cox proportional hazards'),status='not_estimated',
 reason='Exact death and censoring dates are not established. Replaced by wave-3 landmark to wave-4 binary mortality; original files remain unchanged.'),'original_survival_analysis_status.csv')
writeLines(c('沿用最初原主脚本1148–1435行的OLS截距/斜率两步聚类思路，改为前三輪真实在世访谈。',
 '第3轮之前死亡者不进入landmark；仍保留于独立基线死亡预测样本。本分析仅适用于活到第3轮并有三次测量者。',
 '第四轮未知结局者保留用于暴露分组，关联和预测仅评价已知结局者，存在选择和失访偏倚。',
 '混合成分数与实际非空组数分别报告；BIC、posterior和10个种子ARI都须一起解释。不是潜在类别混合效应生长模型。',
 '分组关联未充分计入归组不确定性，不能宣称稳定临床亚型；不按死亡挑组数、标签或种子。',
 '独立测试仅检验连续三轮线性变化对最新评分的增益，不使用全样本混合分组作预测变量。',
 '原评分项目列表不改变；共同项目敏感性按个人三轮实测交集和队列三轮共可测原项目70%门槛。',
 '完全同项目观察掩码的敏感性如有队列死亡或存活少于5例则只报告样本构成，停止估计。',
 'OR为区间二分类结局关联，不是HR；不同队列随访间隔存在差异。'),file.path(traj_dir,'analysis_notes.txt'))
writeLines(capture.output(sessionInfo()),file.path(traj_dir,'sessionInfo.txt'))
input_manifest$sha256_at_end <- vapply(input_manifest$path,function(p) digest::digest(file=file.path(revision_root,p),algo='sha256'),character(1))
input_manifest$unchanged <- input_manifest$sha256_at_start==input_manifest$sha256_at_end
stopifnot(all(input_manifest$unchanged))
write.csv(input_manifest,file.path(revision_root,'verification','trajectory_input_hashes.csv'),row.names=FALSE)
cat('Trajectory section completed.\n')
