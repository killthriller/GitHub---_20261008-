# 原主脚本 725–1146 行逐块修订：原 CAFI 趋势、性别描述、混合模型及斜率图。
# 起点：source_backup 中最初原主脚本；本节没有调用前两个修改版。
# 保留原 group_by/summarise/ggplot/lmer/emtrends 工作顺序与原图表标识。
# 修订：仅有效活访谈、实际访谈时间、基线年龄、同模型性别对比与 Holm 校正。
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(ggplot2); library(lme4); library(lmerTest); library(emmeans)})
revision_root <- normalizePath(Sys.getenv('CAFI_REVISION_ROOT', unset = getwd()), mustWork = TRUE)
stopifnot(file.exists(file.path(revision_root, 'code/data_helpers.R')))
long_dir <- file.path(revision_root, 'results', 'longitudinal')
long_fig <- file.path(long_dir, 'figures')
dir.create(long_fig, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(revision_root, 'models', 'longitudinal'), recursive = TRUE, showWarnings = FALSE)
long_write <- function(x, name) write.csv(x, file.path(long_dir, name), row.names = FALSE, na = '')
long_save <- function(p, name, width = 10, height = 6) {
  ggsave(file.path(long_fig, paste0(name, '.png')), p, width = width, height = height, dpi = 300, bg = 'white')
  ggsave(file.path(long_fig, paste0(name, '.pdf')), p, width = width, height = height, device = grDevices::pdf, bg = 'white', useDingbats = FALSE)
}
# 等待上游明确交付并锁定输入，文件存在本身不表示定稿。
ready_path <- file.path(revision_root,'verification','DATA_READY.json')
stopifnot(file.exists(ready_path))
ready <- jsonlite::fromJSON(ready_path)
stopifnot(identical(ready$status,'ready'))
input_manifest <- ready$files
input_manifest$sha256_at_start <- vapply(input_manifest$path,function(p) digest::digest(file=file.path(revision_root,p),algo='sha256'),character(1))
stopifnot(all(input_manifest$sha256==input_manifest$sha256_at_start))
all_data <- readRDS(file.path(revision_root, 'data', 'harmonised_long.rds'))
stopifnot(all(c('id','cohort','wave_index','age','sex','interview_time','CAFI','observed_visit') %in% names(all_data)))
stopifnot(!anyDuplicated(all_data[c('id','wave_index')]))
all_data <- all_data %>% dplyr::mutate(gender_en = factor(as.character(sex), levels = c('Female','Male')), country = cohort)
valid_data <- all_data %>% dplyr::filter(observed_visit, !cumulative_conflict, is.finite(CAFI))
cohort_colors <- c(CHARLS = '#E41A1C', HRS = '#377EB8', SHARE = '#4DAF4A', KLoSA = '#984EA3', ELSA = '#C8892C')
sex_colors <- c(Female = '#E63946', Male = '#2E86AB')
# 原 725–828：各队列实际在世测量的均值和区间；分母为有效评分人数。
cafi_trend <- valid_data %>% dplyr::group_by(country, wave_index) %>%
  dplyr::summarise(year = median(interview_time, na.rm = TRUE), N = dplyr::n(), CAFI_mean = mean(CAFI), CAFI_sd = sd(CAFI),
                   CAFI_se = CAFI_sd/sqrt(N), CAFI_lower = CAFI_mean-1.96*CAFI_se, CAFI_upper = CAFI_mean+1.96*CAFI_se,
                   .groups = 'drop') %>% dplyr::arrange(country, wave_index)
# 如果访谈年份缺失，仅绘图用名义年份；模型不使用替代时间。
nominal_years <- all_data %>% dplyr::group_by(country, wave_index) %>% dplyr::summarise(nominal_year = median(year, na.rm=TRUE), .groups='drop')
cafi_trend <- dplyr::left_join(cafi_trend, nominal_years, by=c('country','wave_index')) %>% dplyr::mutate(plot_year = ifelse(is.finite(year),year,nominal_year))
p1 <- ggplot(cafi_trend, aes(x=plot_year,y=CAFI_mean,color=country,group=country)) +
  geom_ribbon(aes(ymin=CAFI_lower,ymax=CAFI_upper,fill=country), alpha=.16,color=NA) + geom_line(linewidth=1.1)+geom_point(size=2.5)+
  scale_color_manual(values=cohort_colors)+scale_fill_manual(values=cohort_colors)+
  labs(title='CAFI across observed living visits',x='Median interview year',y='Mean CAFI',color='Cohort',fill='Cohort',
       caption='95% confidence intervals; visit samples vary. ELSA is descriptive only.\nDifferent item availability and attrition limit direct comparisons between cohorts.')+
  theme_minimal(base_size=12)+theme(legend.position='bottom',panel.grid.minor=element_blank())
long_save(p1,'CAFI_Frailty_Trend_Line',11,7)
long_save(p1+facet_wrap(~country,ncol=3,scales='free_x')+theme(legend.position='none'),'CAFI_Frailty_Trend_Facet',12,7)
p_bar <- ggplot(cafi_trend,aes(factor(wave_index),CAFI_mean,fill=country))+geom_col(width=.65)+
  geom_errorbar(aes(ymin=CAFI_lower,ymax=CAFI_upper),width=.15)+facet_wrap(~country,ncol=3)+scale_fill_manual(values=cohort_colors)+
  labs(x='Analysis wave',y='Mean CAFI',title='Observed CAFI by wave',caption='95% confidence intervals; observed living visits only.')+
  theme_minimal(base_size=12)+theme(legend.position='none')
long_save(p_bar,'CAFI_Frailty_Trend_Bar',12,7)
long_write(cafi_trend,'CAFI_Frailty_Trend_Data.csv')
cafi_summary <- cafi_trend %>% dplyr::group_by(country) %>% dplyr::summarise(Start_Frailty=first(CAFI_mean),End_Frailty=last(CAFI_mean),Change=End_Frailty-Start_Frailty,.groups='drop')
long_write(cafi_summary,'CAFI_Frailty_Trend_Summary.csv')
# 原 831–973：保留分面/合并性别图，改为统一 95% CI，不混用 SE。
df_summary <- valid_data %>% dplyr::filter(!is.na(gender_en)) %>% dplyr::group_by(country,wave_index,gender_en) %>%
  dplyr::summarise(year=median(interview_time,na.rm=TRUE),mean_cafi=mean(CAFI),se_cafi=sd(CAFI)/sqrt(dplyr::n()),n=dplyr::n(),.groups='drop') %>%
  dplyr::filter(n>=10) %>% dplyr::left_join(nominal_years,by=c('country','wave_index')) %>% dplyr::mutate(plot_year=ifelse(is.finite(year),year,nominal_year))
p_faceted <- ggplot(df_summary,aes(plot_year,mean_cafi,color=gender_en,group=gender_en))+geom_line(linewidth=1)+geom_point(size=2)+
  geom_errorbar(aes(ymin=mean_cafi-1.96*se_cafi,ymax=mean_cafi+1.96*se_cafi),width=.15)+facet_wrap(~country,ncol=3,scales='free_x')+
  scale_color_manual(values=sex_colors)+labs(x='Median interview year',y='Mean CAFI',color='Sex',title='CAFI by sex and cohort',subtitle='Observed living visits; 95% confidence intervals')+
  theme_minimal(base_size=12)+theme(legend.position='bottom',panel.grid.minor=element_blank())
long_save(p_faceted,'CAFI_by_gender_year_faceted',12,7)
p_combined <- ggplot(df_summary,aes(plot_year,mean_cafi,color=country,linetype=gender_en,shape=gender_en,group=interaction(country,gender_en)))+
  geom_line(linewidth=.9)+geom_point(size=2)+geom_errorbar(aes(ymin=mean_cafi-1.96*se_cafi,ymax=mean_cafi+1.96*se_cafi),width=.12,alpha=.5)+
  scale_color_manual(values=cohort_colors)+scale_linetype_manual(values=c(Female='dashed',Male='solid'))+scale_shape_manual(values=c(Female=1,Male=16))+
  labs(x='Median interview year',y='Mean CAFI',color='Cohort',linetype='Sex',shape='Sex',title='CAFI trends by sex and cohort')+theme_minimal(base_size=12)+theme(legend.position='bottom')
long_save(p_combined,'CAFI_by_gender_year_combined_optimized',12,7)
long_write(df_summary,'CAFI_by_gender_year_Data.csv')
# 原 975–1039：随机截距保持不变；采用个人基线时间和年龄，四个主要队列。
baseline_cov <- all_data %>% dplyr::filter(wave_index==1) %>% dplyr::select(id,baseline_age=age,baseline_time=interview_time)
model_data <- valid_data %>% dplyr::filter(cohort %in% c('CHARLS','HRS','SHARE','KLoSA')) %>%
  dplyr::left_join(baseline_cov,by='id') %>% dplyr::mutate(time=interview_time-baseline_time,country=factor(country,levels=c('CHARLS','HRS','SHARE','KLoSA')),
    baseline_age_c=baseline_age-65) %>% dplyr::filter(is.finite(time),time>=0,!cumulative_time_conflict,is.finite(baseline_age_c),!is.na(gender_en))
model_full <- lmerTest::lmer(CAFI ~ time*country*gender_en + baseline_age_c + time:baseline_age_c + (1|id), data=model_data, REML=FALSE)
anova_full <- as.data.frame(anova(model_full,type=3)); anova_full$term <- rownames(anova_full)
long_write(anova_full,'LMM_CAFI_3way_interaction.csv')
fx <- as.data.frame(coef(summary(model_full))); fx$term <- rownames(fx); long_write(fx,'LMM_fixed_effects.csv')
saveRDS(model_full,file.path(revision_root,'models','longitudinal','LMM_CAFI_full_model.rds'))
# 原条件式事后分层改为四队列预先指定的同模型性别差值；直接保留协方差。
trends <- emmeans::emtrends(model_full,~gender_en|country,var='time',at=list(baseline_age_c=0),lmer.df='asymptotic')
slope_all <- as.data.frame(summary(trends,infer=c(TRUE,TRUE)))
slope_diff <- as.data.frame(summary(emmeans::contrast(trends,method=list('Male - Female'=c(-1,1)),adjust='none'),infer=c(TRUE,TRUE)))
slope_diff$p_holm <- p.adjust(slope_diff$p.value,method='holm')
long_write(slope_all,'LMM_sex_slopes.csv'); long_write(slope_diff,'LMM_gender_diff_slope.csv')
# 原 1051–1072：预测均值用个人经过时间，年龄固定为65岁；不解释为各国总体标准化平均。
newdata <- expand.grid(country=levels(model_data$country),gender_en=c('Female','Male'),time=seq(0,6,length.out=31),baseline_age_c=0)
newdata$country <- factor(newdata$country,levels=levels(model_data$country));newdata$gender_en <- factor(newdata$gender_en,levels=c('Female','Male'))
newdata$pred <- predict(model_full,newdata=newdata,re.form=NA)
p <- ggplot(newdata,aes(time,pred,color=gender_en,linetype=gender_en))+geom_line(linewidth=1)+facet_wrap(~country)+
  scale_color_manual(values=sex_colors)+labs(x='Years from baseline',y='Predicted CAFI',color='Sex',linetype='Sex',title='Adjusted CAFI trajectories',subtitle='Baseline age 65; fixed-effects predictions')+theme_minimal(base_size=12)
long_save(p,'predicted_CAFI',10,6);long_write(newdata,'LMM_predicted_CAFI.csv')
# 原 1074–1146：男女斜率图和差值图。
p_slope <- ggplot(slope_all,aes(gender_en,time.trend,color=gender_en))+geom_point(size=3)+geom_errorbar(aes(ymin=asymp.LCL,ymax=asymp.UCL),width=.15)+
  facet_wrap(~country)+geom_hline(yintercept=0,linetype='dashed',color='gray50')+scale_color_manual(values=sex_colors,guide='none')+
  labs(x='Sex',y='Annual CAFI change (95% CI)',title='Adjusted annual CAFI change')+theme_minimal(base_size=12)
long_save(p_slope,'LMM_slope_forest',9,6)
p_diff <- ggplot(slope_diff,aes(country,estimate))+geom_point(size=3,color='#2E86AB')+geom_errorbar(aes(ymin=asymp.LCL,ymax=asymp.UCL),width=.15)+
  geom_hline(yintercept=0,linetype='dashed')+labs(x='Cohort',y='Male - Female annual change (95% CI)',title='Sex difference in annual CAFI change',subtitle='Four contrasts; Holm-adjusted P values are reported in the table')+theme_minimal(base_size=12)
long_save(p_diff,'LMM_gender_diff_slope',10,6)
conv <- model_full@optinfo$conv$lme4$messages
long_write(data.frame(n_observations=nrow(model_data),n_people=dplyr::n_distinct(model_data$id),singular=lme4::isSingular(model_full),
  rmse=sqrt(mean(residuals(model_full)^2)),fitted_outside_0_1=sum(fitted(model_full)<0|fitted(model_full)>1),convergence_message=if(is.null(conv)) 'none' else paste(conv,collapse='; ')), 'LMM_diagnostics.csv')
long_write(valid_data %>% dplyr::group_by(cohort,wave_index) %>% dplyr::summarise(n=dplyr::n(),mean_items=mean(n_items),min_items=min(n_items),max_items=max(n_items),.groups='drop'), 'observed_item_counts.csv')
writeLines(c('原主脚本725–1146行沿用原章节逐块修订。','原均值图为在世已观察样本的描述，不能解释为总体国家排序。','ELSA仅描述；混合模型使用其余四队列。','CAFI为有界结局，线性混合模型是平均变化近似；死亡和失访仍可能造成信息性缺失。','性别差值用同一模型的协方差估计，四队列比较Holm校正。'),file.path(long_dir,'analysis_notes.txt'))
writeLines(capture.output(sessionInfo()),file.path(long_dir,'sessionInfo.txt'))
input_manifest$sha256_at_end <- vapply(input_manifest$path,function(p) digest::digest(file=file.path(revision_root,p),algo='sha256'),character(1))
input_manifest$unchanged <- input_manifest$sha256_at_start==input_manifest$sha256_at_end
stopifnot(all(input_manifest$unchanged))
write.csv(input_manifest,file.path(revision_root,'verification','longitudinal_input_hashes.csv'),row.names=FALSE)
cat('Longitudinal section completed: ',nrow(model_data),' measurements.\n',sep='')
