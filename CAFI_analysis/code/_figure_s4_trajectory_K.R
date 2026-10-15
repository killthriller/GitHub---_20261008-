# 原Figure S4的四联图结构：BIC、死亡比例、种子稳定性、关联森林图。
# 只读取本次三轮landmark结果；标签和组数来自数据，无预设三类结论。
REV<-normalizePath(Sys.getenv('CAFI_REVISION_ROOT',getwd()),mustWork=TRUE)
source(file.path(REV,'code/helpers/paths.R'));cafi_paths()
source(file.path(REV,'code/helpers/assert_final_data.R'));cafi_assert_final_data(REV)
suppressPackageStartupMessages({library(dplyr);library(tidyr);library(ggplot2);library(patchwork)})
folder<-'results/trajectory'
rd<-function(name)read.csv(file.path(folder,name),stringsAsFactors=FALSE)
bic<-rd('S5_trajectory_BIC_curve.csv');stability<-rd('S5_trajectory_seed_stability.csv')
mort<-bind_rows(lapply(c('VVV','EEE'),function(m)transform(rd(paste0('Trajectory_summary_mclust_',m,'.csv')),model=m)))
ors<-bind_rows(lapply(c('VVV','EEE'),function(m) {
 p<-paste0('Trajectory_landmark_OR_',m,'.csv')
 if(!file.exists(file.path(folder,p)))return(data.frame())
 transform(rd(p),model=m)
})) %>% filter(grepl('^trajectory',term))
pal<-c(VVV='#3B7DD8',EEE='#A23B72')
pa<-ggplot(bic,aes(components,BIC,colour=model))+geom_line()+geom_point(size=2)+
 scale_x_continuous(breaks=1:6)+scale_colour_manual(values=pal)+
 labs(x='Mixture components',y='BIC (higher is better)',tag='a',title='Exposure-only model selection')+theme_bw(base_size=10)
pb<-ggplot(mort,aes(trajectory,Mortality_rate,fill=model))+geom_col(width=.7)+
 facet_wrap(~model,scales='free_x')+scale_fill_manual(values=pal,guide='none')+
 labs(x='Groups ordered by mean slope',y='Fourth-wave mortality (%)',tag='b',title='Observed risk among known outcomes')+theme_bw(base_size=10)
pc<-ggplot(stability,aes(factor(seed),ARI,colour=model,group=model))+geom_point(size=2)+geom_line()+
 scale_colour_manual(values=pal)+coord_cartesian(ylim=c(0,1))+
 labs(x='Random initialization seed',y='Adjusted Rand index',tag='c',title='Classification stability relative to primary fit')+
 theme_bw(base_size=10)+theme(axis.text.x=element_text(angle=45,hjust=1))
pd<-ggplot(ors,aes(OR,paste(model,sub('trajectory','',term)),colour=model))+
 geom_vline(xintercept=1,linetype='dashed',colour='grey50')+
 geom_errorbar(aes(xmin=CI_low,xmax=CI_high),orientation='y',width=.2)+geom_point(size=2)+
 scale_x_log10()+scale_colour_manual(values=pal,guide='none')+
 labs(x='Adjusted odds ratio (95% CI)',y=NULL,tag='d',title='Exploratory group association')+theme_bw(base_size=10)
fig<-(pa|pb)/(pc|pd)+plot_annotation(title='Sensitivity of three-wave frailty patterns',
 subtitle='VVV and EEE covariance structures; groups chosen without mortality outcomes',
 caption='Groups are exploratory. Odds ratios are adjusted for latest CAFI, age, sex and cohort; classification uncertainty is not propagated.')
ggsave(cafi_output('results/trajectory/figures/Figure_S4_trajectory_K.png'),fig,width=14,height=9.5,dpi=300,bg='white')
ggsave(cafi_output('results/trajectory/figures/Figure_S4_trajectory_K.pdf'),fig,width=14,height=9.5,bg='white')
