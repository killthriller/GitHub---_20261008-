# 原_k_sensitivity.R修订：三轮真实访谈的OLS截距/斜率，VVV及EEE，K=1:6。
# 计算已完整纳入原主脚本trajectory章节；这里读取该章节的新结果。
# 原来根据同期死亡报告固定三类、虚构时间Cox/HR和按结局评判分组的做法不再执行。
REV<-normalizePath(Sys.getenv('CAFI_REVISION_ROOT',getwd()),mustWork=TRUE)
source(file.path(REV,'code/helpers/paths.R'));cafi_paths()
source(file.path(REV,'code/helpers/assert_final_data.R'));cafi_assert_final_data(REV)
folder<-'results/trajectory'
read_traj<-function(name)read.csv(file.path(folder,name),stringsAsFactors=FALSE)
bic_vvv<-read_traj('trajectory_BIC_VVV.csv');bic_eee<-read_traj('trajectory_BIC_EEE.csv')
bic_curve<-rbind(transform(bic_vvv,model='VVV'),transform(bic_eee,model='EEE'))
seed_df<-rbind(transform(read_traj('trajectory_seed_stability_VVV.csv'),model='VVV'),
 transform(read_traj('trajectory_seed_stability_EEE.csv'),model='EEE'))
cmp<-read_traj('trajectory_model_status.csv')
write.csv(bic_curve,cafi_output('results/trajectory/S5_trajectory_BIC_curve.csv'),row.names=FALSE)
write.csv(seed_df,cafi_output('results/trajectory/S5_trajectory_seed_stability.csv'),row.names=FALSE)
write.csv(cmp,cafi_output('results/trajectory/S5_trajectory_model_comparison.csv'),row.names=FALSE)
writeLines(c('K范围为1:6；VVV沿用原模型族，EEE为协方差结构敏感性。',
 '不固定三类；不使用死亡结局选择组数、种子、标签或模型族。',
 'ARI评价不同初始化与主解的归组一致性。各模型族的死亡OR仅为探索性关联。',
 'BIC选择若处于上界，应报告边界限制，不能宣称已确定真实最佳类数。'),
 cafi_output('results/trajectory/S5_analysis_scope.txt'))
print(cmp)
