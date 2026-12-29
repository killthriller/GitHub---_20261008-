# 原预测补充脚本的公共读取与重导出函数；不再执行原主脚本创建混杂环境。
cp_supplement_root <- function() {
  p<-Sys.getenv("CAFI_REVISION_ROOT",unset=getwd());p<-normalizePath(p,mustWork=TRUE)
  if(!file.exists(file.path(p, 'code/data_helpers.R')))stop("请从本次独立修订目录执行")
  p
}
cp_export_sensitivity <- function(root) {
  p<-utils::read.csv(file.path(root,"results/prediction/all_model_performance.csv"),check.names=FALSE)
  c<-utils::read.csv(file.path(root,"results/prediction/all_paired_comparisons.csv"),check.names=FALSE)
  out<-file.path(root,"results/prediction/supplementary");dir.create(out,recursive=TRUE,showWarnings=FALSE)
  utils::write.csv(c[c$comparison_type=="score_increment",],file.path(out,"S1_incremental_value.csv"),row.names=FALSE)
  utils::write.csv(p[p$endpoint=="target_lastwave" & grepl("^LOCO_",p$scenario) & p$weighting=="unweighted",],file.path(out,"S2_leave_one_cohort_out.csv"),row.names=FALSE)
  utils::write.csv(p[p$endpoint=="target_lastwave" & p$scenario %in% c("internal","LOCO_SHARE") & p$feature_set=="routine_CAFI",],file.path(out,"S3_class_weight_sensitivity.csv"),row.names=FALSE)
  utils::write.csv(p[p$endpoint=="target_nextwave",],file.path(out,"S4_nextwave_endpoint_sensitivity.csv"),row.names=FALSE)
  utils::write.csv(c[c$comparison_type=="algorithm_gain",],file.path(out,"S5_CatBoost_vs_Logistic.csv"),row.names=FALSE)
  m<-utils::read.csv(file.path(root,"results/prediction/all_training_manifest.csv"),check.names=FALSE)
  utils::write.csv(m[,c("endpoint","scenario","feature_set","weighting","algorithm","train_n","train_events","transformed_features","logistic_parameters","logistic_events_per_parameter","best_iteration")],file.path(out,"S6_sample_events_model_complexity.csv"),row.names=FALSE)
  invisible(out)
}
cp_export_calibration <- function(root) {
  d<-utils::read.csv(file.path(root,"results/prediction/all_model_performance.csv"),check.names=FALSE)
  cols<-c("endpoint","scenario","feature_set","weighting","algorithm","calibration","n","events","auc","brier","expected_observed","calibration_intercept","calibration_slope","calibration_in_large")
  out<-file.path(root,"results/prediction/supplementary");dir.create(out,recursive=TRUE,showWarnings=FALSE)
  utils::write.csv(d[,cols],file.path(out,"recalibration_results.csv"),row.names=FALSE)
  writeLines(c("Platt和isotonic仅在开发校准段拟合；外部队列标签仅用于最终评价。","停用原使用测试队列实际死亡率重锚定的结果；这不是独立验证。","校准可能改变概率，isotonic引入并列后AUC也可能变化，逐模型报告。"),file.path(out,"recalibration_notes.txt"))
  invisible(out)
}
cp_regenerate_prediction_figures <- function(root) {
  source(file.path(root,"code/helpers/prediction_core.R"),local=TRUE)
  source(file.path(root,"code/helpers/prediction_figures.R"),local=TRUE)
  for(endpoint in c("target_lastwave","target_nextwave")) {
    out<-file.path(root,"results/prediction",endpoint)
    cp_plot_prediction(readRDS(file.path(out,"saved_probabilities.rds")),utils::read.csv(file.path(out,"model_performance.csv")),utils::read.csv(file.path(out,"paired_comparisons.csv")),file.path(root,"results/figures/prediction"),endpoint)
  }
}
