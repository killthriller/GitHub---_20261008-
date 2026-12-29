# 原_figure_s3_sensitivity.R修订：基于同次新运行的配对比较/模型结果重绘，不读取旧结果。
root<-Sys.getenv("CAFI_REVISION_ROOT",unset=getwd())
source(file.path(root,"code/helpers/prediction_supplements.R"))
root<-cp_supplement_root();cp_export_sensitivity(root);cp_regenerate_prediction_figures(root)
