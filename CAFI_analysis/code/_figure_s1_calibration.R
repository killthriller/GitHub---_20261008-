# 原_figure_s1_calibration.R修订：基于已保存的独立测试概率重绘校准图，不重跑旧主脚本。
root<-Sys.getenv("CAFI_REVISION_ROOT",unset=getwd())
source(file.path(root,"code/helpers/prediction_supplements.R"))
root<-cp_supplement_root();cp_export_calibration(root);cp_regenerate_prediction_figures(root)
