# 原_recalibration.R修订：保留Platt/isotonic；校准段和测试段严格隔离。
# 不使用测试结局率做重锚定；不对死亡标签不完整的ELSA生成正式验证。
# 原件逐字保存在 source_backup/_recalibration.R。
root<-Sys.getenv("CAFI_REVISION_ROOT",unset=getwd())
source(file.path(root,"code/helpers/prediction_supplements.R"))
root<-cp_supplement_root();cp_export_calibration(root)
