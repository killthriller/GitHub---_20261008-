# 原_sensitivity_analysis.R修订：保留S1增量、S2留队列、S3权重、S4样本/事件核查。
# 完整训练算法现直接位于主脚本修订预测章节，本文件导出同次运行的规范结果。
# 原件逐字保存在 source_backup/_sensitivity_analysis.R。
root<-Sys.getenv("CAFI_REVISION_ROOT",unset=getwd())
source(file.path(root,"code/helpers/prediction_supplements.R"))
root<-cp_supplement_root();cp_export_sensitivity(root)
