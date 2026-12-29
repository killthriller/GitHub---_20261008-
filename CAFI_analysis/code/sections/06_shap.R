# ==================== 原SHAP章节1882–2130修订 ====================
# 保留重要性、蜂群、CAFI依赖、单人瀑布/力图；预先指定CatBoost，避免测试AUC选赢家。
shap_root <- Sys.getenv("CAFI_REVISION_ROOT",unset=getwd())
if(!file.exists(file.path(normalizePath(shap_root,mustWork=TRUE), 'code/data_helpers.R')))stop("SHAP输出必须位于本次修订目录")
source(file.path(shap_root,"code/helpers/prediction_core.R"),local=TRUE)
source(file.path(shap_root,"code/helpers/prediction_models.R"),local=TRUE)
source(file.path(shap_root,"code/helpers/prediction_figures.R"),local=TRUE)
source(file.path(shap_root,"code/helpers/shap_reference_palette.R"),local=TRUE)
shap_dir<-file.path(shap_root,"results/figures/prediction");dir.create(shap_dir,recursive=TRUE,showWarnings=FALSE)
shap_table_dir<-file.path(shap_root,"results/prediction/shap");dir.create(shap_table_dir,recursive=TRUE,showWarnings=FALSE)
meta_file<-file.path(shap_root,"models/prediction/target_lastwave/internal__routine_CAFI__unweighted__CatBoost__metadata.rds")
cp_assert(file.exists(meta_file),"请先运行预测阶段，生成独立测试CatBoost模型")
# 单独重跑SHAP时也必须保证新数据与训练模型属于同一冻结快照。
ready_path<-file.path(shap_root,"verification/DATA_READY.json")
cp_assert(file.exists(ready_path),"SHAP缺少数据定稿信号")
ready<-jsonlite::fromJSON(ready_path);cp_assert(identical(ready$status,"ready"),"SHAP数据尚未定稿")
actual_ready<-vapply(file.path(shap_root,ready$files$path),digest::digest,character(1),algo="sha256",file=TRUE)
cp_assert(all(actual_ready==ready$files$sha256),"SHAP数据与DATA_READY不一致")
input_hashes<-utils::read.csv(file.path(shap_root,"verification/prediction_input_hashes.csv"),stringsAsFactors=FALSE)
actual_training<-vapply(file.path(shap_root,input_hashes$path),digest::digest,character(1),algo="sha256",file=TRUE)
cp_assert(all(actual_training==input_hashes$sha256),"当前代码/数据与预测训练输入不一致，请先重跑预测")
meta<-readRDS(meta_file)
cp_assert(identical(meta$fingerprint,digest::digest(actual_training,algo="sha256")),"SHAP模型训练指纹与当前数据/代码不一致")
training_manifest<-utils::read.csv(file.path(shap_root,"results/prediction/target_lastwave/training_manifest.csv"),stringsAsFactors=FALSE)
model_record<-training_manifest[training_manifest$scenario=="internal" & training_manifest$feature_set=="routine_CAFI" & training_manifest$weighting=="unweighted" & training_manifest$algorithm=="CatBoost",]
cp_assert(nrow(model_record)==1L && digest::digest(meta$model_path,algo="sha256",file=TRUE)==model_record$model_sha256,"SHAP模型原生文件校验失败")
cp_write(data.frame(check=c("DATA_READY_three_RDS","training_input_hashes","model_training_fingerprint","native_model_hash"),passed=TRUE),file.path(shap_root,"verification/shap_data_model_guard.csv"))
fit<-cp_load_model(meta);baseline<-readRDS(file.path(shap_root,"data/baseline.rds"))
test<-baseline[match(meta$test_ids,baseline$id),,drop=FALSE]
set.seed(42L);selected<-sort(sample(seq_len(nrow(test)),min(1500L,nrow(test))))
test<-test[selected,,drop=FALSE];X<-cp_bake(meta$preprocessor,test)
raw<-catboost::catboost.get_feature_importance(fit$model,catboost::catboost.load_pool(X),type="ShapValues",thread_count=2)
raw<-as.matrix(raw);ss<-raw[,seq_len(ncol(X)),drop=FALSE];colnames(ss)<-colnames(X);base<-raw[,ncol(raw)]
margin<-as.numeric(catboost::catboost.predict(fit$model,catboost::catboost.load_pool(X),prediction_type="RawFormulaVal"))
add_error<-max(abs(rowSums(ss)+base-margin));cp_assert(add_error<1e-8,"Native SHAP additivity failed")
cp_assert(max(base)-min(base)<1e-8,"Unexpected varying SHAP baseline")
# 将one-hot类别列及缺失指示贡献加回原始变量，保留贡献可加性。
group<-sub("__.*$","",colnames(ss));features<-meta$features
S<-sapply(features,function(f)rowSums(ss[,group==f,drop=FALSE]));colnames(S)<-features
Z<-test[,features,drop=FALSE]
for(f in features){if(f %in% meta$preprocessor$cat_features){v<-as.character(Z[[f]]);v[is.na(v)]<-"Missing";Z[[f]]<-factor(v)}else{v<-as.numeric(Z[[f]]);v[!is.finite(v)]<-meta$preprocessor$medians[[f]];Z[[f]]<-v}}
shp<-shapviz::shapviz(S,X=Z,baseline=mean(base))
importance<-data.frame(feature=features,mean_absolute_shap=colMeans(abs(S)));importance<-importance[order(-importance$mean_absolute_shap),,drop=FALSE]
cp_write(importance,file.path(shap_table_dir,"feature_importance.csv"))
saveRDS(list(id=test$id,features=Z,shap=S,encoded_shap=ss,encoded_matrix=X,baseline=base,raw_margin=margin,raw_probability=plogis(margin),model_metadata=meta_file,additivity_max_error=add_error,sampling_seed=42L),file.path(shap_table_dir,"catboost_native_shap.rds"))
cp_write(data.frame(n=nrow(S),native_additivity_max_error=add_error,grouped_additivity_max_error=max(abs(rowSums(S)+base-margin)),explanation_scale="raw log odds",model="prespecified internal unweighted CatBoost",sampling="random untouched test subset; no outcome-based selection"),file.path(shap_table_dir,"shap_verification.csv"))
p<-shapviz::sv_importance(shp,kind="bar",show_numbers=TRUE,fill=shap_bar_colour)+ggplot2::labs(title="CatBoost: grouped SHAP importance",subtitle="Original predictors; mean absolute contribution in log odds")
cp_save_plot(p,shap_dir,"CatBoost_SHAP_importance",9,6)
# 蜂群颜色不将Missing按因子顺序映成“高值”。瀑布和力图仍保留分类文字。
Z_color<-Z
for(f in meta$preprocessor$cat_features){v<-as.character(Z[[f]]);Z_color[[f]]<-if(f=="sex")ifelse(v=="Female",0,ifelse(v=="Male",1,NA_real_)) else ifelse(v=="0",0,ifelse(v=="1",1,NA_real_))}
shp_color<-shapviz::shapviz(S,X=Z_color,baseline=mean(base))
p<-shapviz::sv_importance(shp_color,kind="bee",max_display=8)+ggplot2::labs(title="CatBoost: SHAP distribution",subtitle="Original binary coding; sex: Female=0, Male=1; grey: missing\nNative SHAP contributions on the raw log-odds scale")
# 仅替换原连续色板，保留蜂群位置、Low/High 色条及缺失值灰色。
colour_scale_index<-which(vapply(p$scales$scales,function(s)"colour" %in% s$aesthetics,logical(1)))
cp_assert(length(colour_scale_index)==1L,"Expected one SHAP beeswarm colour scale")
p$scales$scales[[colour_scale_index]]$palette<-scales::gradient_n_pal(shap_coolwarm)
cp_save_plot(p,shap_dir,"CatBoost_SHAP_bee",10,7)
age_colour_var<-if("age" %in% names(Z) && is.numeric(Z$age) && any(is.finite(Z$age)))"age" else NULL
p<-shapviz::sv_dependence(shp,v="CAFI",color_var=age_colour_var,viridis_args=shap_dependence_viridis_args)+ggplot2::geom_vline(xintercept=median(Z$CAFI),linetype=2,color="grey50")+ggplot2::labs(title="CAFI and its model contribution",subtitle="Dashed line: sample median; not a clinical decision threshold",y="CAFI SHAP contribution (log odds)",colour=if(is.null(age_colour_var))NULL else "Age (years)")+ggplot2::theme_bw()
cp_save_plot(p,shap_dir,"CatBoost_SHAP_dependence_CAFI",9,6)
set.seed(42L);pick_one<-function(ix){cp_assert(length(ix)>0,"Illustrative CAFI group is empty");ix[sample.int(length(ix),1L)]};example_ids<-c(random=pick_one(seq_len(nrow(S))),under025=pick_one(which(Z$CAFI<.25)),over025=pick_one(which(Z$CAFI>=.25)))
examples<-list()
for(lab in names(example_ids)){
  ii<-example_ids[[lab]]
  label<-switch(lab,random="random test participant",under025="CAFI < 0.25",over025="CAFI >= 0.25")
  p<-shapviz::sv_waterfall(shp,row_id=ii,max_display=8,fill_colors=c(shap_positive_colour,shap_negative_colour))+ggplot2::labs(title=paste("Illustrative participant:",label),subtitle="Log-odds scale; CAFI 0.25 is an illustration split, not a validated clinical cutoff",x="Raw prediction (log odds)")
  cp_save_plot(p,shap_dir,paste0("CatBoost_SHAP_waterfall_",lab),11,7)
  p<-shapviz::sv_force(shp,row_id=ii,max_display=8,fill_colors=c(shap_positive_colour,shap_negative_colour))+ggplot2::labs(title=paste("Illustrative SHAP force plot:",label),subtitle="Contributions explain raw log odds, not calibrated probabilities",x="Raw prediction (log odds)")
  cp_save_plot(p,shap_dir,paste0("CatBoost_SHAP_force_",lab),12,5)
  examples[[lab]]<-data.frame(example=lab,id=test$id[ii],CAFI=test$CAFI[ii],observed_outcome=test$target_lastwave[ii],raw_prediction=plogis(margin[ii]),shap_sum=sum(S[ii,]),expected_log_odds=base[ii])
}
cp_write(do.call(rbind,examples),file.path(shap_table_dir,"illustrative_participants.csv"))
writeLines(c("SHAP模型在分析前固定为内部开发的原评分完整特征CatBoost，不按测试AUC选择模型。","从独立测试集按固定seed=42随机抽最多1500人；不利用死亡标签选择样本。","采用CatBoost原生SHAP并检验可加性；类别dummy及缺失指示贡献合并回原变量。","SHAP解释原始对数优势；不解释校准后的概率，不证明因果关系。","数值缺失者的图中变量值显示为训练中位数，缺失指示贡献已加回原变量；分类缺失显示Missing。","CAFI 0.25仅延续原单人示例图的分层用途，没有经本研究验证为临床阈值。"),file.path(shap_table_dir,"README.txt"))
cp_assert(all(vapply(file.path(shap_root,ready$files$path),digest::digest,character(1),algo="sha256",file=TRUE)==ready$files$sha256),"SHAP执行期间数据发生变化")
cp_log("原SHAP功能重建完成",nrow(S),"people; max additivity error",add_error)
