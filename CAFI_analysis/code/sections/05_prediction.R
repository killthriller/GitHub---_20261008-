# ==================== 修订预测章节：原主脚本1449–2394 ====================
# 原章节顺序仍为数据→特征→分区→预处理→评价→四模型→图表→外部验证。
# 从原四模型代码逐块修订，新增Logistic及四队列留出，不读取此前修改版。
prediction_root <- Sys.getenv("CAFI_REVISION_ROOT", unset = getwd())
cp_assert_root <- normalizePath(prediction_root,mustWork=TRUE)
if (!file.exists(file.path(cp_assert_root, 'code/data_helpers.R'))) stop("预测输出根目录不是本次独立修订目录")
source(file.path(prediction_root,"code/helpers/prediction_core.R"),local=TRUE)
source(file.path(prediction_root,"code/helpers/prediction_models.R"),local=TRUE)
source(file.path(prediction_root,"code/helpers/prediction_figures.R"),local=TRUE)
for (p in c("results/prediction","models/prediction","logs","verification","results/figures/prediction")) dir.create(file.path(prediction_root,p),recursive=TRUE,showWarnings=FALSE)
Sys.setenv(OMP_NUM_THREADS="2",OPENBLAS_NUM_THREADS="2")
if (!nzchar(Sys.getenv("RETICULATE_PYTHON"))) Sys.setenv(RETICULATE_PYTHON=Sys.which("python3"))
# 数据出现不代表已定稿；须获得独立数据阶段的冻结信号和SHA256匹配。
ready_path <- file.path(prediction_root,"verification/DATA_READY.json")
cp_assert(file.exists(ready_path),"尚未获得DATA_READY.json定稿信号，预测不得开始")
ready <- jsonlite::fromJSON(ready_path)
cp_assert(identical(ready$status,"ready"),"数据状态尚未ready")
ready_files <- ready$files
cp_assert(all(c("data/baseline.rds","data/harmonised_long.rds","data/dictionary.rds") %in% ready_files$path),"数据定稿清单不完整")
cp_check_freeze <- function() {
  actual <- vapply(file.path(prediction_root,ready_files$path),digest::digest,character(1),algo="sha256",file=TRUE)
  cp_assert(all(actual==ready_files$sha256),"定稿数据SHA256不匹配，禁止继续使用/发布模型")
  data.frame(path=ready_files$path,expected_sha256=ready_files$sha256,actual_sha256=actual,passed=actual==ready_files$sha256,checked_at=format(Sys.time(),"%FT%T%z"))
}
freeze_start <- cp_check_freeze()
cp_write(freeze_start,file.path(prediction_root,"verification/prediction_data_freeze_start.csv"))
cp_log("从原始脚本修订的预测分析开始；数据冻结检查通过")
# 1. 原baseline/outcome合并：使用新清洗阶段逐人追踪的累计状态，不把失访当存活。
baseline <- readRDS(file.path(prediction_root,"data/baseline.rds"))
cp_assert(!anyDuplicated(baseline$id),"Duplicate baseline IDs")
required <- c("id","cohort","age","sex","chronic_count","smoking","drinking","married","education","CAFI","target_lastwave","target_nextwave")
cp_assert(all(required %in% names(baseline)),"Missing canonical baseline fields")
# 2. 原特征章节：评分清单不变；收入因币值未统一不进预测；增加低复杂度对照。
feature_sets <- list(age_sex=c("age","sex"),routine=c("age","sex","chronic_count","smoking","drinking","married","education"),routine_CAFI=c("age","sex","chronic_count","smoking","drinking","married","education","CAFI"))
algorithms <- c("Logistic","XGBoost","LightGBM","CatBoost","HistGradientBoosting")
scenarios <- c("internal","LOCO_CHARLS","LOCO_HRS","LOCO_SHARE","LOCO_KLoSA")
training_sources <- c("code/sections/05_prediction.R","code/helpers/prediction_core.R","code/helpers/prediction_models.R","data/baseline.rds","verification/DATA_READY.json")
source_hashes <- vapply(file.path(prediction_root,training_sources),digest::digest,character(1),algo="sha256",file=TRUE)
run_fingerprint <- digest::digest(source_hashes,algo="sha256")
cp_write(data.frame(path=training_sources,sha256=source_hashes),file.path(prediction_root,"verification/prediction_input_hashes.csv"))
all_performance <- all_training <- all_paired <- all_coverage <- list()
for (endpoint in c("target_lastwave","target_nextwave")) {
  outdir <- file.path(prediction_root,"results/prediction",endpoint); moddir <- file.path(prediction_root,"models/prediction",endpoint)
  dir.create(outdir,recursive=TRUE,showWarnings=FALSE);dir.create(moddir,recursive=TRUE,showWarnings=FALSE)
  role_name <- if(endpoint=="target_lastwave") "primary" else "nextwave_sensitivity"
  horizon_definition <- if(endpoint=="target_lastwave") "recorded cumulative death through the fourth selected wave; variable follow-up" else "recorded death through next wave; variable follow-up"
  coverage <- do.call(rbind,lapply(split(baseline,baseline$cohort),function(z) data.frame(endpoint=endpoint,cohort=z$cohort[1],baseline_n=nrow(z),known_n=sum(!is.na(z[[endpoint]])),deaths=sum(z[[endpoint]]==1,na.rm=TRUE),unknown_n=sum(is.na(z[[endpoint]])))))
  cp_write(coverage,file.path(outdir,"endpoint_coverage.csv"));all_coverage[[endpoint]]<-coverage
  d <- baseline[baseline$cohort %in% c("CHARLS","HRS","SHARE","KLoSA") & !is.na(baseline[[endpoint]]),,drop=FALSE]
  d <- d[order(d$id),,drop=FALSE];d$y<-as.integer(d[[endpoint]])
  cp_assert(all(d$y %in% 0:1),"Endpoint is not binary")
  horizon_field <- if(endpoint=="target_lastwave") "lastwave_horizon_years" else "nextwave_horizon_years"
  d$horizon <- if(horizon_field %in% names(d)) d[[horizon_field]] else NA_real_
  cp_log(endpoint,"eligible",nrow(d),"deaths",sum(d$y))
  metrics_rows<-manifest_rows<-prob_rows<-partition_rows<-comparison_rows<-list()
  for (s in seq_along(scenarios)) {
    scenario<-scenarios[s];seed<-20260924L+s*101L+ifelse(endpoint=="target_nextwave",1000L,0L)
    d$partition<-cp_split(d,scenario,seed)
    partition_rows[[scenario]]<-data.frame(endpoint=endpoint,scenario=scenario,id=d$id,cohort=d$cohort,outcome=d$y,partition=d$partition)
    ix<-lapply(c("train","early_stop","calibration","test"),function(r) which(d$partition==r)); names(ix)<-c("train","early_stop","calibration","test")
    cp_log(endpoint,scenario,paste(names(ix),lengths(ix),collapse=" | "))
    cp_assert(all(vapply(ix,function(ii)length(unique(d$y[ii]))==2L,logical(1))),"A partition lacks one outcome class")
    evaluated_features<-if(endpoint=="target_lastwave") names(feature_sets) else "routine_CAFI"
    for (fs in evaluated_features) {
      preprocessor<-cp_prep(d[ix$train,,drop=FALSE],feature_sets[[fs]])
      XX<-lapply(ix,function(ii)cp_bake(preprocessor,d[ii,,drop=FALSE])); yy<-lapply(ix,function(ii)d$y[ii])
      modes<-if(endpoint=="target_lastwave" && fs=="routine_CAFI" && scenario %in% c("internal","LOCO_SHARE")) c("unweighted","ratio_x2") else "unweighted"
      for (weighting in modes) for (algorithm in if(weighting=="ratio_x2") setdiff(algorithms,"Logistic") else algorithms) {
        key<-paste(scenario,fs,weighting,algorithm,sep="__");basepath<-file.path(moddir,key);checkpoint<-paste0(basepath,"__checkpoint.rds")
        res<-NULL
        if(file.exists(checkpoint)) {old<-readRDS(checkpoint);if(identical(old$fingerprint,run_fingerprint)) res<-old}
        if(is.null(res)) {
          cp_log("FIT",endpoint,key)
          positive_weight<-if(weighting=="unweighted") 1 else 2*sum(yy$train==0)/sum(yy$train==1)
          fit<-cp_fit_model(algorithm,XX$train,yy$train,XX$early_stop,yy$early_stop,positive_weight,basepath,seed)
          pcal<-cp_predict_model(fit,XX$calibration);ptest<-cp_predict_model(fit,XX$test)
          calfit<-cp_fit_calibration(pcal,yy$calibration)
          meta<-list(algorithm=algorithm,endpoint=endpoint,scenario=scenario,feature_set=fs,weighting=weighting,positive_weight=positive_weight,preprocessor=preprocessor,calibration=calfit,best_iteration=fit$best_iteration,model_path=fit$model_path,seed=seed,train_ids=d$id[ix$train],early_stop_ids=d$id[ix$early_stop],calibration_ids=d$id[ix$calibration],test_ids=d$id[ix$test],fingerprint=run_fingerprint,training_details=fit$extra,thresholds=list(),features=feature_sets[[fs]],horizon_definition=horizon_definition)
          reloaded<-cp_load_model(meta);check_indices<-seq_len(min(100L,length(ptest)))
          reload_error<-max(abs(cp_predict_model(reloaded,XX$test[check_indices,,drop=FALSE])-ptest[check_indices]))
          cp_assert(reload_error<1e-10,"Saved model reload predictions differ")
          local_metrics<-list();pr<-data.frame(id=d$id[ix$test],cohort=d$cohort[ix$test],outcome=yy$test,horizon_years=d$horizon[ix$test])
          for (calibration in c("raw","platt","isotonic")) {
            ccal<-cp_apply_calibration(calfit,pcal,calibration);tt<-cp_threshold(ccal,yy$calibration)
            pp<-cp_apply_calibration(calfit,ptest,calibration);meta$thresholds[[calibration]]<-tt
            pr[[calibration]]<-pp
            met<-cp_metrics(pp,yy$test,tt)
            local_metrics[[calibration]]<-cbind(data.frame(endpoint=endpoint,analysis_role=role_name,horizon_definition=horizon_definition,scenario=scenario,evaluation=if(scenario=="internal")"internal_test" else paste0("heldout_",sub("LOCO_","",scenario)),feature_set=fs,weighting=weighting,algorithm=algorithm,calibration=calibration,threshold_source="development_calibration_only"),met)
          }
          saveRDS(meta,paste0(basepath,"__metadata.rds"))
          saveRDS(data.frame(id=d$id[ix$calibration],outcome=yy$calibration,raw=pcal),paste0(basepath,"__calibration_predictions.rds"))
          manifest<-data.frame(endpoint=endpoint,scenario=scenario,feature_set=fs,weighting=weighting,algorithm=algorithm,train_n=length(ix$train),early_stop_n=length(ix$early_stop),calibration_n=length(ix$calibration),test_n=length(ix$test),train_events=sum(yy$train),test_events=sum(yy$test),positive_weight=positive_weight,transformed_features=ncol(XX$train),logistic_parameters=if(algorithm=="Logistic")fit$model$rank else NA_integer_,logistic_events_per_parameter=if(algorithm=="Logistic")sum(yy$train)/fit$model$rank else NA_real_,best_iteration=fit$best_iteration,max_iterations=ifelse(algorithm=="Logistic",NA,300),early_stop_patience=ifelse(algorithm=="Logistic",NA,30),seed=seed,fit_seconds=fit$elapsed_seconds,reload_max_abs_error=reload_error,model_path=fit$model_path,metadata_path=paste0(basepath,"__metadata.rds"),model_sha256=digest::digest(fit$model_path,algo="sha256",file=TRUE),run_fingerprint=run_fingerprint)
          pr<-cbind(data.frame(endpoint=endpoint,scenario=scenario,feature_set=fs,weighting=weighting,algorithm=algorithm),pr)
          res<-list(fingerprint=run_fingerprint,metrics=do.call(rbind,local_metrics),manifest=manifest,probabilities=pr)
          saveRDS(res,checkpoint)
          rm(fit,reloaded);gc(verbose=FALSE)
        } else cp_log("verified checkpoint",key)
        metrics_rows[[key]]<-res$metrics;manifest_rows[[key]]<-res$manifest;prob_rows[[key]]<-res$probabilities
      }
    }
    cp_write(do.call(rbind,metrics_rows),file.path(outdir,"model_performance.csv"));cp_write(do.call(rbind,manifest_rows),file.path(outdir,"training_manifest.csv"))
  }
  performance<-do.call(rbind,metrics_rows);manifest<-do.call(rbind,manifest_rows);probabilities<-do.call(rbind,prob_rows);partitions<-do.call(rbind,partition_rows)
  rownames(probabilities)<-NULL;rownames(partitions)<-NULL
  saveRDS(probabilities,file.path(outdir,"saved_probabilities.rds"))
  con<-gzfile(file.path(outdir,"saved_probabilities.csv.gz"),"wt");utils::write.csv(probabilities,con,row.names=FALSE);close(con)
  con<-gzfile(file.path(outdir,"participant_split_manifest.csv.gz"),"wt");utils::write.csv(partitions,con,row.names=FALSE);close(con)
  saveRDS(partitions,file.path(outdir,"participant_split_manifest.rds"))
  counts<-stats::aggregate(cbind(n=rep(1,nrow(partitions)),events=partitions$outcome),partitions[c("endpoint","scenario","cohort","partition")],sum)
  cp_write(counts,file.path(outdir,"split_counts.csv"))
  hh<-do.call(rbind,lapply(split(d,d$cohort),function(v){q<-quantile(v$horizon,c(0,.25,.5,.75,1),na.rm=TRUE);data.frame(cohort=v$cohort[1],n=nrow(v),min=q[1],q1=q[2],median=q[3],q3=q[4],max=q[5],horizon_definition=horizon_definition)}))
  cp_write(hh,file.path(outdir,"horizon_summary.csv"))
  # 原敏感性S1/S2：相同测试参与者上的配对差值，不比较不同样本AUC。
  for(scenario in scenarios) {
    pp<-probabilities[probabilities$scenario==scenario & probabilities$weighting=="unweighted",,drop=FALSE]
    make_comparison<-function(ra,rf,ca,cf,type) {
      a<-pp[pp$algorithm==ra & pp$feature_set==rf,,drop=FALSE];b<-pp[pp$algorithm==ca & pp$feature_set==cf,,drop=FALSE]
      b<-b[match(a$id,b$id),,drop=FALSE];cp_assert(identical(a$id,b$id)&&identical(a$outcome,b$outcome),"Non-paired prediction comparison")
      cp_log("paired bootstrap",endpoint,scenario,type,ra,rf,ca,cf)
      ans<-cp_pair_boot(a$raw,b$raw,a$outcome,B=1000L,seed=20260924L)
      cbind(data.frame(endpoint=endpoint,scenario=scenario,comparison_type=type,reference_algorithm=ra,candidate_algorithm=ca,reference_feature=rf,candidate_feature=cf,calibration="raw",n=nrow(a),events=sum(a$outcome)),ans)
    }
    if(endpoint=="target_lastwave") for(algorithm in algorithms) for(rf in c("age_sex","routine")) comparison_rows[[length(comparison_rows)+1L]]<-make_comparison(algorithm,rf,algorithm,"routine_CAFI","score_increment")
    comparison_rows[[length(comparison_rows)+1L]]<-make_comparison("Logistic","routine_CAFI","CatBoost","routine_CAFI","algorithm_gain")
  }
  comparisons<-do.call(rbind,comparison_rows)
  cp_write(comparisons,file.path(outdir,"paired_comparisons.csv"))
  cp_plot_prediction(probabilities,performance,comparisons,file.path(prediction_root,"results/figures/prediction"),endpoint)
  all_performance[[endpoint]]<-performance;all_training[[endpoint]]<-manifest;all_paired[[endpoint]]<-comparisons
}
cp_write(do.call(rbind,all_performance),file.path(prediction_root,"results/prediction/all_model_performance.csv"))
cp_write(do.call(rbind,all_training),file.path(prediction_root,"results/prediction/all_training_manifest.csv"))
cp_write(do.call(rbind,all_paired),file.path(prediction_root,"results/prediction/all_paired_comparisons.csv"))
cp_write(do.call(rbind,all_coverage),file.path(prediction_root,"results/prediction/all_endpoint_coverage.csv"))
cp_assert(nrow(do.call(rbind,all_training))==108L,"Expected 108 freshly fitted/checkpoint-verified models")
writeLines(capture.output(sessionInfo()),file.path(prediction_root,"logs/prediction_session_info.txt"))
pyinfo<-reticulate::py_config();writeLines(capture.output(print(pyinfo)),file.path(prediction_root,"logs/prediction_python_environment.txt"))
cp_write(cp_check_freeze(),file.path(prediction_root,"verification/prediction_data_freeze_end.csv"))
cp_log("预测分析完成：108个拟合，324组性能评价，60组配对比较；末端数据冻结检查通过")
