# 原6.1–6.4和外部验证3.1–3.4的模型调用保留；统一迭代上限和独立早停段。
cp_fit_model <- function(algorithm, X, y, E, ey, positive_weight, path, seed) {
  set.seed(seed); started <- proc.time()[3]; best <- NA_integer_; extra <- list()
  if (algorithm == "Logistic") {
    XX <- cbind(`(Intercept)`=1,X); qq <- qr(XX)
    cols <- sort(qq$pivot[seq_len(qq$rank)]); XX <- XX[,cols,drop=FALSE]
    fit <- stats::glm.fit(XX,y,family=stats::binomial(),control=stats::glm.control(maxit=100))
    cp_assert(isTRUE(fit$converged) && all(is.finite(fit$coefficients)), "Logistic failed or non-finite coefficients")
    model <- list(coefficients=fit$coefficients,columns=colnames(XX),converged=fit$converged,rank=fit$rank)
    saveRDS(model,paste0(path,".rds")); ext <- ".rds"; extra <- list(dropped_collinear_columns=setdiff(colnames(cbind(`(Intercept)`=1,X)),model$columns))
  } else if (algorithm == "XGBoost") {
    model <- xgboost::xgb.train(params=list(objective="binary:logistic",eval_metric="auc",max_depth=5,eta=.1,nthread=2,seed=seed,scale_pos_weight=positive_weight),data=xgboost::xgb.DMatrix(X,label=y),nrounds=300,evals=list(early_stop=xgboost::xgb.DMatrix(E,label=ey)),early_stopping_rounds=30,verbose=0)
    # 当前R预测API使用1起始且终点包含；best_iteration属性是零起始。
    best <- as.integer(xgboost::xgb.attr(model,"best_iteration"))+1L
    if (!length(best) || is.na(best)) best <- xgboost::xgb.num_boosted_rounds(model)
    a <- as.numeric(predict(model,E,iterationrange=c(1L,best))); b <- as.numeric(predict(model,E))
    cp_assert(max(abs(a-b)) < 1e-12,"XGBoost explicit best-round/default predictions differ")
    xgboost::xgb.save(model,paste0(path,".ubj")); ext <- ".ubj"
    extra <- list(training_log=model$evaluation_log, best_range=c(1L,best), explicit_default_max_diff=max(abs(a-b)))
  } else if (algorithm == "LightGBM") {
    model <- lightgbm::lgb.train(params=list(objective="binary",metric="auc",max_depth=5,learning_rate=.1,num_leaves=31,num_threads=2,verbosity=-1,deterministic=TRUE,force_col_wise=TRUE,seed=seed,scale_pos_weight=positive_weight),data=lightgbm::lgb.Dataset(X,label=y),nrounds=300,valids=list(early_stop=lightgbm::lgb.Dataset(E,label=ey)),early_stopping_rounds=30,verbose=-1)
    best <- model$best_iter; model$save_model(paste0(path,".txt"),num_iteration=best); ext <- ".txt"
    extra <- list(training_log=model$record_evals)
  } else if (algorithm == "CatBoost") {
    model <- catboost::catboost.train(learn_pool=catboost::catboost.load_pool(X,label=y),test_pool=catboost::catboost.load_pool(E,label=ey),params=list(loss_function="Logloss",iterations=300,depth=5,learning_rate=.1,eval_metric="AUC",class_weights=c(1,positive_weight),early_stopping_rounds=30,use_best_model=TRUE,random_seed=seed,thread_count=2,logging_level="Silent",allow_writing_files=FALSE))
    catboost::catboost.save_model(model,paste0(path,".cbm")); ext <- ".cbm"
    best <- as.integer(model$tree_count)
    if (length(best)!=1L) best <- NA_integer_
    extra <- list(parameters=catboost::catboost.get_model_params(model))
  } else if (algorithm == "HistGradientBoosting") {
    H <- reticulate::import("sklearn.ensemble",convert=TRUE)$HistGradientBoostingClassifier
    model0 <- H(max_depth=5L,learning_rate=.1,max_iter=300L,l2_regularization=1,early_stopping=TRUE,scoring="roc_auc",n_iter_no_change=30L,tol=1e-7,random_state=as.integer(seed))
    model0$fit(X,as.integer(y),sample_weight=ifelse(y==1,positive_weight,1),X_val=E,y_val=as.integer(ey))
    # 显式独立早停段选择阶段；不让Python在训练段内再次随机拆分。
    values <- as.numeric(model0$validation_score_); best <- which.max(values[-1])
    model <- H(max_depth=5L,learning_rate=.1,max_iter=as.integer(best),l2_regularization=1,early_stopping=FALSE,random_state=as.integer(seed))
    model$fit(X,as.integer(y),sample_weight=ifelse(y==1,positive_weight,1))
    reticulate::import("joblib",convert=TRUE)$dump(model,paste0(path,".joblib")); ext <- ".joblib"
    extra <- list(validation_auc=values,initial_fitted_iterations=model0$n_iter_,selected_iteration=best)
  } else stop("Unknown algorithm")
  list(model=model,algorithm=algorithm,best_iteration=best,model_path=paste0(path,ext),positive_weight=positive_weight,elapsed_seconds=unname(proc.time()[3]-started),extra=extra)
}
cp_predict_model <- function(fit, X) {
  switch(fit$algorithm,
    Logistic={ XX <- cbind(`(Intercept)`=1,X); plogis(as.vector(XX[,fit$model$columns,drop=FALSE] %*% fit$model$coefficients)) },
    XGBoost=as.numeric(predict(fit$model,X,iterationrange=c(1L,fit$best_iteration))),
    LightGBM=as.numeric(predict(fit$model,X,num_iteration=fit$best_iteration)),
    CatBoost=as.numeric(catboost::catboost.predict(fit$model,catboost::catboost.load_pool(X),prediction_type="Probability")),
    HistGradientBoosting=as.numeric(fit$model$predict_proba(X)[,2]))
}
cp_load_model <- function(meta) {
  model <- switch(meta$algorithm,Logistic=readRDS(meta$model_path),XGBoost=xgboost::xgb.load(meta$model_path),LightGBM=lightgbm::lgb.load(meta$model_path),CatBoost=catboost::catboost.load_model(meta$model_path),HistGradientBoosting=reticulate::import("joblib",convert=TRUE)$load(meta$model_path))
  list(algorithm=meta$algorithm,model=model,best_iteration=meta$best_iteration)
}
