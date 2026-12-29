# 从原主脚本1449–2394和原_recalibration.R、_sensitivity_analysis.R逐块修订。
# 这里的通用函数由本轮新写，不依赖此前修改版。
cp_assert <- function(test, message) if (!isTRUE(test)) stop(message, call. = FALSE)
cp_clip <- function(p) pmin(pmax(as.numeric(p), 1e-6), 1 - 1e-6)
cp_write <- function(x, path) utils::write.csv(x, path, row.names = FALSE, na = "")
cp_log <- function(...) cat(format(Sys.time(), "%F %T"), paste(..., collapse = " "), "\n")
cp_split <- function(d, scenario, seed) {
  set.seed(seed)
  groups <- split(seq_len(nrow(d)), interaction(d$cohort, d$y, drop = TRUE))
  role <- rep("test", nrow(d))
  for (idx in groups) {
    if (scenario != "internal" && d$cohort[idx[1]] == sub("^LOCO_", "", scenario)) next
    idx <- idx[sample.int(length(idx))]
    n <- length(idx); ntr <- floor(n * ifelse(scenario == "internal", .7, .8)); nes <- floor(n * .1)
    ncal <- if (scenario == "internal") floor(n * .1) else n - ntr - nes
    role[idx[seq_len(ntr)]] <- "train"
    role[idx[ntr + seq_len(nes)]] <- "early_stop"
    role[idx[ntr + nes + seq_len(ncal)]] <- "calibration"
  }
  if (scenario != "internal") cp_assert(all(d$cohort[role == "test"] == sub("^LOCO_", "", scenario)), "LOCO contamination")
  cp_assert(all(table(role) > 0), "Empty data partition")
  role
}
# 原recipe章节：所有中位数、类别水平、常量列处理只从训练集学习。
cp_prep <- function(d, features) {
  cat_features <- intersect(features, c("sex", "smoking", "drinking", "married", "education"))
  p <- list(features = features, cat_features = cat_features, levels = list(), medians = list())
  for (f in features) {
    if (f %in% cat_features) {
      v <- as.character(d[[f]]); v[is.na(v)] <- "Missing"
      p$levels[[f]] <- sort(unique(c(v, "Missing", "Novel")))
    } else {
      m <- median(as.numeric(d[[f]]), na.rm = TRUE)
      p$medians[[f]] <- ifelse(is.finite(m), m, 0)
    }
  }
  mat <- cp_bake(p, d, subset = FALSE)
  p$columns <- colnames(mat)[apply(mat, 2, function(v) length(unique(v)) > 1)]
  cp_assert(length(p$columns) > 0, "No usable predictors")
  p
}
cp_bake <- function(p, d, subset = TRUE) {
  out <- list()
  for (f in p$features) {
    if (f %in% p$cat_features) {
      v <- as.character(d[[f]]); v[is.na(v)] <- "Missing"
      v[!v %in% p$levels[[f]]] <- "Novel"
      # 全部dummy随后训练集常量列删除，Logistic另作训练集QR秩筛选。
      for (lev in p$levels[[f]]) out[[paste0(f, "__", lev)]] <- as.numeric(v == lev)
    } else {
      v <- as.numeric(d[[f]]); na <- !is.finite(v); v[na] <- p$medians[[f]]
      out[[f]] <- v; out[[paste0(f, "__missing")]] <- as.numeric(na)
    }
  }
  X <- do.call(cbind, out); storage.mode(X) <- "double"
  if (subset) X <- X[, p$columns, drop = FALSE]
  cp_assert(all(is.finite(X)), "Non-finite transformed predictors")
  X
}
cp_fit_calibration <- function(p, y) {
  z <- qlogis(cp_clip(p)); fit <- stats::glm(y ~ z, family = stats::binomial())
  cp_assert(all(is.finite(coef(fit))), "Non-finite Platt coefficients")
  # 分数并列先聚合，再以人数权重PAVA；避免isoreg并列次序与插值问题。
  a <- stats::aggregate(y, list(p = p), function(v) c(sum = sum(v), n = length(v)))
  xx <- a$p; sy <- a$x[, "sum"]; wt <- a$x[, "n"]
  level <- sy / wt; left <- right <- seq_along(xx); k <- 1L
  while (k < length(level)) {
    if (level[k] > level[k + 1L]) {
      w <- wt[k] + wt[k + 1L]
      level[k] <- (level[k] * wt[k] + level[k + 1L] * wt[k + 1L]) / w
      wt[k] <- w; right[k] <- right[k + 1L]
      level <- level[-(k + 1L)]; wt <- wt[-(k + 1L)]; left <- left[-(k + 1L)]; right <- right[-(k + 1L)]
      if (k > 1L) k <- k - 1L
    } else k <- k + 1L
  }
  fitted <- numeric(length(xx))
  for (j in seq_along(level)) fitted[left[j]:right[j]] <- level[j]
  list(platt = unname(coef(fit)), isotonic = list(x = xx, y = fitted), platt_converged = fit$converged)
}
cp_apply_calibration <- function(fit, p, type) {
  if (type == "raw") return(as.numeric(p))
  if (type == "platt") return(plogis(fit$platt[1] + fit$platt[2] * qlogis(cp_clip(p))))
  if (length(fit$isotonic$x) == 1L) return(rep(fit$isotonic$y[1], length(p)))
  stats::approx(fit$isotonic$x, fit$isotonic$y, xout = p, method = "constant", f = 0, rule = 2, ties = "ordered")$y
}
cp_threshold <- function(p, y) {
  # 原F2目标保留；本版仅校准段选阈值，测试段锁定。
  tt <- seq(.01, .99, .01)
  sc <- vapply(tt, function(t) { pred <- p > t; tp <- sum(pred & y == 1); fp <- sum(pred & y == 0); fn <- sum(!pred & y == 1); if (5*tp+4*fn+fp == 0) 0 else 5*tp/(5*tp+4*fn+fp) }, numeric(1))
  tt[which.max(sc)]
}
cp_metrics <- function(p, y, threshold) {
  cp_assert(length(p) == length(y) && all(is.finite(p)) && all(p >= 0 & p <= 1), "Invalid predictions")
  rr <- pROC::roc(y, p, levels = c(0, 1), direction = "<", quiet = TRUE)
  ci <- as.numeric(pROC::ci.auc(rr, method = "delong"))
  z <- qlogis(cp_clip(p)); cm <- stats::glm(y ~ z, family = stats::binomial()); im <- stats::glm(y ~ 1 + offset(z), family = stats::binomial())
  pr <- p > threshold; tp <- sum(pr & y == 1); fp <- sum(pr & y == 0); tn <- sum(!pr & y == 0); fn <- sum(!pr & y == 1)
  div <- function(x, n) if (n > 0) x/n else NA_real_
  pr05 <- p > .5; tp05 <- sum(pr05 & y == 1); fp05 <- sum(pr05 & y == 0); tn05 <- sum(!pr05 & y == 0); fn05 <- sum(!pr05 & y == 1)
  data.frame(n = length(y), events = sum(y), observed_risk = mean(y), mean_predicted_risk = mean(p), auc = as.numeric(rr$auc), auc_ci_low = ci[1], auc_ci_high = ci[3], brier = mean((p-y)^2), expected_observed = sum(p)/sum(y), calibration_intercept = coef(cm)[1], calibration_slope = coef(cm)[2], calibration_in_large = coef(im)[1], calibration_converged = cm$converged && im$converged, threshold = threshold, sensitivity = div(tp,tp+fn), specificity = div(tn,tn+fp), precision = div(tp,tp+fp), npv = div(tn,tn+fn), f1 = div(2*tp,2*tp+fp+fn), f2 = div(5*tp,5*tp+4*fn+fp), accuracy = (tp+tn)/length(y), tp=tp,fp=fp,tn=tn,fn=fn, f1_05=div(2*tp05,2*tp05+fp05+fn05), recall_05=div(tp05,tp05+fn05),precision_05=div(tp05,tp05+fp05),specificity_05=div(tn05,tn05+fp05),accuracy_05=(tp05+tn05)/length(y), row.names=NULL)
}
cp_auc <- function(p, y) { n1 <- sum(y == 1); n0 <- sum(y == 0); (sum(rank(p, ties.method = "average")[y == 1]) - n1*(n1+1)/2)/(n1*n0) }
# 配对、按结局分层的人层面bootstrap；相同抽样权重用于两套预测。
cp_pair_boot <- function(reference, candidate, y, B = 1000L, seed = 42L) {
  n <- length(y); ix0 <- which(y == 0); ix1 <- which(y == 1)
  make_auc <- function(p) {
    ord <- order(p); grp <- cumsum(c(TRUE, diff(p[ord]) != 0)); ng <- max(grp); yy <- y[ord]
    function(w) {
      a <- rowsum(cbind(w[ord]*(yy == 0), w[ord]*(yy == 1)), grp, reorder = FALSE)
      negbelow <- c(0, head(cumsum(a[,1]), -1)); sum(a[,2]*(negbelow+.5*a[,1]))/(length(ix0)*length(ix1))
    }
  }
  ar <- make_auc(reference); ac <- make_auc(candidate); set.seed(seed)
  boot <- numeric(B)
  for (b in seq_len(B)) {
    ww <- tabulate(c(sample(ix0,length(ix0),replace=TRUE),sample(ix1,length(ix1),replace=TRUE)),nbins=n)
    boot[b] <- ac(ww)-ar(ww)
  }
  ci <- stats::quantile(boot,c(.025,.975),names=FALSE)
  data.frame(auc_reference=cp_auc(reference,y),auc_candidate=cp_auc(candidate,y),delta_auc=cp_auc(candidate,y)-cp_auc(reference,y),delta_ci_low=ci[1],delta_ci_high=ci[2],bootstrap_replicates=B,bootstrap="paired outcome-stratified participant bootstrap")
}
