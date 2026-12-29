# Review-only portability adapter: record-level QC manifest is external and mandatory.
cafi_bmi_qc_path <- function() {
  f <- Sys.getenv("CAFI_BMI_QC_FILE",unset="")
  if(!nzchar(f) || !file.exists(f))stop("Set CAFI_BMI_QC_FILE to the restricted record-level QC manifest. It is not distributed with this software.")
  f
}
# 公共数据函数：为本次原代码副本新写，不加载任何此前修改版。
revision_context <- function() {
  root <- Sys.getenv("CAFI_REVISION_ROOT", unset = getwd())
  root <- normalizePath(root, mustWork = TRUE)
  stopifnot(file.exists(file.path(root, 'code/data_helpers.R')))
  original <- Sys.getenv("CAFI_ORIGINAL_ROOT", unset = dirname(root))
  original <- normalizePath(original, mustWork = TRUE)
  for (p in c("data/cohorts", "results/tables/data", "results/figures/data", "verification", "docs", "logs"))
    dir.create(file.path(root, p), recursive = TRUE, showWarnings = FALSE)
  list(root = root, original = original)
}

safe_numeric <- function(x) {
  if (is.factor(x)) x <- as.character(x)
  x <- as.numeric(x)
  x[!is.finite(x) | x < 0] <- NA_real_
  x
}

binary_value <- function(x) {
  x <- safe_numeric(x)
  ifelse(x %in% c(0, 1), x, NA_real_)
}

item_domains <- c("hypertension", "diabetes", "cancer", "lung_disease", "heart_disease",
                  "stroke", "psychiatric", "arthritis", "grip", "dressing", "bathing",
                  "eating", "bed_transfer", "toileting", "incontinence", "money",
                  "medication", "shopping", "meals", "telephone", "activity",
                  "health_limitation", "bmi", "depression", "care", "hospital",
                  "doctor", "institution")
item_columns <- paste0("item_", item_domains)

original_item_mapping <- function(cohort, frailty_vars_base) {
  domains <- if (cohort == "ELSA") item_domains[-c(26, 27)] else item_domains
  stopifnot(length(domains) == length(frailty_vars_base))
  data.frame(cohort = cohort, original_variable = frailty_vars_base,
             domain = domains, item = paste0("item_", domains), stringsAsFactors = FALSE)
}

observed_item_sets <- function(frailty_vars_base, cohort, waves) {
  out <- setNames(lapply(waves, function(w) frailty_vars_base), as.character(waves))
  if (cohort == "CHARLS") {
    out[["1"]] <- setdiff(out[["1"]], c("nhmliv", "phonea"))
    out[["4"]] <- setdiff(out[["4"]], c("gripsum", "mbmi"))
  }
  if (cohort == "ELSA") for (w in c("5", "7"))
    out[[w]] <- setdiff(out[[w]], c("gripsum", "mbmi"))
  if (cohort == "SHARE") for (w in c("5", "6", "7"))
    out[[w]] <- setdiff(out[[w]], "urinai")
  if (cohort == "KLoSA") out <- lapply(out, setdiff, y = "nhmliv")
  out
}

visit_missingness <- function(data_long, id_name, vars_by_wave) {
  ans <- lapply(names(vars_by_wave), function(w) {
    d <- data_long[data_long$wave == as.integer(w), , drop = FALSE]
    vars <- vars_by_wave[[w]]
    data.frame(raw_id = as.character(d[[id_name]]), wave = as.integer(w),
               total_expected = length(vars),
               total_missing = rowSums(is.na(as.data.frame(d[, vars, drop = FALSE]))))
  })
  dplyr::bind_rows(ans)
}

visit_quality_flags <- function(data_long, id_name, cohort, time_year_name, time_month_name) {
  d <- data_long
  num <- function(v) if (v %in% names(d)) safe_numeric(d[[v]]) else rep(NA_real_, nrow(d))
  iy <- num(time_year_name); im <- num(time_month_name)
  dy <- num("radyear"); dm <- num("radmonth")
  iy[!iy %in% 1990:2030] <- NA_real_; im[!im %in% 1:12] <- NA_real_
  dy[!dy %in% 1900:2030] <- NA_real_; dm[!dm %in% 1:12] <- NA_real_
  # 利用死亡/访谈日期区间的非重叠判定矛盾，不虚构缺失月或死亡日。
  death_latest <- dy + ifelse(is.na(dm), 1, dm / 12)
  interview_earliest <- iy + ifelse(is.na(im), 0, (im - 1) / 12)
  d$death_date_before_visit <- !is.na(death_latest) & !is.na(interview_earliest) &
    death_latest <= interview_earliest & d$iwstat %in% c(1, 4)
  d$death_year_source <- dy; d$death_month_source <- dm
  ordered <- order(as.character(d[[id_name]]), d$wave)
  stopifnot(!anyDuplicated(d[c(id_name, "wave")]), nrow(d) %% 4 == 0)
  sm <- matrix(d$iwstat[ordered], ncol = 4, byrow = TRUE)
  dc <- if (cohort == "HRS") c(2, 3, 5, 6) else c(5, 6)
  dead <- matrix(sm %in% dc, ncol = 4)
  prior_death <- cbind(FALSE, t(apply(dead[, 1:3, drop = FALSE], 1, cummax)))
  d$status_after_death <- FALSE
  d$status_after_death[ordered] <- as.vector(t(prior_death & matrix(sm %in% c(1,4), ncol = 4)))
  time <- iy + ifelse(is.na(im), .5, (im - .5) / 12)
  time[!d$iwstat %in% 1] <- NA_real_
  tt <- matrix(time[ordered], ncol = 4, byrow = TRUE)
  tconf <- matrix(FALSE, nrow = nrow(tt), ncol = 4)
  previous <- tt[, 1]
  for (k in 2:4) {
    tconf[, k] <- !is.na(tt[, k]) & !is.na(previous) & tt[, k] <= previous
    previous <- ifelse(is.na(previous), tt[, k], ifelse(is.na(tt[, k]), previous, pmax(previous, tt[, k])))
  }
  d$time_order_conflict <- FALSE
  d$cumulative_time_conflict <- FALSE
  d$time_order_conflict[ordered] <- as.vector(t(tconf))
  d$cumulative_time_conflict[ordered] <- as.vector(t(t(apply(tconf, 1, cummax)) > 0))
  d
}

mask_health_nonvisits <- function(data_long, frailty_vars_base, vars_by_wave, cohort, id_name, context) {
  # 原变量清单不变；结构性未测和未完成访谈保持 NA，不做健康数据插补。
  for (v in frailty_vars_base) {
    if (!v %in% names(data_long)) data_long[[v]] <- NA_real_
    data_long[[v]] <- safe_numeric(data_long[[v]])
  }
  for (w in names(vars_by_wave)) {
    absent <- setdiff(frailty_vars_base, vars_by_wave[[w]])
    for (v in absent) data_long[data_long$wave == as.integer(w), v] <- NA_real_
  }
  invalid_visit <- !data_long$iwstat %in% 1 | data_long$death_date_before_visit | data_long$status_after_death
  data_long[invalid_visit, frailty_vars_base] <- NA_real_
  bmi_var <- intersect(c("mbmi", "pmbmi", "bmi"), frailty_vars_base)
  stopifnot(length(bmi_var) == 1L)
  data_long$bmi_original_value <- data_long[[bmi_var]]
  data_long$bmi_nonpositive <- !is.na(data_long[[bmi_var]]) & data_long[[bmi_var]] <= 0
  manifest <- read.csv(cafi_bmi_qc_path(), colClasses = "character")
  manifest <- manifest[manifest$cohort == cohort, , drop = FALSE]
  key <- paste0(as.character(data_long[[id_name]]), "@", data_long$wave)
  selected <- match(key, paste0(manifest$raw_id, "@", manifest$wave))
  data_long$bmi_confirmed_error <- !is.na(selected)
  if (any(data_long$bmi_confirmed_error)) {
    i <- which(data_long$bmi_confirmed_error)
    observed <- data_long[[bmi_var]][i]
    recorded <- as.numeric(manifest$original_bmi[selected[i]])
    stopifnot(all(is.na(observed) | abs(observed - recorded) < 1e-4))
  }
  data_long[[bmi_var]][data_long$bmi_nonpositive | data_long$bmi_confirmed_error] <- NA_real_
  score_max <- c(cesd10 = 30, cesd10b = 30, cesd = 8, eurod = 12)
  for (v in intersect(names(score_max), frailty_vars_base))
    data_long[[v]][!is.na(data_long[[v]]) & data_long[[v]] > score_max[[v]]] <- NA_real_
  data_long$ragender[!data_long$ragender %in% c(1, 2)] <- NA_real_
  data_long
}

validate_deficits <- function(defect_df, frailty_vars_base) {
  for (v in paste0(frailty_vars_base, "_defect")) {
    if (!v %in% names(defect_df)) defect_df[[v]] <- NA_real_
    defect_df[[v]] <- binary_value(defect_df[[v]])
  }
  defect_df
}

cohort_endpoint <- function(d, cohort) {
  d <- d[order(d$id, d$wave_index), , drop = FALSE]
  n_id <- length(unique(d$id))
  stopifnot(nrow(d) == n_id * 4, !anyDuplicated(d[c("id", "wave_index")]))
  stat <- matrix(d$status, ncol = 4, byrow = TRUE)
  death_codes <- if (cohort == "HRS") c(2, 3, 5, 6) else c(5, 6)
  dead <- matrix(stat %in% death_codes, ncol = 4)
  alive <- matrix(stat %in% c(1, 4), ncol = 4)
  previous_dead <- cbind(FALSE, t(apply(dead[, 1:3, drop = FALSE], 1, cummax)))
  conflict <- (alive & previous_dead) | matrix(d$death_date_before_visit, ncol = 4, byrow = TRUE)
  cumulative_conflict <- t(apply(conflict, 1, cummax)) > 0
  cumulative_death <- t(apply(dead, 1, cummax)) > 0
  status_known <- ifelse(cumulative_death, 1L, ifelse(alive, 0L, NA_integer_))
  status_known[cumulative_conflict] <- NA_integer_
  if (cohort == "ELSA") status_known[,] <- NA_integer_
  d$death_at_wave <- as.integer(as.vector(t(dead)))
  d$death <- as.vector(t(status_known))
  d$cumulative_conflict <- as.vector(t(cumulative_conflict))
  d$ever_status_conflict <- rep(rowSums(conflict) > 0, each = 4)
  nextout <- cbind(status_known[, 2:4, drop = FALSE], NA_integer_)
  nextout[cumulative_death | cumulative_conflict] <- NA_integer_
  d$nextwave_outcome <- as.vector(t(nextout))
  yrs <- matrix(d$year, ncol = 4, byrow = TRUE)
  d$nextwave_year <- as.vector(t(cbind(yrs[, 2:4, drop = FALSE], NA_real_)))
  d$target_nextwave <- rep(status_known[, 2], each = 4)
  d$target_lastwave <- rep(status_known[, 4], each = 4)
  d
}

standardise_cohort <- function(data_long, defect_df, cohort, id_name, age_name,
                               drink_name, marital_name, education_name, income_name,
                               waves, years, time_year_name, time_month_name,
                               frailty_vars_base, vars_by_wave) {
  mapping <- original_item_mapping(cohort, frailty_vars_base)
  d <- data_long
  # 原数据及其缺陷矩阵以同一 ID/波次连接，不依赖当前行顺序。
  deficits <- defect_df[, c(id_name, "wave", paste0(frailty_vars_base, "_defect")), drop = FALSE]
  d <- dplyr::left_join(d, deficits, by = c(id_name, "wave"))
  getnum <- function(v) if (v %in% names(d)) safe_numeric(d[[v]]) else rep(NA_real_, nrow(d))
  out <- data.frame(id = paste0(cohort, ":", as.character(d[[id_name]])), raw_id = as.character(d[[id_name]]),
                    cohort = cohort, wave = d$wave, wave_index = match(d$wave, waves),
                    age = getnum(age_name), gender = getnum("ragender"),
                    sex = ifelse(getnum("ragender") == 1, "Male", ifelse(getnum("ragender") == 2, "Female", NA)),
                    status = getnum("iwstat"), iwstat = getnum("iwstat"),
                    CAFI = d$CAFI, n_items = d$n_items, n_expected = d$n_expected,
                    frac_observed = d$frac_observed, chronic_count = d$chronic_count,
                    smoking = binary_value(getnum("smoken")), stringsAsFactors = FALSE)
  out$death_date_before_visit <- d$death_date_before_visit
  out$status_after_death <- d$status_after_death
  out$time_order_conflict <- d$time_order_conflict
  out$cumulative_time_conflict <- d$cumulative_time_conflict
  out$death_year_source <- d$death_year_source
  out$death_month_source <- d$death_month_source
  out$bmi_original_value <- d$bmi_original_value
  out$bmi_nonpositive <- d$bmi_nonpositive
  out$bmi_confirmed_error <- d$bmi_confirmed_error
  out$observed_visit <- out$status %in% 1 & !out$death_date_before_visit & !out$status_after_death
  drinking <- getnum(drink_name)
  allowed <- switch(cohort, CHARLS = 0:9, HRS = 0:7, SHARE = 0:4, KLoSA = 0:4, ELSA = 0:7)
  out$drinking <- ifelse(drinking %in% allowed, as.numeric(drinking > 0), NA_real_)
  marital <- getnum(marital_name)
  yes <- if (cohort == "HRS") c(1, 2, 3) else c(1, 3)
  no <- if (cohort == "HRS") c(4, 5, 6, 7, 8) else c(4, 5, 7, 8)
  out$married <- ifelse(marital %in% yes, 1, ifelse(marital %in% no, 0, NA_real_))
  educ <- getnum(education_name)
  lo <- switch(cohort, CHARLS = 1:5, HRS = c(1, 2), 1)
  hi <- switch(cohort, CHARLS = 6:10, HRS = 3:5, c(2, 3))
  out$education <- ifelse(educ %in% hi, 1, ifelse(educ %in% lo, 0, NA_real_))
  out$income_original_currency <- getnum(income_name)
  out$year <- years[out$wave_index]
  ty <- getnum(time_year_name); tm <- getnum(time_month_name)
  ty[!ty %in% 1990:2030] <- NA_real_; tm[!tm %in% 1:12] <- NA_real_
  out$interview_year <- ty; out$interview_month <- tm
  out$interview_time <- ifelse(is.na(ty), NA_real_, ty + ifelse(is.na(tm), .5, (tm - .5) / 12))
  out$time_precision <- ifelse(is.na(ty), "missing", ifelse(is.na(tm), "year", "month"))
  out$interview_time[!out$observed_visit] <- NA_real_
  for (v in item_columns) out[[v]] <- NA_real_
  for (j in seq_len(nrow(mapping))) out[[mapping$item[j]]] <- d[[paste0(mapping$original_variable[j], "_defect")]]
  # 只回退BMI这一项的源值处理，其他修订保持一致，用来量化数据QC的影响。
  original_bmi_items <- out[item_columns]
  original_bmi_items$item_bmi <- ifelse(out$observed_visit & !is.na(out$bmi_original_value),
                                       as.numeric(out$bmi_original_value < 18.5 | out$bmi_original_value > 30), NA_real_)
  out$n_items_BMI_original <- rowSums(!is.na(original_bmi_items))
  out$CAFI_BMI_original <- ifelse(out$n_items_BMI_original / out$n_expected >= .70,
                                 rowSums(original_bmi_items, na.rm = TRUE) / out$n_items_BMI_original, NA_real_)
  out$item_availability_mask <- apply(!is.na(out[item_columns]), 1, function(x) paste0(as.integer(x), collapse = ""))
  dep <- out$item_depression
  out$CAFI_no_depression <- ifelse(out$n_items - !is.na(dep) > 0,
                                  (rowSums(out[item_columns], na.rm = TRUE) - ifelse(is.na(dep), 0, dep)) /
                                    (out$n_items - !is.na(dep)), NA_real_)
  out$CAFI_no_depression[is.na(out$CAFI)] <- NA_real_
  # 辅助18域仅作可比性检查，从不决定纳入，也不替代原评分。
  common <- paste0("item_", c(item_domains[1:8], "dressing", "bathing", "eating", "bed_transfer", "toileting", "money", "medication", "shopping", "meals", "depression"))
  nc <- rowSums(!is.na(out[common])); out$n_items_common18 <- nc
  out$CAFI_common18 <- ifelse(nc / 18 >= .7, rowSums(out[common], na.rm = TRUE) / nc, NA_real_)
  out <- cohort_endpoint(out, cohort)
  first <- out[out$wave_index == 1, , drop = FALSE]
  eligible <- first$observed_visit & !is.na(first$age) & first$age >= 50 & !is.na(first$CAFI)
  eligibility <- first[c("id", "cohort", "raw_id", "age", "status", "death_date_before_visit", "n_items", "n_expected", "frac_observed", "CAFI")]
  eligibility$baseline_eligible <- eligible
  eligibility$baseline_eligible_BMI_original <- first$observed_visit & !is.na(first$age) & first$age >= 50 & !is.na(first$CAFI_BMI_original)
  eligibility$CAFI_BMI_original <- first$CAFI_BMI_original
  bmi_comparison <- out[out$bmi_confirmed_error | out$bmi_nonpositive,
    c("id", "cohort", "wave", "wave_index", "bmi_original_value", "bmi_nonpositive", "bmi_confirmed_error",
      "n_items", "n_items_BMI_original", "n_expected", "CAFI", "CAFI_BMI_original")]
  quality <- out[out$death_date_before_visit | out$status_after_death | out$time_order_conflict,
    c("id", "cohort", "wave", "wave_index", "status", "interview_year", "interview_month", "death_year_source",
      "death_month_source", "death_date_before_visit", "status_after_death", "time_order_conflict", "cumulative_time_conflict")]
  out <- out[out$id %in% first$id[eligible], , drop = FALSE]
  base <- out[out$wave_index == 1, , drop = FALSE]
  for (index in c(2, 4)) {
    suffix <- if (index == 2) "nextwave" else "lastwave"
    end <- out[out$wave_index == index, , drop = FALSE]
    end <- end[match(base$id, end$id), ]
    actual <- end$interview_time - base$interview_time
    nominal <- years[index] - years[1]
    bad_interval <- (is.finite(actual) & actual <= 0) | end$cumulative_time_conflict
    base[[paste0(suffix, "_horizon_years")]] <- ifelse(bad_interval, NA_real_, ifelse(is.finite(actual) & actual > 0, actual, nominal))
    base[[paste0(suffix, "_horizon_source")]] <- ifelse(bad_interval, "time_order_conflict", ifelse(is.finite(actual) & actual > 0, "observed_interview_interval", "nominal_wave_interval"))
  }
  # 0/1状态没有个人死亡日，时距描述不作为精确事件/删失时间。
  available <- dplyr::bind_rows(lapply(seq_along(waves), function(k) {
    v <- vars_by_wave[[as.character(waves[k])]]
    data.frame(cohort = cohort, wave = waves[k], wave_index = k, original_items = length(frailty_vars_base),
               n_expected = length(v), measurable_domains = paste(mapping$item[match(v, mapping$original_variable)], collapse = ";"))
  }))
  list(long = out, baseline = base, eligibility = eligibility, mapping = mapping, availability = available,
       bmi_comparison = bmi_comparison, quality = quality)
}

export_cohort <- function(result, cohort, context) {
  saveRDS(result, file.path(context$root, "data/cohorts", paste0(cohort, "_data_bundle.rds")))
  saveRDS(result$long, file.path(context$root, "data/cohorts", paste0("data_long_with_CAFI_", tolower(cohort), ".rds")))
  write.csv(result$availability, file.path(context$root, "results/tables/data", paste0(cohort, "_availability.csv")), row.names = FALSE)
  write.csv(result$eligibility, file.path(context$root, "results/tables/data", paste0(cohort, "_baseline_eligibility.csv")), row.names = FALSE)
  write.csv(result$bmi_comparison, file.path(context$root, "results/tables/data", paste0(cohort, "_BMI_QC_comparison.csv")), row.names = FALSE)
  write.csv(result$quality, file.path(context$root, "results/tables/data", paste0(cohort, "_date_status_quality_flags.csv")), row.names = FALSE)
  p <- ggplot2::ggplot(result$long[result$long$observed_visit, ], ggplot2::aes(x = CAFI)) +
    ggplot2::geom_histogram(binwidth = .05, fill = "steelblue", colour = "white", na.rm = TRUE) +
    ggplot2::facet_wrap(~wave_index, nrow = 2) + ggplot2::theme_bw(base_size = 12) +
    ggplot2::labs(title = paste(cohort, "original-item CAFI"), x = "CAFI (observed deficits / observed items)", y = "Participants")
  ggplot2::ggsave(file.path(context$root, "results/figures/data", paste0(cohort, "_CAFI_histogram.png")), p, width = 8, height = 5, dpi = 180)
  cat(cohort, ": retained baseline =", nrow(result$baseline), "; long rows =", nrow(result$long), "\n")
  invisible(result)
}
