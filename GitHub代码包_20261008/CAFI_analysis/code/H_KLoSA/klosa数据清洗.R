# 本文件直接以 source_backup/H_KLoSA/klosa数据清洗.R 为起点逐块修订。
# 所有输出限于当前新目录，原数据只读；原脚本全文另存于 source_backup。
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(haven); library(ggplot2) })
revision_root <- Sys.getenv("CAFI_REVISION_ROOT", unset = getwd())
source(file.path(revision_root, "code", "data_helpers.R"), local = TRUE)
context <- revision_context()
cohort <- "KLoSA"
raw_id_name <- "pid"
waves <- 4:7
nominal_years <- c(2012,2014,2016,2018)
time_year_name <- "iwy"
time_month_name <- "iwm"
# 1. 读取原始 Harmonized / RAND 数据（路径只读；变量定义后仅读所需列）
input_path <- file.path(context$original, "H_KLoSA/H_KLoSA_e2.dta")

# ================== 定义需要提取的变量 ==================
# 协变量（修改：smokev → smoken，drinkv → drinkr_c）
covariates <- list(
  age = paste0("r", 4:7, "agey"),
  gender = "ragender",
  smoke = paste0("r", 4:7, "smoken"),
  drink = paste0("r", 4:7, "drinkx"),
  marital = paste0("r", 4:7, "mstat"),
  education = "raeducl",
  income = paste0("r", 4:7, "itearn"),
  iwstat = paste0("r", 4:7, "iwstat"),
  # 慢病计数变量
  bloodpressure = paste0("r", 4:7, "hibpe"),
  diabetes = paste0("r", 4:7, "diabe"),
  cancer = paste0("r", 4:7, "cancre"),
  lungdisease = paste0("r", 4:7, "lunge"),
  heartproblem = paste0("r", 4:7, "hearte"),
  stroke = paste0("r", 4:7, "stroke"),
  psychproblem = paste0("r", 4:7, "psyche"),
  arthritis = paste0("r", 4:7, "arthre")
  
)

# 躯体功能指标（删除 walk1kma, balance；新增 gripsum, hlthlm）
physical <- list(
  grip = paste0("r", 4:7, "gripsum"),
  dress = paste0("r", 4:7, "dressb"),
  bath = paste0("r", 4:7, "bathb"),
  eat = paste0("r", 4:7, "eatb"),
  bed = paste0("r", 4:7, "bedb_k"),
  toilet = paste0("r", 4:7, "toiltb"),
  urina = paste0("r", 4:7, "urinai"),
  moneya = paste0("r", 4:7, "moneyb"),
  medsa = paste0("r", 4:7, "medsb"),
  shopa = paste0("r", 4:7, "shopb"),
  mealsa = paste0("r", 4:7, "mealsb"),
  phonea = paste0("r", 4:7, "phoneb"),
  activity = paste0("r", 4:7, "vigact"),
  hlthlm = paste0("r", 4:7, "hlthlm")
)

# 营养代谢
nutrition <- list(
  bmi = paste0("r", 4:7, "bmi")
)

# 心理情绪（改用 CESD 总分）
psycho <- list(
  cesdscore = c("r4cesd10a", paste0("r", 5:7, "cesd10b"))
)
# 社会支持
social <- list(
  recare_adl = paste0("r", 4:7, "rcaany")
)



# 文化适配
cultural <- list(
  hosp = paste0("r", 4:7, "hcfcl2y"),
  doctor = paste0("r", 4:7, "doctor")
  
)

# ================== 提取数据并转换为长格式 ==================
# 所有需要提取的变量
all_vars <- unique(c(
  unlist(covariates),
  unlist(physical),
  unlist(nutrition),
  unlist(psycho),
  unlist(social),
  unlist(cultural)
))

# 本次新增：实际访谈年/月，仅用于时间；不属于评分项目。
all_vars <- unique(c(all_vars, paste0("r", waves, "iwy"), paste0("r", waves, "iwm"), "radyear", "radmonth"))
dat <- haven::read_dta(input_path, col_select = tidyselect::any_of(c(raw_id_name, all_vars)))
status_labels <- attr(dat[[paste0("r", waves[1], "iwstat")]], "labels")
existing_vars <- intersect(all_vars, names(dat))
data_sub <- dat %>% select(pid, all_of(existing_vars))
names(data_sub)[names(data_sub) == "r4cesd10a"] <- "r4cesd10b"
# 转为长格式
prefixes <- c("r", "h")
data_list <- list()
for (p in prefixes) {
  wave_cols <- grep(paste0("^", p, "[4-7]"), names(data_sub), value = TRUE)
  if (length(wave_cols) > 0) {
    data_list[[p]] <- data_sub %>%
      select(pid, all_of(wave_cols)) %>%
      pivot_longer(
        cols = -pid,
        names_to = c("prefix", "wave", ".value"),
        names_pattern = paste0("^(", p, ")([4-7])(.*)$"),
        values_drop_na = FALSE
      ) %>%
      mutate(wave = as.integer(wave))
  }
}

# 只保留 data_list[["r"]]，因为 h（toany）已被删除，不需要合并
data_long <- data_list[["r"]]

# 如果有 prefix 列就删除（如果没有也不报错）
if ("prefix" %in% colnames(data_long)) {
  data_long <- data_long %>% select(-prefix)
}


# 提取时不变变量
all_wave_cols <- unlist(lapply(prefixes, function(p) grep(paste0("^", p, "[4-7]"), names(data_sub), value = TRUE)))
time_invariant <- data_sub %>%
  select(-all_of(all_wave_cols)) %>%
  distinct(pid, .keep_all = TRUE)

# 最终合并
data_long <- data_long %>% left_join(time_invariant, by = "pid")
data_long$nhmliv <- NA_real_ # 原清单项目仍保留；未调查不伪造为无缺陷

# ================== 定义衰弱指数涉及的变量（基础名称） ==================
frailty_vars_base <- c(
  # 慢性病
  "hibpe", "diabe", "cancre", "lunge", "hearte", "stroke", "psyche",
  "arthre",
  # 躯体功能
  "gripsum", "dressb", "bathb", "eatb", "bedb_k", "toiltb","urinai", "moneyb","medsb","shopb","mealsb","phoneb","vigact", "hlthlm",
  # 营养代谢
  "bmi",
  # 心理情绪
  "cesd10b",
  # 社会支持
  "rcaany",
  # 文化适配
  "hcfcl2y", "doctor", "nhmliv"
)

# ================== 定义各波次变量存在性 ==================
# 原项目不删减，另列每一波实际可测项目，结构缺测不进入该波分母。
vars_by_wave <- observed_item_sets(frailty_vars_base, cohort, waves)
for (v in frailty_vars_base) if (!v %in% names(data_long)) data_long[[v]] <- NA_real_
frailty_vars <- frailty_vars_base
stopifnot(!anyDuplicated(data_long[c(raw_id_name, "wave")]))

# ================== 计算每个ID的缺失率（修订：只作逐访视检查） ==================
# 不再依据未来四轮完整程度筛选；正式入组在缺陷编码后仅使用基线条件。
missing_by_id <- visit_missingness(data_long, raw_id_name, vars_by_wave)
write.csv(missing_by_id, file.path(context$root, "results/tables/data", paste0(cohort, "_raw_missingness_by_visit.csv")), row.names = FALSE)
data_long <- visit_quality_flags(data_long, raw_id_name, cohort, time_year_name, time_month_name)
data_long_filtered <- mask_health_nonvisits(data_long, frailty_vars_base, vars_by_wave, cohort, raw_id_name, context)

# ================== 计算慢性病数量 ==================
chronic_vars <- c("hibpe", "diabe", "cancre", "lunge", "hearte", "stroke", "psyche", "arthre")
chronic_matrix <- as.data.frame(lapply(data_long_filtered[chronic_vars], binary_value))
data_long_filtered$chronic_count <- ifelse(rowSums(!is.na(chronic_matrix)) == length(chronic_vars),
                                          rowSums(chronic_matrix, na.rm = TRUE), NA_real_)

# ================== 插补前预处理（修订） ==================
# 数值型与负值缺失码已在mask_health_nonvisits处理，保留受访者真实缺测。
vars_to_impute <- character(0)

# ================== 按波次进行 MICE 插补（修订为不插补评分） ==================
# 停用对全部波次、死亡行和失访行的MICE，避免重建未实际测量的健康状态。
# 预测协变量的训练集内处理由预测章节承担；此处评分只用观察到的原项目。

# ================== 插补后数据检查（修订为观察数据检查） ==================
missing_summary <- data_long_filtered %>% summarise(across(all_of(frailty_vars_base), ~sum(is.na(.x))))
write.csv(missing_summary, file.path(context$root, "results/tables/data", paste0(cohort, "_observed_item_missingness.csv")), row.names = FALSE)

# ================== 缺陷得分转换（完整修复版 · 保留你原始0/1逻辑） ==================
defect_df <- data_long_filtered %>% select(pid, wave)

# 慢性病 0=无，1=有（修复因子问题）
chronic_vars <- c("hibpe", "diabe", "cancre", "lunge", "hearte", "stroke", 
                  "psyche", "arthre"
                  )
for (var in chronic_vars) {
  if (var %in% names(data_long_filtered)) {
    defect_df[[paste0(var, "_defect")]] <- as.numeric(as.character(data_long_filtered[[var]]))
  }
}

# 躯体功能（ADL 和活动直接 0=无，1=有，修复因子问题）
adl_vars <- c("dressb", "bathb", "eatb", "bedb_k", "toiltb","urinai", "moneyb","medsb","shopb","mealsb","phoneb")
for (var in adl_vars) {
  if (var %in% names(data_long_filtered)) {
    defect_df[[paste0(var, "_defect")]] <- as.numeric(as.character(data_long_filtered[[var]]))
  }
}

# 握力（gripsum）——你这段本来就对
if ("gripsum" %in% names(data_long_filtered) & "ragender" %in% names(data_long_filtered)) {
  defect_df$gripsum_defect <- ifelse(
    data_long_filtered$ragender == 1,
    ifelse(data_long_filtered$gripsum < 26, 1, 0),
    ifelse(data_long_filtered$gripsum < 16, 1, 0)
  )
}

# BMI——你这段本来就对
defect_continuous <- function(x, lower_thresh, upper_thresh) {
  ifelse(is.na(x), NA, ifelse(x < lower_thresh | x > upper_thresh, 1, 0))
}
if ("bmi" %in% names(data_long_filtered)) {
  defect_df$bmi_defect <- defect_continuous(data_long_filtered$bmi, 18.5, 30)
}

# hlthlm——修复因子
if ("hlthlm" %in% names(data_long_filtered)) {
  defect_df$hlthlm_defect <- as.numeric(as.character(data_long_filtered$hlthlm))
}

# CES-D 总分——你这段本来就对，不动
if ("cesd10b" %in% names(data_long_filtered)) {
  defect_df$cesd10b_defect <- ifelse(data_long_filtered$cesd10b >= 10, 1, 0)
}

# 社会支持——修复因子
if ("rcaany" %in% names(data_long_filtered)) {
  defect_df$rcaany_defect <- as.numeric(as.character(data_long_filtered$rcaany))
}

# 文化适配——全部修复因子
if ("hcfcl2y" %in% names(data_long_filtered)) {
  defect_df$hcfcl2y_defect <- as.numeric(as.character(data_long_filtered$hcfcl2y))
}
if ("doctor" %in% names(data_long_filtered)) {
  defect_df$doctor_defect <- as.numeric(as.character(data_long_filtered$doctor))
}
if ("nhmliv" %in% names(data_long_filtered)) {
  defect_df$nhmliv_defect <- as.numeric(as.character(data_long_filtered$nhmliv))
}

# ================== 🔥 在这里加入 vigact（0=缺陷，和toany一样反转） ==================
if ("vigact" %in% names(data_long_filtered)) {
  # 规则：vigact = 0 → 缺陷(1)；vigact = 1 → 无缺陷(0)
  defect_df$vigact_defect <- ifelse(data_long_filtered$vigact == 0, 1, 
                                     ifelse(data_long_filtered$vigact == 1, 0, NA))
}
# 最后统一确保数值型；有效二分类限制到0/1，其余保留NA
defect_df <- defect_df %>%
  mutate(across(ends_with("_defect"), ~ as.numeric(.x)))
# ================== 计算 CAFI（1=缺陷，完全匹配手动计算） ==================

# 本次新增：拒绝无效二分类码；保证清单中的结构缺测域也有缺陷列。
defect_df <- validate_deficits(defect_df, frailty_vars_base)

cafi_list <- list()
all_defect_cols <- grep("_defect$", names(defect_df), value = TRUE)

for (w in unique(defect_df$wave)) {
  valid_vars <- vars_by_wave[[as.character(w)]]
  valid_defect_cols <- intersect(paste0(valid_vars, "_defect"), all_defect_cols)
  
  df_wave <- defect_df %>% filter(wave == w)
  defect_mat <- df_wave[, valid_defect_cols, drop = FALSE]
  
  # 核心正确公式（和你手算一模一样）
  sum_defects <- rowSums(defect_mat == 1, na.rm = TRUE)  # 分子：缺陷条目数
  n_valid     <- rowSums(!is.na(defect_mat))              # 分母：这个人有效答了多少题
  
  # 计算 CAFI
  df_wave$n_items <- n_valid
  df_wave$n_expected <- length(valid_vars)
  df_wave$frac_observed <- n_valid / length(valid_vars)
  df_wave$CAFI <- ifelse(df_wave$frac_observed >= 0.70 & n_valid > 0, sum_defects / n_valid, NA_real_)
  
  cafi_list[[as.character(w)]] <- df_wave %>% select(pid, wave, CAFI, n_items, n_expected, frac_observed)
}

# 合并所有波次
cafi_long <- bind_rows(cafi_list)

# 匹配回原数据
data_long_filtered <- data_long_filtered %>%
  left_join(cafi_long, by = c("pid", "wave"))

# ================== 最终数据检查 ==================
# 保留原输出的数据逻辑，并以统一接口导出；正式年龄筛选仅看第1个分析波次。
result <- standardise_cohort(data_long_filtered, defect_df, cohort, raw_id_name,
  age_name = "agey", drink_name = "drinkx", marital_name = "mstat", education_name = "raeducl",
  income_name = "itearn", waves = waves, years = nominal_years,
  time_year_name = "iwy", time_month_name = "iwm",
  frailty_vars_base = frailty_vars_base, vars_by_wave = vars_by_wave)
stopifnot(all(result$baseline$age >= 50), all(result$baseline$status == 1),
          all(result$baseline$frac_observed >= .70), all(is.na(result$long$CAFI[!result$long$observed_visit])))
result$status_labels <- data.frame(cohort = cohort, code = as.numeric(status_labels), meaning = names(status_labels))
export_cohort(result, cohort, context)
