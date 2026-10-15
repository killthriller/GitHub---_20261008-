# 本文件直接以 source_backup/randhrs1992_2020v2_archive_STATA/hrs数据清洗.R 为起点逐块修订。
# 所有输出限于当前新目录，原数据只读；原脚本全文另存于 source_backup。
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(haven); library(ggplot2) })
revision_root <- Sys.getenv("CAFI_REVISION_ROOT", unset = getwd())
source(file.path(revision_root, "code", "data_helpers.R"), local = TRUE)
context <- revision_context()
cohort <- "HRS"
raw_id_name <- "hhidpn"
waves <- 11:14
nominal_years <- c(2012,2014,2016,2018)
time_year_name <- "iwendy"
time_month_name <- "iwendm"
# 1. 读取原始 Harmonized / RAND 数据（路径只读；变量定义后仅读所需列）
input_path <- file.path(context$original, "randhrs1992_2020v2_archive_STATA/randhrs1992_2020v2.dta")

# ================== 定义需要提取的变量 ==================
# 协变量（修改：smokev → smoken，drinkv → drinkr_c）
covariates <- list(
  age = paste0("r", 11:14, "agey_b"),
  gender = "ragender",
  smoke = paste0("r", 11:14, "smoken"),
  drink = paste0("r", 11:14, "drinkd"),
  marital = paste0("r", 11:14, "mstath"),
  education = "raeduc",
  income = paste0("r", 11:14, "iearn"),
  iwstat = paste0("r", 11:14, "iwstat"),
  # 慢病计数变量
  bloodpressure = paste0("r", 11:14, "hibpe"),
  diabetes = paste0("r", 11:14, "diabe"),
  cancer = paste0("r", 11:14, "cancre"),
  lungdisease = paste0("r", 11:14, "lunge"),
  heartproblem = paste0("r", 11:14, "hearte"),
  stroke = paste0("r", 11:14, "stroke"),
  psychproblem = paste0("r", 11:14, "psyche"),
  arthritis = paste0("r", 11:14, "arthre")
  
)

# 躯体功能指标（删除 walk1kma, balance；新增 gripsum, hlthlm）
physical <- list(
  grip = paste0("r", 11:14, "gripsum"),
  dress = paste0("r", 11:14, "dressa"),
  bath = paste0("r", 11:14, "batha"),
  eat = paste0("r", 11:14, "eata"),
  bed = paste0("r", 11:14, "beda"),
  toilet = paste0("r", 11:14, "toilta"),
  urina = paste0("r", 11:14, "urinai"),
  moneya = paste0("r", 11:14, "moneya"),
  medsa = paste0("r", 11:14, "medsa"),
  shopa = paste0("r", 11:14, "shopa"),
  mealsa = paste0("r", 11:14, "mealsa"),
  phonea = paste0("r", 11:14, "phonea"),
  activity = paste0("r", 11:14, "mdactx"),
  hlthlm = paste0("r", 11:14, "hlthlm")
)

# 营养代谢
nutrition <- list(
  bmi = paste0("r", 11:14, "pmbmi")
)



# 心理情绪（改用 CESD 总分）
psycho <- list(
  cesdscore = paste0("r", 11:14, "cesd")
)

# 社会支持
social <- list(
  recare_adl = paste0("r", 11:14, "rcaany")
)



# 文化适配
cultural <- list(
  hosp = paste0("r", 11:14, "hosp"),
  doctor = paste0("r", 11:14, "doctor"),
  nhmliv = paste0("r", 11:14, "nhmliv")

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
all_vars <- unique(c(all_vars, paste0("r", waves, "iwendy"), paste0("r", waves, "iwendm"), "radyear", "radmonth"))
dat <- haven::read_dta(input_path, col_select = tidyselect::any_of(c(raw_id_name, all_vars)))
status_labels <- attr(dat[[paste0("r", waves[1], "iwstat")]], "labels")
existing_vars <- intersect(all_vars, names(dat))
data_sub <- dat %>% select(hhidpn, all_of(existing_vars))
# 原脚本已声明的HRS补充测量来源；修正路径及rm(dat)后继续引用的错误。
var_list <- c("hhidpn", paste0("r", waves, "gripsum"), paste0("r", waves, "urinai"), paste0("r", waves, "rcaany"))
supplement_path <- file.path(context$original, "randhrs1992_2020v2_archive_STATA/H_HRS_d_stata/H_HRS_d.dta")
data_ <- haven::read_dta(supplement_path, col_select = tidyselect::all_of(var_list))
stopifnot(!anyDuplicated(data_$hhidpn), !anyDuplicated(data_sub$hhidpn))
# 若RAND已有同名域，明确采用原脚本指定的Harmonized测量来源。
data_sub <- data_sub %>% select(-any_of(setdiff(var_list, "hhidpn")))
data_final <- full_join(data_sub, data_, by = "hhidpn")
data_sub <- data_final

# 转为长格式
prefixes <- c("r", "h")
data_list <- list()
for (p in prefixes) {
  # 关键修复：两位数波次 11,12,13,14
  wave_cols <- grep(paste0("^", p, "(11|12|13|14)"), names(data_sub), value = TRUE)
  
  if (length(wave_cols) > 0) {
    data_list[[p]] <- data_sub %>%
      select(hhidpn, all_of(wave_cols)) %>%
      pivot_longer(
        cols = -hhidpn,
        names_to = c("prefix", "wave", ".value"),
        # 关键修复：匹配 前缀 + 两位波次 + 其余内容
        names_pattern = paste0("^(", p, ")(11|12|13|14)(.*)$"),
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
# 不随波次变化的变量
all_wave_cols <- unlist(lapply(prefixes, function(p) {
  grep(paste0("^", p, "(11|12|13|14)"), names(data_sub), value = TRUE)
}))

time_invariant <- data_sub %>%
  select(-all_of(all_wave_cols)) %>%
  distinct(hhidpn, .keep_all = TRUE)

# 最终长格式数据
data_long <- data_long %>% left_join(time_invariant, by = "hhidpn")

# ================== 定义衰弱指数涉及的变量（基础名称） ==================
frailty_vars_base <- c(
  # 慢性病
  "hibpe", "diabe", "cancre", "lunge", "hearte", "stroke", "psyche",
  "arthre", 
  # 躯体功能
  "gripsum", "dressa", "batha", "eata", "beda", "toilta", "urinai","moneya","medsa","shopa","mealsa","phonea","mdactx", "hlthlm",
  # 营养代谢
  "pmbmi",
  # 心理情绪
  "cesd",
  # 社会支持
  "rcaany",
  # 文化适配
  "hosp", "doctor", "nhmliv"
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

# 保留原脚本活动频率的两步编码，5=从不先转为0，再由原缺陷段反转。
data_long_filtered <- data_long_filtered %>% mutate(mdactx = case_when(
  mdactx == 5 ~ 0, mdactx %in% c(1,2,3,4) ~ 1, TRUE ~ NA_real_))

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
defect_df <- data_long_filtered %>% select(hhidpn, wave)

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
adl_vars <- c("dressa", "batha", "eata", "beda", "toilta", "urinai","moneya","medsa","shopa","mealsa","phonea")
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
if ("pmbmi" %in% names(data_long_filtered)) {
  defect_df$pmbmi_defect <- defect_continuous(data_long_filtered$pmbmi, 18.5, 30)
}

# hlthlm——修复因子
if ("hlthlm" %in% names(data_long_filtered)) {
  defect_df$hlthlm_defect <- as.numeric(as.character(data_long_filtered$hlthlm))
}

# CES-D 总分——你这段本来就对，不动
if ("cesd" %in% names(data_long_filtered)) {
  defect_df$cesd_defect <- ifelse(data_long_filtered$cesd >= 4, 1, 0)
}

# 社会支持——修复因子
if ("rcaany" %in% names(data_long_filtered)) {
  defect_df$rcaany_defect <- as.numeric(as.character(data_long_filtered$rcaany))
}

# 文化适配——全部修复因子
if ("hosp" %in% names(data_long_filtered)) {
  defect_df$hosp_defect <- as.numeric(as.character(data_long_filtered$hosp))
}
if ("doctor" %in% names(data_long_filtered)) {
  defect_df$doctor_defect <- as.numeric(as.character(data_long_filtered$doctor))
}
if ("nhmliv" %in% names(data_long_filtered)) {
  defect_df$nhmliv_defect <- as.numeric(as.character(data_long_filtered$nhmliv))
}

# ================== 🔥 在这里加入 mdactx（0=缺陷，和toany一样反转） ==================
if ("mdactx" %in% names(data_long_filtered)) {
  # 规则：mdactx = 0 → 缺陷(1)；mdactx = 1 → 无缺陷(0)
  defect_df$mdactx_defect <- ifelse(data_long_filtered$mdactx == 0, 1, 
                                    ifelse(data_long_filtered$mdactx == 1, 0, NA))
}
# 最后统一确保数值型；有效二分类限制到0/1，其余保留NA
defect_df <- defect_df %>%
  mutate(across(ends_with("_defect"), ~ as.numeric(.x)))
# ================== 最终正确版 CAFI（完全匹配你的 defect_df） ==================
# 规则：
# 所有 xxx_defect 统一：1=缺陷，0=正常（包括 toany_defect）
# NA 不算分子，也不算分母
# 严格按 vars_by_wave 各波次有效变量计算
# ==============================================================================

# 本次新增：拒绝无效二分类码；保证清单中的结构缺测域也有缺陷列。
defect_df <- validate_deficits(defect_df, frailty_vars_base)

cafi_list <- list()
all_defect_cols <- grep("_defect$", names(defect_df), value = TRUE)

for (w in unique(defect_df$wave)) {
  valid_vars <- vars_by_wave[[as.character(w)]]
  valid_defect_cols <- intersect(paste0(valid_vars, "_defect"), all_defect_cols)
  
  df_wave <- defect_df %>% filter(wave == w)
  defect_mat <- df_wave[, valid_defect_cols, drop = FALSE]
  
  # 统一计算：所有缺陷 = 1
  sum_defects <- rowSums(defect_mat == 1, na.rm = TRUE)
  n_valid <- rowSums(!is.na(defect_mat))
  
  # 最终 CAFI
  df_wave$n_items <- n_valid
  df_wave$n_expected <- length(valid_vars)
  df_wave$frac_observed <- n_valid / length(valid_vars)
  df_wave$CAFI <- ifelse(df_wave$frac_observed >= 0.70 & n_valid > 0, sum_defects / n_valid, NA_real_)
  
  cafi_list[[as.character(w)]] <- df_wave %>% select(hhidpn, wave, CAFI, n_items, n_expected, frac_observed)
}
# 合并所有波次
cafi_long <- bind_rows(cafi_list)

# 匹配回原数据
data_long_filtered <- data_long_filtered %>%
  left_join(cafi_long, by = c("hhidpn", "wave"))

# ================== 最终数据检查 ==================
# 保留原输出的数据逻辑，并以统一接口导出；正式年龄筛选仅看第1个分析波次。
result <- standardise_cohort(data_long_filtered, defect_df, cohort, raw_id_name,
  age_name = "agey_b", drink_name = "drinkd", marital_name = "mstath", education_name = "raeduc",
  income_name = "iearn", waves = waves, years = nominal_years,
  time_year_name = "iwendy", time_month_name = "iwendm",
  frailty_vars_base = frailty_vars_base, vars_by_wave = vars_by_wave)
stopifnot(all(result$baseline$age >= 50), all(result$baseline$status == 1),
          all(result$baseline$frac_observed >= .70), all(is.na(result$long$CAFI[!result$long$observed_visit])))
result$status_labels <- data.frame(cohort = cohort, code = as.numeric(status_labels), meaning = names(status_labels))
export_cohort(result, cohort, context)
