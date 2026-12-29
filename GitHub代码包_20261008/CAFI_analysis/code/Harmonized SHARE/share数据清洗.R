# 本文件直接以 source_backup/Harmonized SHARE/share数据清洗.R 为起点逐块修订。
# 所有输出限于当前新目录，原数据只读；原脚本全文另存于 source_backup。
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(haven); library(ggplot2) })
revision_root <- Sys.getenv("CAFI_REVISION_ROOT", unset = getwd())
source(file.path(revision_root, "code", "data_helpers.R"), local = TRUE)
context <- revision_context()
cohort <- "SHARE"
raw_id_name <- "mergeid"
waves <- 4:7
nominal_years <- c(2011,2013,2015,2017)
time_year_name <- "iwy"
time_month_name <- "iwm"
# 1. 读取原始 Harmonized / RAND 数据（路径只读；变量定义后仅读所需列）
input_path <- file.path(context$original, "Harmonized SHARE/H_SHARE_f2.dta")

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
  dress = paste0("r", 4:7, "dressa"),
  bath = paste0("r", 4:7, "batha"),
  eat = paste0("r", 4:7, "eata"),
  bed = paste0("r", 4:7, "beda"),
  toilet = paste0("r", 4:7, "toilta"),
  urina = paste0("r", 4:7, "urinai"), # 失禁域保持；不以尿垫使用替代
  moneya = paste0("r", 4:7, "moneya"),
  medsa = paste0("r", 4:7, "medsa"),
  shopa = paste0("r", 4:7, "shopa"),
  mealsa = paste0("r", 4:7, "mealsa"),
  phonea = paste0("r", 4:7, "phonea"),
  activity = paste0("r", 4:7, "mdactx"),
  hlthlm = paste0("r", 4:7, "hlthlma")
)

# 营养代谢
nutrition <- list(
  bmi = paste0("r", 4:7, "bmi")
)



# 心理情绪（改用 CESD 总分）
psycho <- list(
  cesdscore = paste0("r", 4:7, "eurod")
)

# 社会支持
social <- list(
  recare_adl = paste0("h", 4:7, "rcaany")
)



# 文化适配
cultural <- list(
  hosp = paste0("r", 4:7, "hosp1y"),
  doctor = paste0("r", 4:7, "doctor1y"),
  nhmliv = paste0("r", 4:7, "nhmliv")
  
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
data_sub <- dat %>% select(mergeid, all_of(existing_vars))
# 转为长格式
prefixes <- c("r", "h")
data_list <- list()
for (p in prefixes) {
  wave_cols <- grep(paste0("^", p, "[4-7]"), names(data_sub), value = TRUE)
  if (length(wave_cols) > 0) {
    data_list[[p]] <- data_sub %>%
      select(mergeid, all_of(wave_cols)) %>%
      pivot_longer(
        cols = -mergeid,
        names_to = c("prefix", "wave", ".value"),
        names_pattern = paste0("^(", p, ")([4-7])(.*)$"),
        values_drop_na = FALSE
      ) %>%
      mutate(wave = as.integer(wave))
  }
}
# 合并 r 和 h（保证 toany 不丢失），并删除 prefix 列
data_long <- full_join(data_list[["r"]], data_list[["h"]], by = c("mergeid", "wave")) %>%
  select(-prefix.x) %>%
  select(-prefix.y) # 这里直接删掉 prefix 列 我删除了toany所以不存在h了你帮我修改一下
# 提取时不变变量
all_wave_cols <- unlist(lapply(prefixes, function(p) grep(paste0("^", p, "[4-7]"), names(data_sub), value = TRUE)))
time_invariant <- data_sub %>%
  select(-all_of(all_wave_cols)) %>%
  distinct(mergeid, .keep_all = TRUE)

# 最终合并
data_long <- data_long %>% left_join(time_invariant, by = "mergeid")

# ================== 定义衰弱指数涉及的变量（基础名称） ==================
frailty_vars_base <- c(
  # 慢性病
  "hibpe", "diabe", "cancre", "lunge", "hearte", "stroke", "psyche",
  "arthre", 
  # 躯体功能
  "gripsum", "dressa", "batha", "eata", "beda", "toilta", "urinai","moneya","medsa","shopa","mealsa","phonea","mdactx", "hlthlma",
  # 营养代谢
  "bmi",
  # 心理情绪
  "eurod",
  # 社会支持
  "rcaany",
  # 文化适配
  "hosp1y", "doctor1y", "nhmliv"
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
defect_df <- data_long_filtered %>% select(mergeid, wave)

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
if ("bmi" %in% names(data_long_filtered)) {
  defect_df$bmi_defect <- defect_continuous(data_long_filtered$bmi, 18.5, 30)
}

# hlthlma——修复因子
if ("hlthlma" %in% names(data_long_filtered)) {
  defect_df$hlthlma_defect <- as.numeric(as.character(data_long_filtered$hlthlma))
}

# CES-D 总分——你这段本来就对，不动
if ("eurod" %in% names(data_long_filtered)) {
  defect_df$eurod_defect <- ifelse(data_long_filtered$eurod >= 4, 1, 0)
}

# 社会支持——修复因子
if ("rcaany" %in% names(data_long_filtered)) {
  defect_df$rcaany_defect <- as.numeric(as.character(data_long_filtered$rcaany))
}

# 文化适配——全部修复因子
if ("hosp1y" %in% names(data_long_filtered)) {
  defect_df$hosp1y_defect <- as.numeric(as.character(data_long_filtered$hosp1y))
}
if ("doctor1y" %in% names(data_long_filtered)) {
  defect_df$doctor1y_defect <- as.numeric(as.character(data_long_filtered$doctor1y))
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
  
  cafi_list[[as.character(w)]] <- df_wave %>% select(mergeid, wave, CAFI, n_items, n_expected, frac_observed)
}
# 合并所有波次
cafi_long <- bind_rows(cafi_list)

# 匹配回原数据
data_long_filtered <- data_long_filtered %>%
  left_join(cafi_long, by = c("mergeid", "wave"))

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
