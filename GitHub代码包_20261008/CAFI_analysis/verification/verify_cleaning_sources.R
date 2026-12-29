# 独立源值复核：重新读原始dta，逐波逐域编码，不调用清洗helper或执行清洗脚本。
suppressPackageStartupMessages({library(haven); library(dplyr)})
root <- normalizePath(Sys.getenv("CAFI_REVISION_ROOT", getwd()))
original <- normalizePath(Sys.getenv("CAFI_ORIGINAL_ROOT"),mustWork=TRUE)
long <- readRDS(file.path(root, "data/harmonised_long.rds"))
dictionary <- readRDS(file.path(root, "data/dictionary.rds"))
confirmed_bmi <- read.csv(Sys.getenv("CAFI_BMI_QC_FILE"), colClasses = "character")
files <- c(CHARLS = "Harmonized_CHARLS_D/H_CHARLS_D_Data.dta",
           HRS = "randhrs1992_2020v2_archive_STATA/randhrs1992_2020v2.dta",
           SHARE = "Harmonized SHARE/H_SHARE_f2.dta", KLoSA = "H_KLoSA/H_KLoSA_e2.dta",
           ELSA = "Harmonized ELSA/h_elsa_g3.dta")
ids <- c(CHARLS = "ID", HRS = "hhidpn", SHARE = "mergeid", KLoSA = "pid", ELSA = "idauniq")
checks <- list(); anomalies <- list()
num <- function(z) as.numeric(z)
for (cohort in names(files)) {
  mapping <- dictionary$item_mapping[dictionary$item_mapping$cohort == cohort, ]
  waves <- sort(unique(long$wave[long$cohort == cohort]))
  rawvars <- unique(c(ids[[cohort]], "ragender", "radyear", "radmonth", unlist(lapply(waves, function(w) {
    stem <- mapping$original_variable
    if (cohort == "KLoSA" && w == 4) stem[stem == "cesd10b"] <- "cesd10a"
    prefix <- ifelse(cohort == "SHARE" & stem == "rcaany", "h", "r")
    c(paste0(prefix, w, stem), paste0("r", w, c("mheight", "mweight", "iwstat")))
  }))))
  raw <- read_dta(file.path(original, files[[cohort]]), col_select = tidyselect::any_of(rawvars))
  supp <- if (cohort == "HRS") read_dta(file.path(original, "randhrs1992_2020v2_archive_STATA/H_HRS_d_stata/H_HRS_d.dta"),
     col_select = tidyselect::all_of(c("hhidpn", paste0("r", rep(waves, each = 3), rep(c("gripsum", "urinai", "rcaany"), times = 4))))) else NULL
  for (w in waves) {
    d <- long[long$cohort == cohort & long$wave == w, ]
    ix <- match(d$raw_id, as.character(raw[[ids[[cohort]]]]))
    stopifnot(!anyNA(ix))
    gender <- num(raw$ragender[ix])
    for (k in seq_len(nrow(mapping))) {
      original_var <- mapping$original_variable[k]
      item <- mapping$item[k]
      source_var <- paste0(if (cohort == "SHARE" && original_var == "rcaany") "h" else "r", w, original_var)
      if (cohort == "KLoSA" && w == 4 && original_var == "cesd10b") source_var <- "r4cesd10a"
      source_data <- if (cohort == "HRS" && original_var %in% c("gripsum", "urinai", "rcaany")) supp else raw
      source_ix <- match(d$raw_id, as.character(source_data[[ids[[cohort]]]]))
      z <- if (source_var %in% names(source_data)) num(source_data[[source_var]][source_ix]) else rep(NA_real_, nrow(d))
      z[!is.finite(z) | z < 0] <- NA_real_
      expected <- ifelse(z %in% 0:1, z, NA_real_)
      if (item == "item_grip") expected <- ifelse(gender %in% c(1,2) & !is.na(z), as.numeric(z < ifelse(gender == 1,26,16)), NA_real_)
      if (item == "item_bmi") {
        expected <- ifelse(!is.na(z) & z > 0, as.numeric(z < 18.5 | z > 30), NA_real_)
        manifest_keys <- paste(confirmed_bmi$cohort, confirmed_bmi$raw_id, confirmed_bmi$wave, sep = "|")
        flagged <- paste(cohort, d$raw_id, w, sep = "|") %in% manifest_keys
        expected[flagged] <- NA_real_
        extreme <- !is.na(z) & (z < 10 | z > 70)
        if (any(extreme)) {
          h <- paste0("r", w, "mheight"); wt <- paste0("r", w, "mweight")
          anomalies[[length(anomalies) + 1]] <- data.frame(cohort = cohort, id = d$id[extreme], wave = w,
            bmi = z[extreme], height_source = if (h %in% names(raw)) num(raw[[h]][ix[extreme]]) else NA_real_,
            weight_source = if (wt %in% names(raw)) num(raw[[wt]][ix[extreme]]) else NA_real_,
            primary_action = ifelse(z[extreme] <= 0, "nonpositive_BMI_missing", ifelse(flagged[extreme], "source_confirmed_error_missing", "flagged_original_threshold_preserved")))
        }
      }
      if (item == "item_depression") {
        upper <- if (cohort %in% c("CHARLS", "KLoSA")) 30 else if (cohort == "SHARE") 12 else 8
        threshold <- if (cohort %in% c("CHARLS", "KLoSA")) 10 else 4
        expected <- ifelse(!is.na(z) & z <= upper, as.numeric(z >= threshold), NA_real_)
      }
      if (item == "item_activity") expected <- if (cohort %in% c("CHARLS", "KLoSA"))
        ifelse(z %in% 0:1, as.numeric(z == 0), NA_real_) else ifelse(z %in% 1:5, as.numeric(z == 5), NA_real_)
      expected[!d$observed_visit] <- NA_real_
      if ((cohort == "CHARLS" && ((w == 1 && item %in% c("item_telephone","item_institution")) || (w == 4 && item %in% c("item_grip","item_bmi"))))) expected[] <- NA_real_
      if (cohort == "ELSA" && w %in% c(5,7) && item %in% c("item_grip","item_bmi")) expected[] <- NA_real_
      if (cohort == "SHARE" && w > 4 && item == "item_incontinence") expected[] <- NA_real_
      if (cohort == "KLoSA" && item == "item_institution") expected[] <- NA_real_
      actual <- d[[item]]
      equal <- (is.na(expected) & is.na(actual)) | (!is.na(expected) & !is.na(actual) & expected == actual)
      checks[[length(checks) + 1]] <- data.frame(cohort = cohort, wave = w, original_variable = original_var,
        source_variable = source_var, item = item, n_compared = nrow(d), mismatches = sum(!equal), pass = all(equal))
    }
  }
}
checks <- bind_rows(checks)
write.csv(checks, file.path(root, "verification/raw_source_item_recalculation.csv"), row.names = FALSE)
write.csv(bind_rows(anomalies), file.path(root, "verification/BMI_source_values_for_review.csv"), row.names = FALSE)
stopifnot(all(checks$pass))
cat(nrow(checks), "cohort-wave-domain comparisons passed;", sum(checks$n_compared), "source values compared.\n")
