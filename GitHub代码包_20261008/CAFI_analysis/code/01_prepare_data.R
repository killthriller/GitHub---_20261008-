# 五份原清洗脚本副本的独立编排。输入仅为原始 dta，输出仅在本次新目录。
suppressPackageStartupMessages(library(dplyr))
root <- normalizePath(Sys.getenv("CAFI_REVISION_ROOT", getwd()), mustWork = TRUE)
stopifnot(file.exists(file.path(root, 'code/data_helpers.R')))
Sys.setenv(CAFI_REVISION_ROOT = root, CAFI_ORIGINAL_ROOT = Sys.getenv("CAFI_ORIGINAL_ROOT"))
source(file.path(root, "code/data_helpers.R"))
context <- revision_context()
# 重新生成数据前撤销旧冻结信号；所有检查通过后才重新创建。
ready_path <- file.path(root, "verification/DATA_READY.json")
if (file.exists(ready_path)) unlink(ready_path)
scripts <- c(CHARLS = "Harmonized_CHARLS_D/数据清洗最终版.R",
             HRS = "randhrs1992_2020v2_archive_STATA/hrs数据清洗.R",
             SHARE = "Harmonized SHARE/share数据清洗.R",
             KLoSA = "H_KLoSA/klosa数据清洗.R",
             ELSA = "Harmonized ELSA/数据清洗最终版.R")
if (!"--combine-only" %in% commandArgs(trailingOnly = TRUE)) {
  for (cohort in names(scripts)) {
    cat(format(Sys.time()), "running original-script revision:", cohort, "\n")
    e <- new.env(parent = globalenv())
    sys.source(file.path(root, "code", scripts[[cohort]]), envir = e)
    rm(e); gc()
  }
}
bundles <- setNames(lapply(names(scripts), function(cohort)
  readRDS(file.path(root, "data/cohorts", paste0(cohort, "_data_bundle.rds")))), names(scripts))
long <- dplyr::bind_rows(lapply(bundles, `[[`, "long"))
baseline <- dplyr::bind_rows(lapply(bundles, `[[`, "baseline"))
mapping <- dplyr::bind_rows(lapply(bundles, `[[`, "mapping"))
availability <- dplyr::bind_rows(lapply(bundles, `[[`, "availability"))
eligibility <- dplyr::bind_rows(lapply(bundles, `[[`, "eligibility"))
status_labels <- dplyr::bind_rows(lapply(bundles, `[[`, "status_labels"))
measurable <- tidyr::separate_rows(availability[c("cohort", "wave_index", "measurable_domains")], measurable_domains, sep = ";")
names(measurable)[3] <- "domain"
dictionary <- list(items = item_columns, item_mapping = mapping, availability = availability,
                   measurable_domains = measurable,
                   rules = list(main_score = "original item catalogue, >=70% observed among wave-measurable domains",
                                original_items = c(CHARLS = 28, HRS = 28, SHARE = 28, KLoSA = 28, ELSA = 26),
                                baseline = "first analysis wave, status 1, age >=50, valid original-item CAFI",
                                time = "interview year + (month - 0.5)/12; missing month uses year + 0.5; missing year remains NA",
                                death = "HRS: status 2,3,5,6; others:5,6; ELSA disabled for mortality",
                                alive = "status 1 or 4", unknown = "not treated as alive",
                                conflict = "alive status after earlier dead status invalidates endpoint from that wave onwards"))
dictionary$rules$bmi_qc <- "original <18.5 or >30 threshold; nonpositive BMI and 44 fixed source-confirmed entry-error records become missing; no blanket BMI truncation"
checks <- data.frame(check = character(), pass = logical(), detail = character())
check <- function(name, condition, detail = "") {
  checks <<- rbind(checks, data.frame(check = name, pass = isTRUE(condition), detail = detail))
}
check("one baseline per person", !anyDuplicated(baseline$id))
check("one row per person-wave", !anyDuplicated(long[c("id", "wave_index")]))
check("four rows per baseline person", nrow(long) == 4L * nrow(baseline))
check("baseline living interviews", all(baseline$status == 1))
check("baseline age threshold", all(baseline$age >= 50))
check("baseline original coverage threshold", all(baseline$frac_observed >= .70))
check("main scores inside unit interval", all(is.na(long$CAFI) | (long$CAFI >= 0 & long$CAFI <= 1)))
check("nonvisits never assigned health scores", all(is.na(long$CAFI[!long$observed_visit])))
check("ELSA mortality disabled", all(is.na(baseline$target_lastwave[baseline$cohort == "ELSA"])) && all(is.na(baseline$target_nextwave[baseline$cohort == "ELSA"])))
check("28 item interface", identical(names(long)[names(long) %in% item_columns], item_columns))
check("original catalogue four28 ELSA26", identical(as.integer(table(mapping$cohort)[names(dictionary$rules$original_items)]), as.integer(dictionary$rules$original_items)))
item_matrix <- as.matrix(long[item_columns])
check("observed item counts", all(rowSums(!is.na(item_matrix)) == long$n_items))
check("score recomputes from preserved items", all(abs(long$CAFI - rowSums(item_matrix, na.rm = TRUE) / long$n_items) < 1e-12, na.rm = TRUE))
check("all deficits binary or missing", all(is.na(item_matrix) | item_matrix %in% c(0, 1)))
check("HRS supplemented original domains", all(c("item_grip", "item_incontinence", "item_care") %in% mapping$item[mapping$cohort == "HRS"]))
check("KLoSA institution remains unmeasured", all(is.na(long$item_institution[long$cohort == "KLoSA"])))
check("SHARE no urinary pad substitution", all(is.na(long$item_incontinence[long$cohort == "SHARE" & long$wave_index > 1])))
check("ELSA no new hospital or doctor items", all(is.na(long$item_hospital[long$cohort == "ELSA"])) && all(is.na(long$item_doctor[long$cohort == "ELSA"])))
write.csv(checks, file.path(root, "verification/data_integrity_checks.csv"), row.names = FALSE)
stopifnot(all(checks$pass))
saveRDS(long, file.path(root, "data/harmonised_long.rds"))
saveRDS(baseline, file.path(root, "data/baseline.rds"))
saveRDS(dictionary, file.path(root, "data/dictionary.rds"))
write.csv(baseline, file.path(root, "data/baseline.csv"), row.names = FALSE)
write.csv(mapping, file.path(root, "results/tables/original_item_mapping.csv"), row.names = FALSE)
write.csv(availability, file.path(root, "results/tables/original_item_availability_by_wave.csv"), row.names = FALSE)
write.csv(eligibility, file.path(root, "results/tables/baseline_eligibility_all_raw_participants.csv"), row.names = FALSE)
write.csv(status_labels, file.path(root, "results/tables/status_codebook_labels.csv"), row.names = FALSE)
endpoints <- baseline %>% dplyr::group_by(cohort) %>% dplyr::summarise(
  n = dplyr::n(), next_dead = sum(target_nextwave == 1, na.rm = TRUE), next_alive = sum(target_nextwave == 0, na.rm = TRUE),
  next_unknown = sum(is.na(target_nextwave)), last_dead = sum(target_lastwave == 1, na.rm = TRUE),
  last_alive = sum(target_lastwave == 0, na.rm = TRUE), last_unknown = sum(is.na(target_lastwave)),
  conflicts = sum(ever_status_conflict), .groups = "drop")
write.csv(endpoints, file.path(root, "results/tables/endpoint_counts.csv"), row.names = FALSE)
quality_summary <- long %>% dplyr::group_by(cohort) %>% dplyr::summarise(
  n = dplyr::n(), death_date_before_visit = sum(death_date_before_visit),
  status_after_death = sum(status_after_death), time_order_conflict = sum(time_order_conflict),
  missing_interview_time_at_observed_visit = sum(observed_visit & is.na(interview_time)), .groups = "drop")
write.csv(quality_summary, file.path(root, "results/tables/date_status_quality_summary.csv"), row.names = FALSE)
bmi_comparison <- dplyr::bind_rows(lapply(bundles, `[[`, "bmi_comparison"))
write.csv(bmi_comparison, file.path(root, "results/tables/BMI_QC_score_comparison.csv"), row.names = FALSE)
bmi_summary <- long %>% dplyr::group_by(cohort) %>% dplyr::summarise(
  confirmed_error_records = sum(bmi_confirmed_error), nonpositive_records = sum(bmi_nonpositive),
  score_changed_records = sum(abs(CAFI - CAFI_BMI_original) > 1e-12, na.rm = TRUE),
  maximum_absolute_score_change = max(c(0, abs(CAFI - CAFI_BMI_original)), na.rm = TRUE),
  original_valid_now_missing = sum(!is.na(CAFI_BMI_original) & is.na(CAFI)), .groups = "drop")
bmi_eligibility <- eligibility %>% dplyr::group_by(cohort) %>% dplyr::summarise(
  baseline_eligibility_changed = sum(baseline_eligible != baseline_eligible_BMI_original), .groups = "drop")
bmi_summary <- dplyr::left_join(bmi_summary, bmi_eligibility, by = "cohort")
write.csv(bmi_summary, file.path(root, "results/tables/BMI_QC_impact_summary.csv"), row.names = FALSE)
print(endpoints)
cat("All", nrow(checks), "data checks passed. Baseline:", nrow(baseline), "; long:", nrow(long), "\n")
capture.output(sessionInfo(), file = file.path(root, "logs/data_sessionInfo.txt"))
verification_status <- system2(file.path(R.home("bin"), "Rscript"),
  args = shQuote(file.path(root, "verification/verify_cleaning_sources.R")),
  stdout = file.path(root, "logs/verify_cleaning_sources.log"), stderr = file.path(root, "logs/verify_cleaning_sources.log"))
stopifnot(verification_status == 0)
source_checks <- read.csv(file.path(root, "verification/raw_source_item_recalculation.csv"))
stopifnot(all(source_checks$pass), sum(source_checks$mismatches) == 0)
files <- c("data/baseline.rds", "data/harmonised_long.rds", "data/dictionary.rds")
ready <- list(finalized_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
  files = lapply(files, function(path) list(path = path,
    sha256 = digest::digest(file = file.path(root, path), algo = "sha256"))), status = "ready")
jsonlite::write_json(ready, ready_path, pretty = TRUE, auto_unbox = TRUE)
cat("DATA_READY: all original-source recomputations and data checks passed.\n")
