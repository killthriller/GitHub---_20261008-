# Run from the project root. All writes are confined to this independent extension.
options(stringsAsFactors = FALSE)
project <- normalizePath(Sys.getenv("CAFI_ORIGINAL_ROOT"),mustWork=TRUE)
revision <- normalizePath(Sys.getenv("CAFI_REVISION_ROOT"),mustWork=TRUE)
out <- file.path(revision, 'results', '四队列轨迹生存分析_20260926')
stopifnot(dir.exists(out))
write_csv <- function(x, folder, name) write.csv(x, file.path(out, folder, name), row.names = FALSE, na = '', fileEncoding = 'UTF-8')
l <- readRDS(file.path(revision, 'data/landmark_three_wave.rds'))
long <- readRDS(file.path(revision, 'data/harmonised_long.rds'))
a <- read.csv(file.path(revision, 'results/trajectory/trajectory_assignments_EEE.csv'))
e <- long[long$wave_index == 4L & long$id %in% l$id, ]
e <- e[match(l$id, e$id), ]
stopifnot(nrow(l) == 60095L, !anyDuplicated(l$id), identical(l$id, e$id),
          !anyDuplicated(a$id), setequal(l$id, a$id), all(is.finite(l$time3)))
l$trajectory <- a$trajectory[match(l$id, a$id)]
stopifnot(all(l$trajectory %in% paste0('G', 1:4)))
d <- l[, c('id', 'cohort', 'trajectory', 'age3', 'sex', 'latest_CAFI', 'latest_per_01', 'time3', 'outcome')]
d$status4 <- e$status
d$interview_time4 <- e$interview_time
d$death_year <- e$death_year_source
d$death_month <- e$death_month_source
known_dead <- !is.na(d$outcome) & d$outcome == 1L & d$status4 == 5L
known_alive <- !is.na(d$outcome) & d$outcome == 0L
alive_dated <- known_alive & e$observed_visit & e$time_precision == 'month' &
  is.finite(d$interview_time4) & d$interview_time4 > d$time3
year_ok <- is.finite(d$death_year) & d$death_year >= 1900 & d$death_year <= 2026
month_ok <- year_ok & is.finite(d$death_month) & d$death_month >= 1 & d$death_month <= 12
death_lower <- ifelse(month_ok, d$death_year + (d$death_month - 1)/12, d$death_year)
death_upper <- ifelse(month_ok, d$death_year + d$death_month/12, d$death_year + 1)
death_mid <- ifelse(month_ok, d$death_year + (d$death_month - .5)/12, NA_real_)
d$month_death_time <- death_mid
d$death_same_landmark_month <- known_dead & month_ok & abs(death_mid - d$time3) < 1e-7
d$left <- d$right <- NA_real_
d$source <- 'no_usable_postlandmark_time'
d$assumption_bound <- FALSE
d$exclusion_reason <- ifelse(is.na(d$outcome), 'outcome_unknown',
  ifelse(known_alive, 'alive_without_dated_followup', 'death_without_usable_date'))
d$left[alive_dated] <- d$interview_time4[alive_dated] - d$time3[alive_dated]
d$right[alive_dated] <- Inf
d$source[alive_dated] <- 'actual_fourth_wave_interview_month_midpoint'
d$exclusion_reason[alive_dated] <- ''
dated <- known_dead & year_ok & is.finite(death_upper) & death_upper > d$time3
d$left[dated] <- pmax(0, death_lower[dated] - d$time3[dated])
d$right[dated] <- death_upper[dated] - d$time3[dated]
d$source[dated] <- ifelse(month_ok[dated], 'reported_death_month_interval', 'reported_death_year_interval')
d$exclusion_reason[dated] <- ''
# Review package excludes unverified CHARLS date assumptions and interval-PH pilot.
# This removal affects optional interval scenarios only; dated KM/Cox and binary OR unchanged.
charls_broad <- rep(FALSE,nrow(d))
d$interval_eligible <- is.finite(d$left) & !is.na(d$right) & d$left >= 0 & d$right > d$left
d$conventional_eligible <- d$cohort != 'CHARLS' &
  (alive_dated | (known_dead & month_ok & is.finite(death_mid) & death_mid > d$time3 + 1e-7))
d$conventional_reason <- ifelse(d$conventional_eligible, '',
  ifelse(d$cohort == 'CHARLS', 'CHARLS_death_times_not_individually_verified',
  ifelse(d$death_same_landmark_month, 'same_month_event_retained_in_interval_analysis', d$exclusion_reason)))
d$followup_years <- ifelse(d$conventional_eligible,
  ifelse(known_dead, death_mid, d$interview_time4) - d$time3, NA_real_)
d$event <- ifelse(d$conventional_eligible, as.integer(known_dead), NA_integer_)
stopifnot(sum(known_dead & d$cohort == "CHARLS") == 647L, sum(is.na(d$outcome)) == 1531L,
          all(d$status4[!is.na(d$outcome) & d$outcome == 1] == 5),
          all(d$followup_years[d$conventional_eligible] > 0),
          all(is.infinite(d$right[d$interval_eligible & known_alive])))
ic <- d[d$interval_eligible, c('id','cohort','trajectory','age3','sex','latest_per_01','left','right','source','assumption_bound','time3')]
write_csv(d, 'data', 'landmark_survival_audit.csv')
saveRDS(d, file.path(out, 'data/landmark_survival_audit.rds'))
write_csv(ic, 'data', 'interval_analysis.csv')
write_csv(d[d$conventional_eligible, ], 'data', 'conventional_analysis.csv')
write_csv(d[!is.na(d$outcome), ], 'data', 'binary_outcome_analysis.csv')
cohorts <- c('CHARLS','HRS','SHARE','KLoSA')
audit <- do.call(rbind, lapply(cohorts, function(cc) {
  i <- d$cohort == cc; s <- i & d$conventional_eligible; v <- i & d$interval_eligible
  follow <- d$interview_time4[i & alive_dated] - d$time3[i & alive_dated]
  data.frame(cohort = cc, landmark_n = sum(i), alive = sum(i & known_alive),
    dead = sum(i & known_dead), unknown = sum(i & is.na(d$outcome)),
    alive_dated = sum(i & alive_dated), alive_without_dated_followup = sum(i & known_alive & !alive_dated),
    death_month_known = sum(i & known_dead & month_ok), death_year_only = sum(i & known_dead & year_ok & !month_ok),
    death_no_year = sum(i & known_dead & !year_ok), same_landmark_death_month = sum(i & d$death_same_landmark_month),
    interval_n = sum(v), interval_deaths = sum(v & known_dead), assumed_upper_bound_n = sum(i & charls_broad),
    conventional_n = sum(s), conventional_deaths = sum(s & known_dead),
    interviewed_followup_median_months = median(follow) * 12,
    interviewed_followup_min_months = min(follow) * 12,
    interviewed_followup_max_months = max(follow) * 12)
}))
write_csv(audit, 'tables', 'cohort_date_audit.csv')
write_csv(as.data.frame(table(cohort=d$cohort,reason=d$exclusion_reason)), 'tables', 'interval_exclusion_counts.csv')
profile <- do.call(rbind,lapply(cohorts,function(cc)do.call(rbind,lapply(c(FALSE,TRUE),function(eligible){
  z<-d[d$cohort==cc & d$interval_eligible==eligible,]
  data.frame(cohort=cc,interval_eligible=eligible,n=nrow(z),age_mean=mean(z$age3),
             CAFI_mean=mean(z$latest_CAFI),male_fraction=mean(z$sex=='Male'),
             deaths_known=sum(z$outcome==1,na.rm=TRUE))
}))))
write_csv(profile,'tables','included_excluded_profile.csv')
# Check the original CHARLS file without modifying it or exporting personal records.
raw <- haven::read_dta(file.path(project,'Harmonized_CHARLS_D/H_CHARLS_D_Data.dta'),
  col_select = tidyselect::any_of(c('ID','id','r3iwstat','r4iwstat','r4iwy','r4iwm','radyear','radmonth')))
raw_dead <- as.numeric(raw$r4iwstat) == 5
raw_qa <- data.frame(raw_wave4_deaths=sum(raw_dead,na.rm=TRUE),
  valid_death_year=sum(raw_dead & is.finite(as.numeric(raw$radyear)),na.rm=TRUE),
  valid_death_month=sum(raw_dead & is.finite(as.numeric(raw$radmonth)),na.rm=TRUE),
  valid_fourth_interview_year=sum(raw_dead & is.finite(as.numeric(raw$r4iwy)),na.rm=TRUE),
  valid_fourth_interview_month=sum(raw_dead & is.finite(as.numeric(raw$r4iwm)),na.rm=TRUE))
write_csv(raw_qa,'tables','CHARLS_original_death_date_audit.csv')
writeLines(capture.output(sessionInfo()),file.path(out,'verification/prepare_sessionInfo.txt'))
print(audit)
cat('Frozen trajectories and CAFI reused unchanged. Prepared analysis datasets.\n')
