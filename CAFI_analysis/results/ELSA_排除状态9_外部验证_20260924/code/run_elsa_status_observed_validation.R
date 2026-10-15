# ELSA observed-status subset assessment. Run from the project root with Rscript.
# Reads frozen four-cohort models and ELSA source bundle; writes only to this folder.
options(stringsAsFactors = FALSE)
Sys.setenv(OMP_NUM_THREADS = "2", OPENBLAS_NUM_THREADS = "2", MKL_NUM_THREADS = "2")
if (!nzchar(Sys.getenv("RETICULATE_PYTHON"))) {
  Sys.setenv(RETICULATE_PYTHON = Sys.which("python3"))
}

project <- normalizePath(Sys.getenv("CAFI_ORIGINAL_ROOT"),mustWork=TRUE)
revision <- normalizePath(Sys.getenv("CAFI_REVISION_ROOT"),mustWork=TRUE)
output <- file.path(revision, "results", "ELSA_排除状态9_外部验证_20260924")
stopifnot(dir.exists(revision), dir.exists(output))
table_dir <- file.path(output, "tables")
figure_dir <- file.path(output, "figures")
verify_dir <- file.path(output, "verification")
for (d in c(table_dir, figure_dir, verify_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

source(file.path(revision, "code/helpers/prediction_core.R"))
source(file.path(revision, "code/helpers/prediction_models.R"))
stopifnot(requireNamespace("pROC", quietly = TRUE),
          requireNamespace("ggplot2", quietly = TRUE),
          requireNamespace("digest", quietly = TRUE))

sha256 <- function(path) digest::digest(file = path, algo = "sha256")
write_table <- function(x, name) utils::write.csv(x, file.path(table_dir, name), row.names = FALSE, na = "")
inputs <- c(file.path(revision, "data/cohorts/ELSA_data_bundle.rds"),
            file.path(revision, "code/helpers/prediction_core.R"),
            file.path(revision, "code/helpers/prediction_models.R"),
            file.path(revision, "results/prediction/target_lastwave/training_manifest.csv"),
            file.path(revision, "results/prediction/target_nextwave/training_manifest.csv"),
            file.path(revision, "results/prediction/target_lastwave/model_performance.csv"),
            file.path(revision, "results/prediction/target_nextwave/model_performance.csv"))
stopifnot(all(file.exists(inputs)))

bundle <- readRDS(inputs[1])
baseline <- bundle$baseline
long <- bundle$long
stopifnot(nrow(baseline) == 10087L, !anyDuplicated(baseline$id),
          all(is.na(baseline$target_lastwave)), all(is.na(baseline$target_nextwave)),
          !anyDuplicated(long[, c("id", "wave_index")]),
          all(long$status == long$iwstat))

endpoint_specs <- data.frame(
  endpoint = c("target_lastwave", "target_nextwave"),
  wave_index = c(4L, 2L),
  wave = c(8L, 6L),
  target_year = c(2016L, 2012L),
  stringsAsFactors = FALSE
)
status_df <- data.frame(id = baseline$id, stringsAsFactors = FALSE)
for (k in seq_len(nrow(endpoint_specs))) {
  spec <- endpoint_specs[k, ]
  episode <- long[long$wave_index == spec$wave_index, c("id", "iwstat", "wave", "year")]
  stopifnot(nrow(episode) == nrow(baseline), !anyDuplicated(episode$id),
            all(episode$wave == spec$wave), all(episode$year == spec$target_year))
  status_df[[paste0("status_wave", spec$wave)]] <- episode$iwstat[match(baseline$id, episode$id)]
}
stopifnot(all(status_df$status_wave6 %in% c(1L, 4L, 5L, 6L, 9L)),
          all(status_df$status_wave8 %in% c(1L, 4L, 5L, 6L, 9L)))
dead_ids_w6 <- status_df$id[status_df$status_wave6 %in% c(5L, 6L)]
dead_ids_w8 <- status_df$id[status_df$status_wave8 %in% c(5L, 6L)]
stopifnot(setequal(dead_ids_w6, dead_ids_w8))

endpoint_data <- list()
coverage <- list()
selection <- list()
for (k in seq_len(nrow(endpoint_specs))) {
  spec <- endpoint_specs[k, ]
  status <- status_df[[paste0("status_wave", spec$wave)]]
  known <- status != 9L
  y <- ifelse(status %in% c(5L, 6L), 1L,
              ifelse(status %in% c(1L, 4L), 0L, NA_integer_))
  stopifnot(identical(is.na(y), !known))
  endpoint_data[[spec$endpoint]] <- list(status = status, known = known, y = y)
  tab <- table(factor(status, levels = c(1L, 4L, 5L, 6L, 9L)))
  coverage[[k]] <- data.frame(
    endpoint = spec$endpoint, baseline_wave = 5L, endpoint_wave = spec$wave,
    baseline_n = length(status), status_1 = unname(tab["1"]), status_4 = unname(tab["4"]),
    status_5 = unname(tab["5"]), status_6 = unname(tab["6"]), status_9 = unname(tab["9"]),
    status_known_n = sum(known), recorded_alive_n = sum(y == 0L, na.rm = TRUE),
    recorded_dead_n = sum(y == 1L, na.rm = TRUE),
    excluded_unknown_percent = 100 * mean(!known),
    recorded_dead_percent_among_known = 100 * mean(y[known]),
    median_nominal_window_years_all_baseline = stats::median(baseline[[if (spec$wave == 8L) "lastwave_horizon_years" else "nextwave_horizon_years"]]),
    stringsAsFactors = FALSE
  )
  selection[[k]] <- do.call(rbind, lapply(c("known_status", "excluded_status9"), function(group) {
    ix <- if (group == "known_status") known else !known
    data.frame(endpoint = spec$endpoint, group = group, n = sum(ix),
               mean_age = mean(baseline$age[ix], na.rm = TRUE),
               median_age = stats::median(baseline$age[ix], na.rm = TRUE),
               mean_CAFI = mean(baseline$CAFI[ix], na.rm = TRUE),
               median_CAFI = stats::median(baseline$CAFI[ix], na.rm = TRUE),
               mean_chronic_conditions = mean(baseline$chronic_count[ix], na.rm = TRUE))
  }))
}
coverage <- do.call(rbind, coverage)
selection <- do.call(rbind, selection)
stopifnot(coverage$recorded_dead_n[1] == 281L, coverage$recorded_dead_n[2] == 281L,
          coverage$status_known_n[1] == 7338L, coverage$status_known_n[2] == 9365L)
write_table(coverage, "endpoint_coverage.csv")
write_table(selection, "status9_selection_summary.csv")

model_specs <- rbind(
  expand.grid(endpoint = "target_lastwave",
              feature_set = c("age_sex", "routine", "routine_CAFI"),
              algorithm = c("Logistic", "XGBoost", "LightGBM", "CatBoost", "HistGradientBoosting"),
              stringsAsFactors = FALSE),
  expand.grid(endpoint = "target_nextwave", feature_set = "routine_CAFI",
              algorithm = c("Logistic", "XGBoost", "LightGBM", "CatBoost", "HistGradientBoosting"),
              stringsAsFactors = FALSE)
)
model_specs <- model_specs[order(model_specs$endpoint, model_specs$feature_set, model_specs$algorithm), ]
rownames(model_specs) <- NULL

manifests <- lapply(c("target_lastwave", "target_nextwave"), function(endpoint) {
  utils::read.csv(file.path(revision, "results/prediction", endpoint, "training_manifest.csv"),
                  check.names = FALSE)
})
names(manifests) <- c("target_lastwave", "target_nextwave")
hash_rows <- list()
for (k in seq_len(nrow(model_specs))) {
  s <- model_specs[k, ]
  base_name <- paste("internal", s$feature_set, "unweighted", s$algorithm, sep = "__")
  meta_path <- file.path(revision, "models/prediction", s$endpoint,
                         paste0(base_name, "__metadata.rds"))
  stopifnot(file.exists(meta_path))
  meta <- readRDS(meta_path)
  stopifnot(identical(meta$endpoint, s$endpoint), identical(meta$scenario, "internal"),
            identical(meta$feature_set, s$feature_set), identical(meta$weighting, "unweighted"),
            identical(meta$algorithm, s$algorithm), file.exists(meta$model_path),
            !any(grepl("^ELSA:", c(meta$train_ids, meta$early_stop_ids,
                                   meta$calibration_ids, meta$test_ids))))
  manifest <- manifests[[s$endpoint]]
  record <- manifest[manifest$scenario == "internal" & manifest$feature_set == s$feature_set &
                     manifest$weighting == "unweighted" & manifest$algorithm == s$algorithm, ]
  stopifnot(nrow(record) == 1L,
            identical(normalizePath(record$model_path), normalizePath(meta$model_path)),
            identical(tolower(record$model_sha256), tolower(sha256(meta$model_path))))
  hash_rows[[k]] <- data.frame(endpoint = s$endpoint, feature_set = s$feature_set,
                               algorithm = s$algorithm, metadata_path = meta_path,
                               metadata_sha256 = sha256(meta_path),
                               model_path = meta$model_path,
                               model_sha256 = sha256(meta$model_path),
                               manifest_sha256 = record$model_sha256)
}
hash_rows <- do.call(rbind, hash_rows)
read_paths <- unique(c(inputs, hash_rows$metadata_path, hash_rows$model_path))
before_hash <- vapply(read_paths, sha256, character(1))

average_precision <- function(p, y) {
  ord <- order(-p)
  yy <- y[ord]
  last <- which(!duplicated(p[ord], fromLast = TRUE))
  tp <- cumsum(yy)[last]
  precision <- tp / last
  recall <- tp / sum(y)
  sum(diff(c(0, recall)) * precision)
}

performance <- list()
prediction_rows <- list()
excluded_risk <- list()
pred_map <- list()
for (k in seq_len(nrow(model_specs))) {
  s <- model_specs[k, ]
  key <- paste(s$endpoint, s$feature_set, s$algorithm, sep = "__")
  cat(sprintf("[%d/%d] %s\n", k, nrow(model_specs), key))
  meta_path <- hash_rows$metadata_path[k]
  meta <- readRDS(meta_path)
  X <- cp_bake(meta$preprocessor, baseline)
  fit <- cp_load_model(meta)
  raw <- cp_predict_model(fit, X)
  p <- list(raw = as.numeric(raw),
            platt = as.numeric(cp_apply_calibration(meta$calibration, raw, "platt")),
            isotonic = as.numeric(cp_apply_calibration(meta$calibration, raw, "isotonic")))
  stopifnot(all(vapply(p, function(v) length(v) == nrow(baseline) &&
                         all(is.finite(v)) && all(v >= 0 & v <= 1), logical(1))))
  d <- endpoint_data[[s$endpoint]]
  known <- d$known
  pred_map[[key]] <- p$raw
  prediction_rows[[k]] <- data.frame(
    baseline_row = seq_len(nrow(baseline)), id = baseline$id,
    endpoint = s$endpoint, feature_set = s$feature_set, algorithm = s$algorithm,
    status = d$status, outcome = d$y,
    raw = p$raw, platt = p$platt, isotonic = p$isotonic,
    stringsAsFactors = FALSE
  )
  for (calibration in names(p)) {
    probs <- p[[calibration]]
    threshold <- as.numeric(meta$thresholds[[calibration]])
    stopifnot(length(threshold) == 1L, is.finite(threshold))
    m <- suppressWarnings(cp_metrics(probs[known], d$y[known], threshold))
    m$average_precision <- average_precision(probs[known], d$y[known])
    performance[[length(performance) + 1L]] <- cbind(
      data.frame(endpoint = s$endpoint,
                 evaluation = "recorded_status_only_excluding_9",
                 feature_set = s$feature_set, algorithm = s$algorithm,
                 calibration = calibration,
                 endpoint_wave = endpoint_specs$wave[endpoint_specs$endpoint == s$endpoint],
                 excluded_status9_n = sum(!known), stringsAsFactors = FALSE), m
    )
    excluded_risk[[length(excluded_risk) + 1L]] <- data.frame(
      endpoint = s$endpoint, feature_set = s$feature_set,
      algorithm = s$algorithm, calibration = calibration,
      known_n = sum(known), excluded_status9_n = sum(!known),
      mean_predicted_known = mean(probs[known]),
      mean_predicted_excluded_status9 = mean(probs[!known]),
      median_predicted_known = stats::median(probs[known]),
      median_predicted_excluded_status9 = stats::median(probs[!known]),
      stringsAsFactors = FALSE
    )
  }
}
performance <- do.call(rbind, performance)
excluded_risk <- do.call(rbind, excluded_risk)
predictions <- do.call(rbind, prediction_rows)
stopifnot(nrow(performance) == 60L, nrow(predictions) == 20L * nrow(baseline))
write_table(performance, "model_performance.csv")
write_table(excluded_risk, "predicted_risk_known_vs_status9.csv")
saveRDS(predictions, file.path(table_dir, "participant_predictions.rds"), compress = "xz")

# The archived development metrics are from an internal held-out test split,
# never from the model-fitting training split. Match the exact frozen models
# and probability mapping used for the ELSA metrics above.
development <- do.call(rbind, lapply(c("target_lastwave", "target_nextwave"), function(endpoint) {
  d <- utils::read.csv(file.path(revision, "results/prediction", endpoint,
                                 "model_performance.csv"), check.names = FALSE)
  d[d$scenario == "internal" & d$evaluation == "internal_test" &
      d$weighting == "unweighted",
    c("endpoint", "feature_set", "algorithm", "calibration", "n", "events",
      "auc", "auc_ci_low", "auc_ci_high")]
}))
match_key <- function(d) paste(d$endpoint, d$feature_set, d$algorithm, d$calibration, sep = "__")
development <- development[match(match_key(performance), match_key(development)), ]
stopifnot(nrow(development) == nrow(performance),
          identical(match_key(performance), match_key(development)),
          !anyDuplicated(match_key(development)),
          all(is.finite(development$auc)))
auc_comparison <- data.frame(
  endpoint = performance$endpoint,
  feature_set = performance$feature_set,
  algorithm = performance$algorithm,
  calibration = performance$calibration,
  internal_test_n = development$n,
  internal_test_events = development$events,
  internal_test_auc = development$auc,
  internal_test_ci_low = development$auc_ci_low,
  internal_test_ci_high = development$auc_ci_high,
  ELSA_recorded_status_n = performance$n,
  ELSA_recorded_deaths = performance$events,
  ELSA_recorded_status_auc = performance$auc,
  ELSA_ci_low = performance$auc_ci_low,
  ELSA_ci_high = performance$auc_ci_high,
  stringsAsFactors = FALSE
)
write_table(auc_comparison, "AUC_internal_test_vs_ELSA.csv")

delta_rows <- list()
for (algorithm in unique(model_specs$algorithm)) {
  d <- endpoint_data$target_lastwave
  ref <- pred_map[[paste("target_lastwave", "routine", algorithm, sep = "__")]][d$known]
  score <- pred_map[[paste("target_lastwave", "routine_CAFI", algorithm, sep = "__")]][d$known]
  delta <- cp_auc(score, d$y[d$known]) - cp_auc(ref, d$y[d$known])
  delta_rows[[length(delta_rows) + 1L]] <- data.frame(
    endpoint = "target_lastwave", algorithm = algorithm,
    reference = "routine", candidate = "routine_CAFI",
    n = sum(d$known), events = sum(d$y[d$known]),
    auc_reference = cp_auc(ref, d$y[d$known]),
    auc_candidate = cp_auc(score, d$y[d$known]), delta_auc = delta,
    delta_ci_low = NA_real_, delta_ci_high = NA_real_,
    bootstrap_replicates = 0L, stringsAsFactors = FALSE)
}
delta_rows <- do.call(rbind, delta_rows)
catboost_row <- which(delta_rows$algorithm == "CatBoost")
catboost_pair <- cp_pair_boot(
  pred_map[["target_lastwave__routine__CatBoost"]][endpoint_data$target_lastwave$known],
  pred_map[["target_lastwave__routine_CAFI__CatBoost"]][endpoint_data$target_lastwave$known],
  endpoint_data$target_lastwave$y[endpoint_data$target_lastwave$known],
  B = 1000L, seed = 20260924L
)
delta_rows$delta_ci_low[catboost_row] <- catboost_pair$delta_ci_low
delta_rows$delta_ci_high[catboost_row] <- catboost_pair$delta_ci_high
delta_rows$bootstrap_replicates[catboost_row] <- 1000L
write_table(delta_rows, "CAFI_incremental_auc.csv")

# Wave-8 recorded deaths are the same 281 people already recorded dead at wave 6.
# For one fixed wave-8 model and the same event labels, quantify the AUC change
# produced solely by removing wave-6-known participants whose wave-8 status is 9.
known6 <- endpoint_data$target_nextwave$known
known8 <- endpoint_data$target_lastwave$known
stopifnot(all(!known8 | known6),
          identical(endpoint_data$target_nextwave$y[known8],
                    endpoint_data$target_lastwave$y[known8]))
selection_auc <- do.call(rbind, lapply(unique(model_specs$algorithm), function(algorithm) {
  score <- pred_map[[paste("target_lastwave", "routine_CAFI", algorithm, sep = "__")]]
  auc6 <- cp_auc(score[known6], endpoint_data$target_nextwave$y[known6])
  auc8 <- cp_auc(score[known8], endpoint_data$target_lastwave$y[known8])
  data.frame(algorithm = algorithm, frozen_model = "target_lastwave / routine_CAFI / raw",
             wave6_known_n = sum(known6), wave8_known_n = sum(known8),
             deaths_in_both = sum(endpoint_data$target_lastwave$y[known8]),
             auc_wave6_known = auc6, auc_wave8_known = auc8,
             difference_due_to_subset = auc8 - auc6)
}))
write_table(selection_auc, "same_cases_selection_effect_on_auc.csv")

pal <- c(Logistic = "#0D6DA8", XGBoost = "#3267B8", LightGBM = "#42A789",
         CatBoost = "#C63B4F", HistGradientBoosting = "#8A72A9")
theme_publication <- function(base_size = 11) {
  ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = base_size + 2),
                   plot.subtitle = ggplot2::element_text(size = base_size - 1),
                   plot.caption = ggplot2::element_text(size = base_size - 2, color = "#555555"),
                   legend.position = "bottom", legend.title = ggplot2::element_blank(),
                   strip.background = ggplot2::element_rect(fill = "#F1F4F6", color = NA),
                   panel.grid.major.y = ggplot2::element_line(color = "#E6EAED", linewidth = 0.25))
}
save_png <- function(p, filename, width, height) {
  ggplot2::ggsave(file.path(figure_dir, filename), plot = p,
                  width = width, height = height, units = "in", dpi = 320, bg = "white")
}

for (endpoint in c("target_lastwave", "target_nextwave")) {
  dd <- endpoint_data[[endpoint]]
  wave <- if (endpoint == "target_lastwave") 8L else 6L
  horizon <- if (wave == 8L) "Wave 5 to wave 8" else "Wave 5 to wave 6"
  eligible <- predictions[predictions$endpoint == endpoint &
                          predictions$feature_set == "routine_CAFI" &
                          !is.na(predictions$outcome), ]
  roc_rows <- lapply(split(eligible, eligible$algorithm), function(part) {
    r <- pROC::roc(part$outcome, part$raw, levels = c(0, 1), direction = "<", quiet = TRUE)
    data.frame(algorithm = part$algorithm[1], specificity = r$specificities,
               sensitivity = r$sensitivities)
  })
  roc_df <- do.call(rbind, roc_rows)
  legend_auc <- auc_comparison[auc_comparison$endpoint == endpoint &
                               auc_comparison$feature_set == "routine_CAFI" &
                               auc_comparison$calibration == "raw", ]
  legend_labels <- setNames(
    sprintf("%s  %.3f / %.3f", legend_auc$algorithm,
            legend_auc$ELSA_recorded_status_auc, legend_auc$internal_test_auc),
    legend_auc$algorithm)
  p_roc <- ggplot2::ggplot(roc_df,
                          ggplot2::aes(x = 1 - specificity, y = sensitivity, colour = algorithm)) +
    ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#AAB3B9") +
    ggplot2::geom_line(linewidth = 0.75) +
    ggplot2::scale_colour_manual(name = NULL,
                                 values = pal, breaks = names(pal),
                                 labels = legend_labels[names(pal)]) +
    ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    ggplot2::labs(title = "ELSA recorded-status subset: discrimination",
                  subtitle = sprintf("%s | N = %s, recorded deaths = %s; status 9 excluded",
                                     horizon, format(sum(dd$known), big.mark = ","), sum(dd$y == 1, na.rm = TRUE)),
                  x = "1 - specificity", y = "Sensitivity",
                  caption = "ROC lines show ELSA only; legend AUC pairs are ELSA / four-cohort internal test.\nFrozen routine + CAFI models; incomplete mortality ascertainment limits interpretation.") +
    ggplot2::guides(colour = ggplot2::guide_legend(nrow = 3, byrow = TRUE)) +
    theme_publication() +
    ggplot2::theme(legend.text = ggplot2::element_text(size = 9))
  save_png(p_roc, paste0("ROC_", endpoint, ".png"), 8.4, 6.7)
}

# Side-by-side display makes the two AUC sources and their uncertainty explicit.
make_auc_comparison_plot <- function(endpoint, filename, width, height) {
  d <- auc_comparison[auc_comparison$endpoint == endpoint &
                      auc_comparison$calibration == "raw", ]
  long <- rbind(
    data.frame(feature_set = d$feature_set, algorithm = d$algorithm,
               dataset = "Four-cohort internal test", n = d$internal_test_n,
               events = d$internal_test_events, auc = d$internal_test_auc,
               ci_low = d$internal_test_ci_low, ci_high = d$internal_test_ci_high),
    data.frame(feature_set = d$feature_set, algorithm = d$algorithm,
               dataset = "ELSA recorded-status subset", n = d$ELSA_recorded_status_n,
               events = d$ELSA_recorded_deaths, auc = d$ELSA_recorded_status_auc,
               ci_low = d$ELSA_ci_low, ci_high = d$ELSA_ci_high)
  )
  long$dataset <- factor(long$dataset,
                         levels = c("Four-cohort internal test", "ELSA recorded-status subset"))
  long$feature_set <- factor(long$feature_set,
                             levels = c("age_sex", "routine", "routine_CAFI"),
                             labels = c("Age + sex", "Routine", "Routine + CAFI"))
  long$algorithm <- factor(long$algorithm,
                           levels = rev(c("Logistic", "XGBoost", "LightGBM",
                                          "CatBoost", "HistGradientBoosting")))
  dodge <- ggplot2::position_dodge(width = 0.55)
  title <- if (endpoint == "target_lastwave")
    "AUC: four-cohort internal test and ELSA wave 8" else
    "AUC: four-cohort internal test and ELSA wave 6"
  sample_caption <- sprintf("Internal test: n=%s, events=%s. ELSA: n=%s, recorded deaths=%s.",
                            format(d$internal_test_n[1], big.mark = ","),
                            format(d$internal_test_events[1], big.mark = ","),
                            format(d$ELSA_recorded_status_n[1], big.mark = ","),
                            format(d$ELSA_recorded_deaths[1], big.mark = ","))
  p <- ggplot2::ggplot(long, ggplot2::aes(x = auc, y = algorithm, colour = dataset)) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = ci_low, xmax = ci_high),
                           orientation = "y", width = 0.13, position = dodge,
                           linewidth = 0.55) +
    ggplot2::geom_point(position = dodge, size = 2.2) +
    ggplot2::geom_text(ggplot2::aes(x = ci_high + 0.002, label = sprintf("%.3f", auc)),
                       position = dodge, hjust = 0, size = 2.8,
                       show.legend = FALSE) +
    ggplot2::facet_wrap(~feature_set, nrow = 1) +
    ggplot2::scale_colour_manual(values = c("Four-cohort internal test" = "#0D6DA8",
                                            "ELSA recorded-status subset" = "#C63B4F")) +
    ggplot2::coord_cartesian(xlim = c(0.74, 0.98), clip = "off") +
    ggplot2::labs(title = title,
                  subtitle = "Raw probabilities; points show AUC, bars show DeLong 95% CI",
                  x = "AUC", y = NULL,
                  caption = paste0(sample_caption,
                                   "\nELSA status 9 excluded; case mix and incomplete mortality ascertainment limit comparison.")) +
    theme_publication(10) +
    ggplot2::theme(plot.margin = ggplot2::margin(9, 20, 9, 9),
                   legend.title = ggplot2::element_blank())
  save_png(p, filename, width, height)
}
make_auc_comparison_plot("target_lastwave", "AUC_internal_test_vs_ELSA_wave8.png", 12.0, 5.5)
make_auc_comparison_plot("target_nextwave", "AUC_internal_test_vs_ELSA_wave6.png", 7.8, 5.2)

forest <- performance[performance$endpoint == "target_lastwave" &
                      performance$calibration == "raw", ]
forest$feature_set <- factor(forest$feature_set, levels = c("age_sex", "routine", "routine_CAFI"),
                             labels = c("Age + sex", "Routine", "Routine + CAFI"))
p_auc <- ggplot2::ggplot(forest,
                         ggplot2::aes(x = auc, y = feature_set, colour = algorithm)) +
  ggplot2::geom_errorbar(ggplot2::aes(xmin = auc_ci_low, xmax = auc_ci_high),
                          orientation = "y", width = 0.1,
                          position = ggplot2::position_dodge(width = 0.58), linewidth = 0.45) +
  ggplot2::geom_point(position = ggplot2::position_dodge(width = 0.58), size = 1.8) +
  ggplot2::scale_colour_manual(values = pal) +
  ggplot2::labs(title = "ELSA wave 5 to wave 8: AUC by predictor set",
                subtitle = "Recorded-status subset only: N = 7,338, recorded deaths = 281",
                x = "AUC (DeLong 95% CI)", y = NULL,
                caption = "Status 9 excluded. Confidence intervals reflect sampling error within the selected subset, not outcome-ascertainment bias.") +
  theme_publication()
save_png(p_auc, "AUC_by_model_and_predictor_set.png", 8.0, 5.3)

calibration_data <- predictions[predictions$endpoint == "target_lastwave" &
                                predictions$feature_set == "routine_CAFI" &
                                predictions$algorithm == "CatBoost" &
                                !is.na(predictions$outcome), ]
calibration_bins <- list()
for (cal in c("raw", "platt", "isotonic")) {
  x <- calibration_data[[cal]]
  # Quantile boundaries are deduplicated so equal isotonic predictions always
  # stay in the same bin; this may yield fewer than ten bins.
  boundaries <- unique(as.numeric(stats::quantile(x, probs = seq(0, 1, by = 0.1))))
  stopifnot(length(boundaries) >= 2L)
  bin <- cut(x, breaks = boundaries, include.lowest = TRUE, labels = FALSE)
  stopifnot(!anyNA(bin))
  for (j in sort(unique(bin))) {
    ix <- bin == j
    ci <- stats::binom.test(sum(calibration_data$outcome[ix]), sum(ix))$conf.int
    calibration_bins[[length(calibration_bins) + 1L]] <- data.frame(
      calibration = cal, decile = j, n = sum(ix),
      mean_predicted = mean(x[ix]), observed = mean(calibration_data$outcome[ix]),
      ci_low = ci[1], ci_high = ci[2])
  }
}
calibration_bins <- do.call(rbind, calibration_bins)
write_table(calibration_bins, "CatBoost_calibration_deciles.csv")
calibration_bins$calibration <- factor(calibration_bins$calibration,
                                       levels = c("raw", "platt", "isotonic"),
                                       labels = c("Raw", "Platt (frozen)", "Isotonic (frozen)"))
p_cal <- ggplot2::ggplot(calibration_bins,
                         ggplot2::aes(x = mean_predicted, y = observed, colour = calibration)) +
  ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#AAB3B9") +
  ggplot2::geom_errorbar(ggplot2::aes(ymin = ci_low, ymax = ci_high), width = 0, linewidth = 0.35) +
  ggplot2::geom_point(size = 1.7) +
  ggplot2::facet_wrap(~calibration) +
  ggplot2::scale_colour_manual(values = c("#0D6DA8", "#42A789", "#C63B4F")) +
  ggplot2::coord_equal(xlim = c(0, 0.6), ylim = c(0, 0.6), expand = FALSE) +
  ggplot2::scale_x_continuous(breaks = c(0, 0.2, 0.4)) +
  ggplot2::scale_y_continuous(breaks = c(0, 0.2, 0.4, 0.6)) +
  ggplot2::labs(title = "ELSA recorded-status subset: apparent calibration",
                subtitle = "CatBoost, routine + CAFI, wave 5 to wave 8; up to 10 quantile groups",
                x = "Mean predicted probability", y = "Recorded death proportion",
                caption = "Tied predictions remain together; vertical bars: exact binomial 95% CI.\nCalibrators were frozen before ELSA; missing deaths may bias observed proportions.") +
  theme_publication(10) + ggplot2::theme(legend.position = "none")
save_png(p_cal, "CatBoost_calibration_selected_subset.png", 10.0, 4.1)

before_after <- data.frame(path = read_paths, sha256_before = unname(before_hash),
                           sha256_after = vapply(read_paths, sha256, character(1)))
stopifnot(all(before_after$sha256_before == before_after$sha256_after))
utils::write.csv(before_after, file.path(verify_dir, "read_only_inputs_sha256.csv"), row.names = FALSE)
utils::write.csv(hash_rows, file.path(verify_dir, "frozen_model_manifest_verified.csv"), row.names = FALSE)
session <- capture.output(sessionInfo())
writeLines(session, file.path(verify_dir, "R_session_info.txt"))
cat("DONE: all original data, model and helper-code hashes unchanged.\n")
