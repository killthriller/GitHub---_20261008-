# Replot AUC annotations without changing any original models, scripts, or figures.
# Run from the project root with Rscript --vanilla and this relative script path.
options(stringsAsFactors = FALSE)
Sys.setenv(OMP_NUM_THREADS = "2", OPENBLAS_NUM_THREADS = "2")
if (!nzchar(Sys.getenv("RETICULATE_PYTHON"))) {
  Sys.setenv(RETICULATE_PYTHON = Sys.which("python3"))
}
stopifnot(requireNamespace("pROC", quietly = TRUE),
          requireNamespace("ggplot2", quietly = TRUE),
          requireNamespace("digest", quietly = TRUE))

project <- normalizePath(Sys.getenv("CAFI_ORIGINAL_ROOT"),mustWork=TRUE)
revision <- normalizePath(Sys.getenv("CAFI_REVISION_ROOT"),mustWork=TRUE)
evaluation <- file.path(revision, "results/ELSA_排除状态9_外部验证_20260924")
output <- file.path(evaluation, "AUC_training_labels_20260924")
stopifnot(dir.exists(revision), dir.exists(evaluation), dir.exists(output))
for (d in c("tables", "figures", "verification")) {
  dir.create(file.path(output, d), recursive = TRUE, showWarnings = FALSE)
}
source(file.path(revision, "code/helpers/prediction_core.R"), local = TRUE)
source(file.path(revision, "code/helpers/prediction_models.R"), local = TRUE)

algorithms <- c("Logistic", "XGBoost", "LightGBM", "CatBoost", "HistGradientBoosting")
features <- list(target_lastwave = c("age_sex", "routine", "routine_CAFI"),
                 target_nextwave = "routine_CAFI")
pal <- c(Logistic = "#0D6DA8", XGBoost = "#3267B8", LightGBM = "#42A789",
         CatBoost = "#C63B4F", HistGradientBoosting = "#8A72A9")
baseline_path <- file.path(revision, "data/baseline.rds")
baseline <- readRDS(baseline_path)
stopifnot(!anyDuplicated(baseline$id))
elsa_table_path <- file.path(evaluation, "tables/AUC_internal_test_vs_ELSA.csv")
elsa_predictions_path <- file.path(evaluation, "tables/participant_predictions.rds")
elsa_table <- read.csv(elsa_table_path, check.names = FALSE)
elsa_predictions <- readRDS(elsa_predictions_path)
stopifnot(all(c("endpoint", "feature_set", "algorithm", "calibration",
                "internal_test_auc", "ELSA_recorded_status_auc") %in% names(elsa_table)))

input_paths <- c(baseline_path, elsa_table_path, elsa_predictions_path,
                 file.path(revision, "code/helpers/prediction_core.R"),
                 file.path(revision, "code/helpers/prediction_models.R"))
for (endpoint in names(features)) {
  input_paths <- c(input_paths,
                   file.path(revision, "results/prediction", endpoint, "saved_probabilities.rds"),
                   file.path(revision, "results/prediction", endpoint, "model_performance.csv"),
                   file.path(revision, "results/prediction", endpoint, "training_manifest.csv"))
  for (feature_set in features[[endpoint]]) for (algorithm in algorithms) {
    key <- paste("internal", feature_set, "unweighted", algorithm, sep = "__")
    input_paths <- c(input_paths,
                     file.path(revision, "models/prediction", endpoint,
                               paste0(key, "__metadata.rds")))
  }
}
stopifnot(all(file.exists(input_paths)))
hash_file <- function(paths) {
  data.frame(path = paths,
             sha256 = vapply(paths, digest::digest, character(1),
                             algo = "sha256", file = TRUE),
             row.names = NULL)
}
before <- hash_file(input_paths)

training_rows <- list()
verification_rows <- list()
model_paths <- character()
expected_model_hashes <- character()
for (endpoint in names(features)) {
  saved <- readRDS(file.path(revision, "results/prediction", endpoint,
                             "saved_probabilities.rds"))
  manifest <- read.csv(file.path(revision, "results/prediction", endpoint,
                                 "training_manifest.csv"))
  published <- read.csv(file.path(revision, "results/prediction", endpoint,
                                  "model_performance.csv"))
  for (feature_set in features[[endpoint]]) for (algorithm in algorithms) {
    key <- paste("internal", feature_set, "unweighted", algorithm, sep = "__")
    entry_key <- paste(endpoint, key, sep = "__")
    meta <- readRDS(file.path(revision, "models/prediction", endpoint,
                             paste0(key, "__metadata.rds")))
    stopifnot(identical(meta$endpoint, endpoint),
              identical(meta$scenario, "internal"),
              identical(meta$feature_set, feature_set),
              identical(meta$weighting, "unweighted"),
              identical(meta$algorithm, algorithm),
              !anyDuplicated(meta$train_ids),
              !anyDuplicated(meta$test_ids),
              !any(meta$train_ids %in% meta$test_ids),
              !any(grepl("^ELSA:", meta$train_ids)),
              file.exists(meta$model_path))
    m <- manifest[manifest$scenario == "internal" &
                    manifest$feature_set == feature_set &
                    manifest$weighting == "unweighted" &
                    manifest$algorithm == algorithm, ]
    stopifnot(nrow(m) == 1L,
              identical(as.character(m$model_sha256),
                        digest::digest(meta$model_path, algo = "sha256", file = TRUE)))
    model_paths <- c(model_paths, meta$model_path)
    expected_model_hashes <- c(expected_model_hashes, as.character(m$model_sha256))
    ii <- match(meta$train_ids, baseline$id)
    stopifnot(!anyNA(ii), all(baseline$cohort[ii] %in% c("CHARLS", "HRS", "SHARE", "KLoSA")))
    y <- as.integer(baseline[[endpoint]][ii])
    stopifnot(all(y %in% c(0L, 1L)), length(unique(y)) == 2L)
    X <- cp_bake(meta$preprocessor, baseline[ii, , drop = FALSE])
    fitted <- cp_load_model(meta)
    p <- cp_predict_model(fitted, X)
    stopifnot(length(p) == length(y), all(is.finite(p)), all(p >= 0 & p <= 1))
    train_roc <- pROC::roc(y, p, levels = c(0, 1), direction = "<", quiet = TRUE)
    train_ci <- as.numeric(pROC::ci.auc(train_roc, method = "delong"))
    training_rows[[entry_key]] <- data.frame(endpoint = endpoint, feature_set = feature_set,
                                       algorithm = algorithm, scenario = "internal",
                                       weighting = "unweighted", calibration = "raw",
                                       evaluation = "training_in_sample",
                                       n = length(y), events = sum(y),
                                       auc = as.numeric(pROC::auc(train_roc)),
                                       auc_ci_low = train_ci[1], auc_ci_high = train_ci[3])

    # The saved probability file contains only independent internal-test predictions.
    old <- saved[saved$scenario == "internal" &
                   saved$feature_set == feature_set &
                   saved$weighting == "unweighted" &
                   saved$algorithm == algorithm, ]
    pub <- published[published$scenario == "internal" &
                       published$evaluation == "internal_test" &
                       published$feature_set == feature_set &
                       published$weighting == "unweighted" &
                       published$algorithm == algorithm &
                       published$calibration == "raw", ]
    stopifnot(nrow(pub) == 1L, nrow(old) == length(meta$test_ids),
              setequal(old$id, meta$test_ids),
              isTRUE(all.equal(as.numeric(pROC::auc(pROC::roc(old$outcome, old$raw,
                                levels = c(0, 1), direction = "<", quiet = TRUE))),
                               pub$auc, tolerance = 1e-10)))
    verification_rows[[entry_key]] <- data.frame(endpoint = endpoint,
                                           feature_set = feature_set,
                                           algorithm = algorithm,
                                           training_n = length(y),
                                           saved_test_n = nrow(old),
                                           published_test_auc = pub$auc,
                                           saved_test_auc = cp_auc(old$raw, old$outcome),
                                           test_auc_absolute_error = abs(cp_auc(old$raw, old$outcome) - pub$auc),
                                           model_sha256_verified = TRUE)
    rm(fitted, X, p); gc(verbose = FALSE)
    cat("Completed", endpoint, feature_set, algorithm, "\n")
  }
}
training <- do.call(rbind, training_rows)
verification <- do.call(rbind, verification_rows)
rownames(training) <- rownames(verification) <- NULL
stopifnot(max(verification$test_auc_absolute_error) < 1e-10)
elsa_raw <- elsa_table[elsa_table$calibration == "raw", ]
three <- merge(training, elsa_raw,
               by = c("endpoint", "feature_set", "algorithm", "calibration"),
               sort = FALSE)
stopifnot(nrow(three) == nrow(training), !anyDuplicated(three[c("endpoint", "feature_set", "algorithm")]))
write.csv(training, file.path(output, "tables/training_in_sample_auc.csv"), row.names = FALSE)
write.csv(three, file.path(output, "tables/AUC_training_internal_ELSA.csv"), row.names = FALSE)
write.csv(verification, file.path(output, "verification/test_auc_and_model_hash_check.csv"), row.names = FALSE)

theme_publication <- function(base_size = 11) {
  ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = base_size + 2),
                   plot.subtitle = ggplot2::element_text(size = base_size - 1),
                   plot.caption = ggplot2::element_text(size = base_size - 2, color = "#555555"),
                   legend.position = "bottom", legend.title = ggplot2::element_blank(),
                   strip.background = ggplot2::element_rect(fill = "#F1F4F6", color = NA),
                   panel.grid.major.y = ggplot2::element_line(color = "#E6EAED", linewidth = 0.25))
}
save_png <- function(p, name, width, height) {
  ggplot2::ggsave(file.path(output, "figures", name), p,
                  width = width, height = height, units = "in", dpi = 320, bg = "white")
}
for (endpoint in names(features)) {
  wave <- if (endpoint == "target_lastwave") 8L else 6L
  d <- three[three$endpoint == endpoint & three$feature_set == "routine_CAFI", ]
  e <- elsa_predictions[elsa_predictions$endpoint == endpoint &
                          elsa_predictions$feature_set == "routine_CAFI" &
                          !is.na(elsa_predictions$outcome), ]
  stopifnot(nrow(d) == 5L, nrow(e) == d$ELSA_recorded_status_n[1] * 5L)
  roc_rows <- lapply(split(e, e$algorithm), function(part) {
    r <- pROC::roc(part$outcome, part$raw, levels = c(0, 1), direction = "<", quiet = TRUE)
    expected_auc <- d$ELSA_recorded_status_auc[d$algorithm == part$algorithm[1]]
    stopifnot(length(expected_auc) == 1L,
              isTRUE(all.equal(as.numeric(pROC::auc(r)), expected_auc,
                               tolerance = 1e-10)))
    data.frame(algorithm = part$algorithm[1],
               specificity = r$specificities, sensitivity = r$sensitivities)
  })
  roc_df <- do.call(rbind, roc_rows)
  labels <- setNames(sprintf("%s   %.3f / %.3f / %.3f", d$algorithm,
                              d$auc, d$internal_test_auc, d$ELSA_recorded_status_auc),
                     d$algorithm)
  p_roc <- ggplot2::ggplot(roc_df,
                          ggplot2::aes(x = 1 - specificity, y = sensitivity,
                                       colour = algorithm)) +
    ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#AAB3B9") +
    ggplot2::geom_line(linewidth = 0.75) +
    ggplot2::scale_colour_manual(values = pal, breaks = algorithms,
                                 labels = labels[algorithms]) +
    ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    ggplot2::labs(title = sprintf("ELSA wave 5 to wave %d: ROC and AUC", wave),
                  subtitle = sprintf("Status 9 excluded | ELSA n = %s, recorded deaths = %s",
                                     format(d$ELSA_recorded_status_n[1], big.mark = ","),
                                     d$ELSA_recorded_deaths[1]),
                  x = "1 - specificity", y = "Sensitivity",
                  caption = paste0("ROC curves: ELSA only. Legend AUC order: training / internal test / ELSA.\n",
                                   "Training AUC is in-sample (may be optimistic); ELSA mortality is incomplete.")) +
    ggplot2::guides(colour = ggplot2::guide_legend(ncol = 1)) +
    theme_publication() +
    ggplot2::theme(legend.text = ggplot2::element_text(size = 9))
  save_png(p_roc, sprintf("ROC_target_%s_with_training_AUC.png",
                          if (wave == 8L) "lastwave" else "nextwave"),
           9.4, 7.7)

  dd <- three[three$endpoint == endpoint, ]
  long <- rbind(
    data.frame(feature_set = dd$feature_set, algorithm = dd$algorithm,
               source = "Four-cohort training (in-sample)", n = dd$n,
               events = dd$events, auc = dd$auc, lo = dd$auc_ci_low, hi = dd$auc_ci_high),
    data.frame(feature_set = dd$feature_set, algorithm = dd$algorithm,
               source = "Four-cohort internal test", n = dd$internal_test_n,
               events = dd$internal_test_events, auc = dd$internal_test_auc,
               lo = dd$internal_test_ci_low, hi = dd$internal_test_ci_high),
    data.frame(feature_set = dd$feature_set, algorithm = dd$algorithm,
               source = "ELSA recorded-status subset", n = dd$ELSA_recorded_status_n,
               events = dd$ELSA_recorded_deaths, auc = dd$ELSA_recorded_status_auc,
               lo = dd$ELSA_ci_low, hi = dd$ELSA_ci_high)
  )
  long$source <- factor(long$source, levels = c("Four-cohort training (in-sample)",
                                                "Four-cohort internal test",
                                                "ELSA recorded-status subset"))
  long$feature_set <- factor(long$feature_set,
                             levels = c("age_sex", "routine", "routine_CAFI"),
                             labels = c("Age + sex", "Routine", "Routine + CAFI"))
  long$algorithm <- factor(long$algorithm, levels = rev(algorithms))
  dodge <- ggplot2::position_dodge(width = 0.65)
  p_auc <- ggplot2::ggplot(long,
                          ggplot2::aes(x = auc, y = algorithm, colour = source)) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = lo, xmax = hi),
                           orientation = "y", width = 0.13, position = dodge,
                           linewidth = 0.50) +
    ggplot2::geom_point(position = dodge, size = 2.15) +
    ggplot2::geom_text(ggplot2::aes(x = hi + 0.002, label = sprintf("%.3f", auc)),
                       position = dodge, hjust = 0, size = 2.65,
                       show.legend = FALSE) +
    ggplot2::facet_wrap(~feature_set, nrow = 1) +
    ggplot2::scale_colour_manual(values = c("Four-cohort training (in-sample)" = "#827092",
                                          "Four-cohort internal test" = "#0D6DA8",
                                          "ELSA recorded-status subset" = "#C63B4F")) +
    ggplot2::coord_cartesian(xlim = c(0.74, 0.985), clip = "off") +
    ggplot2::labs(title = sprintf("AUC by evaluation sample: wave 5 to wave %d", wave),
                  subtitle = "Raw model probability | Point estimate and DeLong 95% CI",
                  x = "AUC", y = NULL,
                  caption = paste0("Training AUC is in-sample and may be optimistic. ELSA excludes status 9; ",
                                   "mortality ascertainment is incomplete.\n",
                                   "AUCs from these different populations are descriptive, not a paired comparison.")) +
    theme_publication(10) +
    ggplot2::theme(plot.margin = ggplot2::margin(9, 20, 9, 9))
  save_png(p_auc, sprintf("AUC_training_internal_ELSA_wave%d.png", wave),
           if (wave == 8L) 12.4 else 8.5, 6.1)
}

after <- hash_file(input_paths)
stopifnot(identical(before$sha256, after$sha256))
stopifnot(identical(unname(vapply(model_paths, digest::digest, character(1),
                                  algo = "sha256", file = TRUE)),
                    expected_model_hashes))
write.csv(data.frame(path = before$path, sha256_before = before$sha256,
                     sha256_after = after$sha256, unchanged = before$sha256 == after$sha256),
          file.path(output, "verification/read_only_inputs_sha256.csv"), row.names = FALSE)
cat("All input hashes unchanged; plots and tables written to", output, "\n")
