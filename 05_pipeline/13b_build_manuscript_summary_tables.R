# Build derived manuscript-facing summary tables from pipeline outputs (scripts 00-13).
# Runs without modifying the external validation lockfile or refitting models.

options(stringsAsFactors = FALSE)
invisible(Sys.setlocale("LC_COLLATE", "C"))

if (!exists("project_path", mode = "function")) {
  Sys.setenv(TBML_PROJECT_ROOT = normalizePath(getwd(), winslash = "/", mustWork = TRUE))
  source(file.path("04_R_functions", "00_load_all.R"))
}

out_dir <- "results/ml_final"
man_table_dir <- "manuscript/tables"
dir.create(project_path(out_dir), recursive = TRUE, showWarnings = FALSE)
dir.create(project_path(man_table_dir), recursive = TRUE, showWarnings = FALSE)

force_rebuild <- identical(Sys.getenv("TBML_FORCE_REBUILD_SUMMARY_TABLES", unset = "0"), "1")
need_file <- function(rel) force_rebuild || !file.exists(project_path(rel))

config <- read_config("config/config.yml")
lock_hash_before <- hash_file_or_object("config/external_validation_lockfile.json")
lock <- read_external_lockfile("config/external_validation_lockfile.json")
development_families <- unlist(lock$development_families)
external_families <- unlist(lock$external_validation_families)
tasks <- c("primary_ATB_vs_OD", "expanded_ATB_vs_nonATB")

# Local calibration helpers (matching script 13)
sb_ece <- function(y_true, prob, n_bins = 10L) {
  y <- as_binary(y_true)
  p <- pmin(pmax(as.numeric(prob), 1e-6), 1 - 1e-6)
  keep <- !is.na(y) & is.finite(p)
  y <- y[keep]; p <- p[keep]
  if (length(y) == 0L) return(NA_real_)
  br <- cut(p, breaks = seq(0, 1, length.out = n_bins + 1L), include.lowest = TRUE)
  bins <- split(seq_along(p), br)
  sum(vapply(bins, function(idx) {
    if (length(idx) == 0L) return(0)
    length(idx) / length(p) * abs(mean(y[idx]) - mean(p[idx]))
  }, numeric(1)))
}

sb_fit_isotonic <- function(y_true, score) {
  y <- as_binary(y_true); x <- as.numeric(score)
  keep <- !is.na(y) & is.finite(x); y <- y[keep]; x <- x[keep]
  if (length(y) < 10L || length(unique(y)) < 2L || length(unique(x)) < 2L) return(list(ok = FALSE))
  ord <- order(x)
  fit <- try(stats::isoreg(x[ord], y[ord]), silent = TRUE)
  if (inherits(fit, "try-error")) return(list(ok = FALSE))
  xx <- fit$x; yy <- pmin(pmax(fit$yf, 1e-6), 1 - 1e-6)
  u <- !duplicated(xx, fromLast = TRUE)
  list(ok = TRUE, x = xx[u], y = yy[u])
}

sb_predict_isotonic <- function(fit, score) {
  if (!isTRUE(fit$ok)) return(pmin(pmax(as.numeric(score), 1e-6), 1 - 1e-6))
  as.numeric(stats::approx(fit$x, fit$y, xout = as.numeric(score), rule = 2, ties = "ordered")$y)
}

sb_fit_temperature <- function(y_true, score) {
  y <- as_binary(y_true)
  z <- stats::qlogis(pmin(pmax(as.numeric(score), 1e-6), 1 - 1e-6))
  keep <- !is.na(y) & is.finite(z); y <- y[keep]; z <- z[keep]
  if (length(y) < 10L || length(unique(y)) < 2L || length(unique(z)) < 2L) return(list(ok = FALSE, temperature = NA_real_))
  nll <- function(log_t) {
    p <- stats::plogis(z / exp(log_t))
    -sum(y * log(pmin(pmax(p, 1e-6), 1 - 1e-6)) + (1 - y) * log(pmin(pmax(1 - p, 1e-6), 1 - 1e-6)))
  }
  opt <- try(stats::optim(0, nll, method = "Brent", lower = log(0.05), upper = log(20)), silent = TRUE)
  if (inherits(opt, "try-error")) return(list(ok = FALSE, temperature = NA_real_))
  list(ok = TRUE, temperature = exp(opt$par))
}

sb_predict_temperature <- function(fit, score) {
  if (!isTRUE(fit$ok) || !is.finite(fit$temperature)) return(pmin(pmax(as.numeric(score), 1e-6), 1 - 1e-6))
  stats::plogis(stats::qlogis(pmin(pmax(as.numeric(score), 1e-6), 1 - 1e-6)) / fit$temperature)
}

sb_fit_beta <- function(y_true, score) {
  y <- as_binary(y_true); p <- pmin(pmax(as.numeric(score), 1e-6), 1 - 1e-6)
  x1 <- log(p); x2 <- log(1 - p)
  keep <- !is.na(y) & is.finite(x1) & is.finite(x2)
  if (sum(keep) < 10L || length(unique(y[keep])) < 2L) return(list(ok = FALSE, fit = NULL))
  fit <- try(stats::glm(y ~ x1 + x2, data = data.frame(y = y[keep], x1 = x1[keep], x2 = x2[keep]), family = stats::binomial()), silent = TRUE)
  if (inherits(fit, "try-error")) return(list(ok = FALSE, fit = NULL))
  list(ok = TRUE, fit = fit)
}

sb_predict_beta <- function(fit, score) {
  if (!isTRUE(fit$ok) || is.null(fit$fit)) return(pmin(pmax(as.numeric(score), 1e-6), 1 - 1e-6))
  p <- pmin(pmax(as.numeric(score), 1e-6), 1 - 1e-6)
  as.numeric(stats::predict(fit$fit, newdata = data.frame(x1 = log(p), x2 = log(1 - p)), type = "response"))
}

collapse_unique_str <- function(x) {
  vals <- sort(unique(trimws(as.character(x[!is.na(x) & nzchar(trimws(as.character(x)))]))))
  if (length(vals) == 0L) NA_character_ else paste(vals, collapse = "; ")
}

# 1. Table1_included_cohorts.tsv (from sample_harmonization_master.tsv + lockfile)
if (need_file(file.path(man_table_dir, "Table1_included_cohorts.tsv"))) {
  master <- read_tsv("data_meta/sample_harmonization_master.tsv")
  fams <- sort(unique(master$cohort_family))
  t1_rows <- lapply(fams, function(fam) {
    z <- master[master$cohort_family == fam, , drop = FALSE]
    pri_flag <- !is.na(z$inclusion_flag_primary_ATB_vs_OD) & as.logical(z$inclusion_flag_primary_ATB_vs_OD)
    exp_flag <- !is.na(z$inclusion_flag_expanded_ATB_vs_nonATB) & as.logical(z$inclusion_flag_expanded_ATB_vs_nonATB)
    pri_atb <- sum(pri_flag & z$harmonized_label_4class == "ATB", na.rm = TRUE)
    pri_od <- sum(pri_flag & z$harmonized_label_4class == "OD", na.rm = TRUE)
    sp <- if (fam %in% external_families) {
      "external_validation"
    } else if (fam %in% development_families) {
      "development"
    } else {
      "not_task_eligible"
    }
    data.frame(
      cohort_family = fam,
      studies = collapse_unique_str(z$study),
      split_primary_ATB_vs_OD = sp,
      platform_type = collapse_unique_str(z$platform_type),
      tissue = collapse_unique_str(z$tissue),
      country = collapse_unique_str(z$country),
      geographical_region = collapse_unique_str(z$geographical_region),
      n_samples_harmonized = nrow(z),
      ATB = sum(z$harmonized_label_4class == "ATB", na.rm = TRUE),
      OD = sum(z$harmonized_label_4class == "OD", na.rm = TRUE),
      LTBI = sum(z$harmonized_label_4class == "LTBI", na.rm = TRUE),
      HC = sum(z$harmonized_label_4class == "HC", na.rm = TRUE),
      primary_ATB_vs_OD_ready_n = sum(pri_flag, na.rm = TRUE),
      primary_ATB_ready_n = pri_atb,
      primary_OD_ready_n = pri_od,
      expanded_ATB_vs_nonATB_ready_n = sum(exp_flag, na.rm = TRUE),
      mixed_ATB_OD_family = (pri_atb > 0L) && (pri_od > 0L),
      stringsAsFactors = FALSE
    )
  })
  t1 <- do.call(rbind, t1_rows)
  write_tsv_atomic(t1, file.path(man_table_dir, "Table1_included_cohorts.tsv"))
  message("Built manuscript/tables/Table1_included_cohorts.tsv")
}

# 2. Supplementary_Table_locked_external_performance.tsv (display copy of external_pooled_summary.tsv)
if (need_file(file.path(man_table_dir, "Supplementary_Table_locked_external_performance.tsv")) &&
    file.exists(project_path(file.path(out_dir, "external_pooled_summary.tsv")))) {
  ext_sum <- read_tsv(file.path(out_dir, "external_pooled_summary.tsv"))
  mlfinal_write_display_tsv(ext_sum, file.path(man_table_dir, "Supplementary_Table_locked_external_performance.tsv"))
  message("Built manuscript/tables/Supplementary_Table_locked_external_performance.tsv")
}

# 3. calibrated_operating_points_external.tsv
if (need_file(file.path(out_dir, "calibrated_operating_points_external.tsv")) ||
    need_file(file.path(man_table_dir, "Supplementary_Table_calibrated_operating_points_external.tsv"))) {
  selected <- read_tsv(file.path(out_dir, "selected_combinations.tsv"))
  oof <- read_tsv(file.path(out_dir, "development_oof_predictions.tsv.gz"))
  ext_pred <- read_tsv(file.path(out_dir, "external_predictions.tsv.gz"))

  pick_dev_thresholds <- function(y_dev, s_dev) {
    y <- as_binary(y_dev)
    s <- as.numeric(s_dev)
    keep <- !is.na(y) & is.finite(s)
    y <- y[keep]; s <- s[keep]
    ths <- sort(unique(c(0, 0.5, 1, s)), decreasing = TRUE)
    ord <- order(s)
    s_ord <- s[ord]
    y_ord <- y[ord]
    n_tot <- length(y_ord)
    n_pos <- sum(y_ord == 1L)
    n_neg <- n_tot - n_pos
    cs_pos <- c(0L, cumsum(y_ord == 1L))
    cs_neg <- c(0L, cumsum(y_ord == 0L))
    # Count of elements strictly < th equals findInterval(th, s_ord, left.open = TRUE)
    n_lt <- findInterval(ths, s_ord, left.open = TRUE)
    tp <- n_pos - cs_pos[n_lt + 1L]
    fp <- n_neg - cs_neg[n_lt + 1L]
    tn <- n_neg - fp
    sens <- if (n_pos > 0L) tp / n_pos else rep(NA_real_, length(ths))
    spec <- if (n_neg > 0L) tn / n_neg else rep(NA_real_, length(ths))
    ba <- (sens + spec) / 2
    pick_best <- function(idx, fallback_vec) {
      if (length(idx) == 0L) idx <- which.max(fallback_vec)
      ths[idx[which.max(ba[idx])]]
    }
    list(
      fixed_0.50 = 0.5,
      development_youden = ths[which.max(sens + spec - 1)],
      development_sensitivity_ge_0.90_max_specificity = pick_best(which(sens >= 0.90), sens),
      development_specificity_ge_0.70_max_sensitivity = pick_best(which(spec >= 0.70), spec)
    )
  }

  cal_op_rows <- list()
  for (i in seq_len(nrow(selected))) {
    combo <- selected[i, , drop = FALSE]
    dev <- oof[oof$combination_id == combo$combination_id, , drop = FALSE]
    ext <- ext_pred[ext_pred$combination_id == combo$combination_id & ext_pred$selected_role == combo$selected_role, , drop = FALSE]
    if (nrow(dev) == 0L || nrow(ext) == 0L) next

    platt <- mlaudit_fit_platt(dev$true_label, dev$score)
    iso <- sb_fit_isotonic(dev$true_label, dev$score)
    temp <- sb_fit_temperature(dev$true_label, dev$score)
    beta <- sb_fit_beta(dev$true_label, dev$score)

    dev_scores <- list(
      raw_uncalibrated = as.numeric(dev$score),
      development_oof_platt = mlaudit_predict_platt(platt, dev$score),
      development_oof_isotonic = sb_predict_isotonic(iso, dev$score),
      development_oof_temperature = sb_predict_temperature(temp, dev$score),
      development_oof_beta = sb_predict_beta(beta, dev$score)
    )
    ext_scores <- list(
      raw_uncalibrated = as.numeric(ext$score),
      development_oof_platt = mlaudit_predict_platt(platt, ext$score),
      development_oof_isotonic = sb_predict_isotonic(iso, ext$score),
      development_oof_temperature = sb_predict_temperature(temp, ext$score),
      development_oof_beta = sb_predict_beta(beta, ext$score)
    )

    for (method in names(ext_scores)) {
      ths <- pick_dev_thresholds(dev$true_label, dev_scores[[method]])
      es <- ext_scores[[method]]
      cal <- calibration_summary(ext$true_label, es)
      ece <- sb_ece(ext$true_label, es)
      for (strat in names(ths)) {
        th <- ths[[strat]]
        m <- compute_binary_metrics(ext$true_label, es, threshold = th)
        cal_op_rows[[length(cal_op_rows) + 1L]] <- data.frame(
          task = combo$task,
          selected_role = combo$selected_role,
          model = combo$selector_classifier,
          combination_id = combo$combination_id,
          calibration_method = method,
          threshold_strategy = strat,
          threshold_selected_on_dev_oof = th,
          external_sensitivity = m$sensitivity,
          external_specificity = m$specificity,
          external_PPV = m$PPV,
          external_NPV = m$NPV,
          external_Brier = m$Brier,
          external_ECE = ece,
          external_calibration_slope = cal$calibration_slope,
          external_AUROC = m$AUROC,
          external_AUPRC = m$AUPRC,
          calibration_fit_note = ifelse(method == "raw_uncalibrated", "none", "fit_on_development_oof_only"),
          stringsAsFactors = FALSE
        )
      }
    }
  }
  cal_ops <- do.call(rbind, cal_op_rows)
  write_tsv_atomic(cal_ops, file.path(out_dir, "calibrated_operating_points_external.tsv"))
  mlfinal_write_display_tsv(cal_ops, file.path(man_table_dir, "Supplementary_Table_calibrated_operating_points_external.tsv"))
  message(sprintf("Built calibrated_operating_points_external.tsv (%d rows)", nrow(cal_ops)))
}

# 4. selective_prediction_error_asymmetry.tsv & selective_prediction_family_level_coverage.tsv
if (need_file(file.path(out_dir, "selective_prediction_error_asymmetry.tsv")) ||
    need_file(file.path(out_dir, "selective_prediction_family_level_coverage.tsv")) ||
    need_file(file.path(man_table_dir, "Supplementary_Table_selective_prediction_error_asymmetry.tsv")) ||
    need_file(file.path(man_table_dir, "Supplementary_Table_selective_prediction_family_level_coverage.tsv"))) {
  sel_pts <- read_tsv(file.path(out_dir, "selective_prediction_operating_points.tsv"))
  ext_pred <- read_tsv(file.path(out_dir, "external_predictions.tsv.gz"))

  asym_rows <- list()
  fam_cov_rows <- list()
  for (i in seq_len(nrow(sel_pts))) {
    r <- sel_pts[i, , drop = FALSE]
    d <- ext_pred[ext_pred$task == r$task & ext_pred$selected_role == r$selected_role & ext_pred$combination_id == r$combination_id, , drop = FALSE]
    if (nrow(d) == 0L) next
    y <- as_binary(d$true_label)
    s <- as.numeric(d$score)
    lo <- as.numeric(r$lower_threshold)
    hi <- as.numeric(r$upper_threshold)
    ans <- (s <= lo) | (s >= hi)
    pred_pos <- s >= hi

    atb_idx <- y == 1L
    cmp_idx <- y == 0L
    tp <- sum(ans & atb_idx & pred_pos)
    fn <- sum(ans & atb_idx & !pred_pos)
    tn <- sum(ans & cmp_idx & !pred_pos)
    fp <- sum(ans & cmp_idx & pred_pos)
    ans_atb <- sum(ans & atb_idx)
    ans_cmp <- sum(ans & cmp_idx)

    asym_rows[[length(asym_rows) + 1L]] <- data.frame(
      task = r$task,
      selected_role = r$selected_role,
      model = r$model,
      combination_id = r$combination_id,
      selected_strategy = r$selected_strategy,
      lower_threshold = lo,
      upper_threshold = hi,
      n = nrow(d),
      answered_n = sum(ans),
      uncertain_n = sum(!ans),
      ATB_n = sum(atb_idx),
      comparator_n = sum(cmp_idx),
      ATB_coverage = if (sum(atb_idx) > 0L) ans_atb / sum(atb_idx) else NA_real_,
      comparator_coverage = if (sum(cmp_idx) > 0L) ans_cmp / sum(cmp_idx) else NA_real_,
      false_negative_rate_among_answered_ATB = if (ans_atb > 0L) fn / ans_atb else NA_real_,
      false_positive_rate_among_answered_comparator = if (ans_cmp > 0L) fp / ans_cmp else NA_real_,
      sensitivity_answered = if (ans_atb > 0L) tp / ans_atb else NA_real_,
      specificity_answered = if (ans_cmp > 0L) tn / ans_cmp else NA_real_,
      tp_answered = tp,
      tn_answered = tn,
      fp_answered = fp,
      fn_answered = fn,
      clinical_note = "Answered-sample error rates are conditional on non-abstained predictions.",
      stringsAsFactors = FALSE
    )

    for (fam in sort(unique(d$cohort_family))) {
      fidx <- d$cohort_family == fam
      fy <- y[fidx]; fans <- ans[fidx]; fpp <- pred_pos[fidx]
      fatb <- fy == 1L; fcmp <- fy == 0L
      fans_atb <- sum(fans & fatb); fans_cmp <- sum(fans & fcmp)
      ffn <- sum(fans & fatb & !fpp); ffp <- sum(fans & fcmp & fpp)
      fam_cov_rows[[length(fam_cov_rows) + 1L]] <- data.frame(
        task = r$task,
        selected_role = r$selected_role,
        model = r$model,
        selected_strategy = r$selected_strategy,
        cohort_family = fam,
        n = sum(fidx),
        ATB_n = sum(fatb),
        comparator_n = sum(fcmp),
        coverage = mean(fans),
        ATB_coverage = if (sum(fatb) > 0L) fans_atb / sum(fatb) else NA_real_,
        comparator_coverage = if (sum(fcmp) > 0L) fans_cmp / sum(fcmp) else NA_real_,
        false_negative_rate_among_answered_ATB = if (fans_atb > 0L) ffn / fans_atb else NA_real_,
        false_positive_rate_among_answered_comparator = if (fans_cmp > 0L) ffp / fans_cmp else NA_real_,
        answered_n = sum(fans),
        uncertain_n = sum(!fans),
        fp_answered = ffp,
        fn_answered = ffn,
        stringsAsFactors = FALSE
      )
    }
  }
  asym_df <- do.call(rbind, asym_rows)
  fam_cov_df <- do.call(rbind, fam_cov_rows)
  write_tsv_atomic(asym_df, file.path(out_dir, "selective_prediction_error_asymmetry.tsv"))
  mlfinal_write_display_tsv(asym_df, file.path(man_table_dir, "Supplementary_Table_selective_prediction_error_asymmetry.tsv"))
  write_tsv_atomic(fam_cov_df, file.path(out_dir, "selective_prediction_family_level_coverage.tsv"))
  mlfinal_write_display_tsv(fam_cov_df, file.path(man_table_dir, "Supplementary_Table_selective_prediction_family_level_coverage.tsv"))
  message(sprintf("Built selective_prediction_error_asymmetry (%d rows) and family_level_coverage (%d rows)", nrow(asym_df), nrow(fam_cov_df)))
}

# 5. all_model_development_external_evaluation.tsv (from script 10 saved base external predictions)
if (need_file(file.path(out_dir, "all_model_development_external_evaluation.tsv"))) {
  dev_perf <- read_tsv(file.path(out_dir, "development_combination_performance.tsv"))
  selected <- read_tsv(file.path(out_dir, "selected_combinations.tsv"))
  grid_status <- read_tsv(file.path(out_dir, "algorithm_combination_grid.tsv"))
  eval_rows <- list()
  for (task in tasks) {
    base_rel <- file.path(out_dir, sprintf("ensemble_external_base_predictions_%s.tsv.gz", automl_final_task_short(task)))
    if (!file.exists(project_path(base_rel))) next
    bp <- read_tsv(base_rel)
    cids <- unique(bp$combination_id)
    for (cid in cids) {
      d <- bp[bp$combination_id == cid, , drop = FALSE]
      m <- compute_binary_metrics(d$true_label, d$score, threshold = 0.5)
      cal <- calibration_summary(d$true_label, d$score)
      dp <- dev_perf[dev_perf$combination_id == cid, , drop = FALSE]
      gs <- grid_status[grid_status$combination_id == cid, , drop = FALSE]
      sel_src <- if (nrow(dp) > 0L) dp$selector[1] else d$selector[1]
      grp <- if (grepl("signature_scores", sel_src) && !grepl("stable_top", sel_src)) {
        "published_signature_scores"
      } else if (grepl("stable_top", sel_src)) {
        "stable_gene_rank"
      } else {
        "model_based_gene_selector"
      }
      eval_rows[[length(eval_rows) + 1L]] <- data.frame(
        task = task,
        combination_id = cid,
        normalization = if (nrow(dp) > 0L) dp$normalization[1] else d$normalization[1],
        feature_source = sel_src,
        selector_classifier = if (nrow(dp) > 0L) dp$selector_classifier[1] else d$selector_classifier[1],
        classifier = if (nrow(dp) > 0L) dp$classifier[1] else d$classifier[1],
        feature_source_group = grp,
        model_complexity = if (nrow(gs) > 0L) as.numeric(gs$median_model_features[1]) else NA_real_,
        development_AUROC = if (nrow(dp) > 0L) as.numeric(dp$AUROC[1]) else NA_real_,
        external_AUROC = m$AUROC,
        development_AUPRC = if (nrow(dp) > 0L) as.numeric(dp$AUPRC[1]) else NA_real_,
        external_AUPRC = m$AUPRC,
        external_Brier = m$Brier,
        external_calibration_slope = cal$calibration_slope,
        selected_final_model = cid %in% selected$combination_id,
        stringsAsFactors = FALSE
      )
    }
  }
  if (length(eval_rows) > 0L) {
    ev <- do.call(rbind, eval_rows)
    ev$rank_by_development <- NA_integer_
    ev$rank_by_external <- NA_integer_
    for (task in unique(ev$task)) {
      ix <- which(ev$task == task)
      ev$rank_by_development[ix] <- rank(-ev$development_AUROC[ix], ties.method = "min")
      ev$rank_by_external[ix] <- rank(-ev$external_AUROC[ix], ties.method = "min")
    }
    ev$evaluation_scope_note <- sprintf("top_development_models_with_saved_external_predictions_%d_of_%d_planned", nrow(ev), nrow(grid_status))
    ev <- ev[order(ev$task, ev$rank_by_development), , drop = FALSE]
    write_tsv_atomic(ev, file.path(out_dir, "all_model_development_external_evaluation.tsv"))
    message(sprintf("Built all_model_development_external_evaluation.tsv (%d rows)", nrow(ev)))
  }
}

# 6. paired_family_bootstrap_model_differences.tsv
if (need_file(file.path(out_dir, "paired_family_bootstrap_model_differences.tsv")) ||
    need_file(file.path(man_table_dir, "Supplementary_Table_paired_family_bootstrap_model_differences.tsv"))) {
  ext_pred <- read_tsv(file.path(out_dir, "external_predictions.tsv.gz"))
  sig_scores <- read_tsv("results/benchmark/signature_scores_by_sample.tsv.gz")
  overlap <- read_tsv("results/benchmark/signature_training_overlap_by_study.tsv")
  overlap$overlap_key <- paste(overlap$signature_id, overlap$cohort_family, sep = "__")
  h2h_ref_path <- file.path(out_dir, "reference_signature_locked_external_head_to_head.tsv")
  h2h <- if (file.exists(project_path(h2h_ref_path))) {
    read_tsv(h2h_ref_path)
  } else {
    read_tsv(file.path(out_dir, "published_signature_locked_external_head_to_head.tsv"))
  }
  ov_bench <- if (file.exists(project_path(file.path(out_dir, "overlap_aware_signature_benchmark.tsv")))) {
    read_tsv(file.path(out_dir, "overlap_aware_signature_benchmark.tsv"))
  } else {
    data.frame()
  }
  bench_dev <- read_tsv("results/benchmark/benchmark_rank_table_development.tsv")
  ens_ext <- if (file.exists(project_path(file.path(out_dir, "ensemble_external_predictions.tsv.gz")))) {
    read_tsv(file.path(out_dir, "ensemble_external_predictions.tsv.gz"))
  } else {
    data.frame()
  }

  fast_roc_auc <- function(y_bin, sc) {
    n1 <- sum(y_bin == 1L)
    n0 <- length(y_bin) - n1
    if (n1 == 0L || n0 == 0L) return(NA_real_)
    r <- rank(sc)
    (sum(r[y_bin == 1L]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  }

  # Paired family-cluster intervals use the exact bootstrap distribution. For G shared
  # families, every size-G family multiset is enumerated with its multinomial probability.
  # Single-model CIs remain unchanged (n_boot = 1000, seed = 20260502).
  family_multisets <- function(g) {
    out <- vector("list", as.integer(choose(2L * g - 1L, g)))
    current <- integer(g)
    n <- 0L
    fill <- function(k, start) {
      if (k > g) {
        n <<- n + 1L
        out[[n]] <<- current
        return(invisible(NULL))
      }
      for (i in start:g) {
        current[k] <<- i
        fill(k + 1L, i)
      }
      invisible(NULL)
    }
    fill(1L, 1L)
    out
  }
  weighted_empirical_quantile <- function(x, w, probs) {
    ord <- order(x)
    x <- x[ord]
    cumulative <- cumsum(w[ord]) / sum(w)
    vapply(probs, function(p) x[which(cumulative >= p)[1L]], numeric(1))
  }
  exact_paired_diff <- function(df) {
    fams <- sort(unique(df$cohort_family))
    ma <- compute_binary_metrics(df$true_label, df$score_a)
    mb <- compute_binary_metrics(df$true_label, df$score_b)
    ca <- calibration_summary(df$true_label, df$score_a)
    cb <- calibration_summary(df$true_label, df$score_b)
    obs_da <- ma$AUROC - mb$AUROC
    obs_dp <- ma$AUPRC - mb$AUPRC
    obs_db <- ma$Brier - mb$Brier
    obs_ds <- abs(ca$calibration_slope - 1) - abs(cb$calibration_slope - 1)
    if (length(fams) < 2L) {
      return(list(da = obs_da, dp = obs_dp, db = obs_db, ds = obs_ds,
                  da_lo = NA_real_, da_hi = NA_real_, dp_lo = NA_real_, dp_hi = NA_real_, db_lo = NA_real_, db_hi = NA_real_))
    }
    y_all <- as_binary(df$true_label)
    sa_all <- as.numeric(df$score_a)
    sb_all <- as.numeric(df$score_b)
    g <- length(fams)
    by_fam <- split(seq_len(nrow(df)), df$cohort_family)[fams]
    combinations <- family_multisets(g)
    weights <- vapply(combinations, function(v) {
      counts <- tabulate(v, nbins = g)
      exp(lfactorial(g) - sum(lfactorial(counts)) - g * log(g))
    }, numeric(1))
    vals <- vapply(combinations, function(v) {
      idx <- unlist(by_fam[v], use.names = FALSE)
      yb <- y_all[idx]; sa <- sa_all[idx]; sb <- sb_all[idx]
      c(
        da = fast_roc_auc(yb, sa) - fast_roc_auc(yb, sb),
        dp = compute_pr_auc(yb, sa) - compute_pr_auc(yb, sb),
        # Retain the established Brier interval calculation; point estimates remain unclipped.
        db = mean((yb - pmin(pmax(sa, 1e-6), 1 - 1e-6))^2, na.rm = TRUE) -
          mean((yb - pmin(pmax(sb, 1e-6), 1 - 1e-6))^2, na.rm = TRUE)
      )
    }, numeric(3))
    da_q <- weighted_empirical_quantile(vals["da", ], weights, c(0.025, 0.975))
    dp_q <- weighted_empirical_quantile(vals["dp", ], weights, c(0.025, 0.975))
    db_q <- weighted_empirical_quantile(vals["db", ], weights, c(0.025, 0.975))
    list(
      da = obs_da, dp = obs_dp, db = obs_db, ds = obs_ds,
      da_lo = da_q[1], da_hi = da_q[2],
      dp_lo = dp_q[1], dp_hi = dp_q[2],
      db_lo = db_q[1], db_hi = db_q[2]
    )
  }

  pair_rows <- list()
  for (task in tasks) {
    ref <- ext_pred[ext_pred$task == task & ext_pred$selected_role == "best_performance", , drop = FALSE]
    if (nrow(ref) == 0L) next
    ref_model <- ref$selector_classifier[1]
    th2h <- h2h[h2h$task == task & h2h$model_layer != "final_best_performance", , drop = FALSE]
    if (nrow(ov_bench) > 0L) {
      ov_sub <- ov_bench[ov_bench$task == task & ov_bench$benchmark_scope == "primary_overlap_free_locked_external", , drop = FALSE]
      ov_sub <- ov_sub[order(-ov_sub$AUROC, -ov_sub$AUPRC), , drop = FALSE]
      top_ov <- head(unique(ov_sub$signature_id), 11L)
      extra_sigs <- setdiff(top_ov, th2h$signature_or_model[th2h$model_layer == "published_signature"])
      if (length(extra_sigs) > 0L) {
        add_rows <- data.frame(
          signature_or_model = extra_sigs,
          model_layer = "published_signature",
          selection_basis = "top_locked_external_overlap_free",
          stringsAsFactors = FALSE
        )
        for (nm in setdiff(names(th2h), names(add_rows))) add_rows[[nm]] <- NA
        th2h <- rbind(th2h, add_rows[, names(th2h), drop = FALSE])
      }
    }

    # Build top-signature ensemble scores matching script 13
    task_bench <- bench_dev[bench_dev$task == task, , drop = FALSE]
    task_bench <- task_bench[order(-task_bench$AUROC, -task_bench$AUPRC), , drop = FALSE]
    top_for_ens <- head(task_bench$signature_id[task_bench$signature_id %in% unique(sig_scores$signature_id)], 10L)
    sig_ens_map <- list()
    if (length(top_for_ens) >= 2L) {
      wide <- stats::reshape(sig_scores[sig_scores$task == task & sig_scores$signature_id %in% top_for_ens, ],
        idvar = c("standard_sample_id", "study", "cohort_family", "true_label"),
        timevar = "signature_id", direction = "wide")
      score_cols <- grep("^score\\.", names(wide), value = TRUE)
      dev_w <- wide[wide$cohort_family %in% development_families, , drop = FALSE]
      ext_w <- wide[wide$cohort_family %in% external_families, , drop = FALSE]
      sig_ens_map$mean_top10_published_signatures <- data.frame(
        standard_sample_id = ext_w$standard_sample_id,
        score_b = rowMeans(ext_w[, score_cols, drop = FALSE], na.rm = TRUE),
        stringsAsFactors = FALSE
      )
      sig_ens_map$max_top10_published_signatures <- data.frame(
        standard_sample_id = ext_w$standard_sample_id,
        score_b = apply(ext_w[, score_cols, drop = FALSE], 1, max, na.rm = TRUE),
        stringsAsFactors = FALSE
      )
      complete_dev <- stats::complete.cases(dev_w[, score_cols, drop = FALSE])
      if (sum(complete_dev) >= 20L && length(unique(as_binary(dev_w$true_label[complete_dev]))) == 2L) {
        form <- stats::as.formula(paste("as_binary(true_label) ~", paste(sprintf("`%s`", score_cols), collapse = " + ")))
        fit <- try(stats::glm(form, data = dev_w[complete_dev, c("true_label", score_cols), drop = FALSE], family = stats::binomial()), silent = TRUE)
        if (!inherits(fit, "try-error")) {
          sig_ens_map$logistic_top10_published_signatures <- data.frame(
            standard_sample_id = ext_w$standard_sample_id,
            score_b = as.numeric(stats::predict(fit, newdata = ext_w[, score_cols, drop = FALSE], type = "response")),
            stringsAsFactors = FALSE
          )
        }
      }
    }

    for (j in seq_len(nrow(th2h))) {
      row <- th2h[j, , drop = FALSE]
      mb_name <- row$signature_or_model
      mb_layer <- row$model_layer
      scope <- "all_locked_external"
      b_df <- NULL

      if (mb_layer == "published_signature") {
        s0 <- sig_scores[sig_scores$task == task & sig_scores$signature_id == mb_name & sig_scores$cohort_family %in% external_families, , drop = FALSE]
        ov_fam <- unique(s0$cohort_family[paste(mb_name, s0$cohort_family, sep = "__") %in% overlap$overlap_key])
        s0 <- s0[!s0$cohort_family %in% ov_fam, , drop = FALSE]
        scope <- "overlap_free_locked_external"
        b_df <- data.frame(standard_sample_id = s0$standard_sample_id, score_b = as.numeric(s0$score), stringsAsFactors = FALSE)
      } else if (mb_layer == "published_signature_ensemble" && mb_name %in% names(sig_ens_map)) {
        b_df <- sig_ens_map[[mb_name]]
      } else if (mb_layer == "final_best_sparse") {
        s0 <- ext_pred[ext_pred$task == task & ext_pred$selected_role == "best_sparse", , drop = FALSE]
        b_df <- data.frame(standard_sample_id = s0$standard_sample_id, score_b = as.numeric(s0$score), stringsAsFactors = FALSE)
      }

      if (is.null(b_df) || nrow(b_df) == 0L) next
      m <- merge(
        data.frame(standard_sample_id = ref$standard_sample_id, cohort_family = ref$cohort_family, true_label = ref$true_label, score_a = as.numeric(ref$score), stringsAsFactors = FALSE),
        b_df[is.finite(b_df$score_b), , drop = FALSE],
        by = "standard_sample_id"
      )
      if (nrow(m) < 10L) next
      res <- exact_paired_diff(m)
      interp <- if (is.finite(res$da_lo) && res$da_lo > 0) {
        "final_model_AUROC_higher_on_shared_external_families"
      } else if (is.finite(res$da_hi) && res$da_hi < 0) {
        "comparator_higher_AUROC_CI_excludes_zero"
      } else {
        "AUROC_delta_CI_crosses_zero_or_is_unstable"
      }
      impl_basis <- if (identical(mb_name, "Sweeney_OD_3")) {
        if (identical(task, "primary_ATB_vs_OD")) {
          "signed_mean_rank_approximation_only; exact_formula_delta_is_-0.047_CI_-0.090_to_-0.005_in_S3_Table2"
        } else {
          "signed_mean_rank_approximation_only_expanded_task"
        }
      } else if (identical(mb_name, "Hoang_OD_3")) {
        "unsigned_mean_rank_exploratory_1of3_genes_33.3pct"
      } else if (identical(mb_name, "Hoang_OD_20")) {
        "unsigned_mean_rank_exploratory_12of20_genes_60.0pct"
      } else if (identical(mb_name, "Hoang_OD_13")) {
        if (identical(task, "primary_ATB_vs_OD")) "unsigned_mean_rank_exploratory_10of13_genes_76.9pct" else "unsigned_mean_rank_exploratory_9of13_genes_69.2pct"
      } else if (grepl("ensemble", mb_layer)) {
        "7_signature_signed_ensemble_see_S3"
      } else if (grepl("signature", mb_layer)) {
        "gene_set_approximation_see_S3"
      } else {
        "locked_ML_model"
      }
      cmp_status <- if (identical(mb_name, "Hoang_OD_3")) {
        "excluded_low_coverage_below_60pct_exploratory"
      } else if (identical(mb_name, "Sweeney_OD_3")) {
        "gene_set_approx_distinct_from_Tier1_exact_formula"
      } else if (mb_name %in% c("Hoang_OD_20", "Hoang_OD_13")) {
        "included_exploratory_unsigned_ge60pct"
      } else {
        "included_standard_comparison"
      }
      pair_rows[[length(pair_rows) + 1L]] <- data.frame(
        task = task,
        model_a = ref_model,
        model_a_layer = "final_best_performance",
        model_b = mb_name,
        model_b_layer = mb_layer,
        model_b_evaluation_scope = scope,
        comparator_reason = if ("comparator_reason" %in% names(row) && nzchar(as.character(row$comparator_reason))) as.character(row$comparator_reason) else as.character(row$selection_basis),
        n_shared_samples = nrow(m),
        n_shared_families = length(unique(m$cohort_family)),
        delta_AUROC = res$da,
        delta_AUPRC = res$dp,
        delta_Brier = res$db,
        delta_calibration_slope_abs_error = res$ds,
        delta_AUROC_ci_low = res$da_lo,
        delta_AUROC_ci_high = res$da_hi,
        delta_AUPRC_ci_low = res$dp_lo,
        delta_AUPRC_ci_high = res$dp_hi,
        delta_Brier_ci_low = res$db_lo,
        delta_Brier_ci_high = res$db_hi,
        interpretation = interp,
        implementation_basis = impl_basis,
        primary_comparison_status = cmp_status,
        stringsAsFactors = FALSE
      )
    }

    # Include development-selected ML ensemble if available
    if (nrow(ens_ext) > 0L) {
      ee <- ens_ext[ens_ext$task == task, , drop = FALSE]
      for (em in unique(ee$ensemble_method)) {
        s0 <- ee[ee$ensemble_method == em, , drop = FALSE]
        m <- merge(
          data.frame(standard_sample_id = ref$standard_sample_id, cohort_family = ref$cohort_family, true_label = ref$true_label, score_a = as.numeric(ref$score), stringsAsFactors = FALSE),
          data.frame(standard_sample_id = s0$standard_sample_id, score_b = as.numeric(s0$score), stringsAsFactors = FALSE),
          by = "standard_sample_id"
        )
        if (nrow(m) < 10L) next
        res <- exact_paired_diff(m)
        interp <- if (is.finite(res$da_lo) && res$da_lo > 0) {
          "final_model_AUROC_higher_on_shared_external_families"
        } else if (is.finite(res$da_hi) && res$da_hi < 0) {
          "comparator_higher_AUROC_CI_excludes_zero"
        } else {
          "AUROC_delta_CI_crosses_zero_or_is_unstable"
        }
        pair_rows[[length(pair_rows) + 1L]] <- data.frame(
          task = task,
          model_a = ref_model,
          model_a_layer = "final_best_performance",
          model_b = em,
          model_b_layer = "development_selected_ensemble",
          model_b_evaluation_scope = "all_locked_external",
          comparator_reason = "development_selected_ml_ensemble",
          n_shared_samples = nrow(m),
          n_shared_families = length(unique(m$cohort_family)),
          delta_AUROC = res$da,
          delta_AUPRC = res$dp,
          delta_Brier = res$db,
          delta_calibration_slope_abs_error = res$ds,
          delta_AUROC_ci_low = res$da_lo,
          delta_AUROC_ci_high = res$da_hi,
          delta_AUPRC_ci_low = res$dp_lo,
          delta_AUPRC_ci_high = res$dp_hi,
          delta_Brier_ci_low = res$db_lo,
          delta_Brier_ci_high = res$db_hi,
          interpretation = interp,
          implementation_basis = "development_selected_ml_ensemble",
          primary_comparison_status = "included_standard_comparison",
          stringsAsFactors = FALSE
        )
      }
    }
  }
  paired_df <- do.call(rbind, pair_rows)
  paired_df <- paired_df[order(paired_df$task, paired_df$delta_AUROC), , drop = FALSE]
  write_tsv_atomic(paired_df, file.path(out_dir, "paired_family_bootstrap_model_differences.tsv"))
  paired_disp <- mlfinal_sanitize_terms(paired_df)
  for (col_nm in c("model_b", "model_b_layer", "comparator_reason")) {
    if (col_nm %in% names(paired_disp)) {
      paired_disp[[col_nm]] <- gsub("mean_top10_reference_signatures", "mean_7_signed_reference_signatures", paired_disp[[col_nm]], fixed = TRUE)
      paired_disp[[col_nm]] <- gsub("max_top10_reference_signatures", "max_7_signed_reference_signatures", paired_disp[[col_nm]], fixed = TRUE)
      paired_disp[[col_nm]] <- gsub("logistic_top10_reference_signatures", "logistic_7_signed_reference_signatures", paired_disp[[col_nm]], fixed = TRUE)
      paired_disp[[col_nm]] <- gsub("final_best_sparse", "final_penalized_linear", paired_disp[[col_nm]], fixed = TRUE)
      paired_disp[[col_nm]] <- gsub("development_top10", "development_signed_7", paired_disp[[col_nm]], fixed = TRUE)
    }
  }
  write_tsv_atomic(paired_disp, file.path(man_table_dir, "Supplementary_Table_paired_family_bootstrap_model_differences.tsv"))
  message(sprintf("Built paired_family_bootstrap_model_differences.tsv (%d rows)", nrow(paired_df)))
}

stopifnot(identical(lock_hash_before, hash_file_or_object("config/external_validation_lockfile.json")))
message("Summary table build stage complete; external lockfile unchanged.")
