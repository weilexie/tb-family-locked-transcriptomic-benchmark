sf_plot_figure2 <- function() {
  tiered_path <- sf_resolve("07_results/05_sensitivity_analyses/02_tiered_reference_benchmark/tiered_primary_benchmark.tsv")
  h2h <- sf_read_tsv(tiered_path)
  # Assign Figure 2 tiered comparator display categories
  h2h$category <- dplyr::case_when(
    h2h$comparator_id == "Signature_score_SVM" ~ "Final locked ML model",
    h2h$comparator_id == "Signature_score_ElasticNet" ~ "Penalized-linear ML model",
    grepl("^Tier 1", h2h$tier) ~ "Published fixed formula",
    grepl("^Tier 3", h2h$tier) ~ "7-signature signed ensemble",
    grepl("^Tier 2a", h2h$tier) ~ "Signed gene-set (\u226560%)",
    TRUE ~ "Unsigned gene-set (\u226560%)"
  )
  h2h$category <- factor(h2h$category, levels = c(
    "Final locked ML model",
    "Penalized-linear ML model",
    "Published fixed formula",
    "7-signature signed ensemble",
    "Signed gene-set (\u226560%)",
    "Unsigned gene-set (\u226560%)"
  ))

  short_role <- dplyr::case_when(
    h2h$comparator_id == "Signature_score_SVM" ~ "final locked model",
    h2h$comparator_id == "Signature_score_ElasticNet" ~ "penalized-linear model",
    h2h$comparator_id == "Gliddon_OD_3_formula" ~ "published formula (TB vs LTBI)",
    grepl("^Tier 1", h2h$tier) ~ "published fixed formula",
    grepl("^Tier 3", h2h$tier) ~ "7-sig signed ensemble",
    grepl("^Tier 2a", h2h$tier) ~ "signed gene-set",
    TRUE ~ "unsigned gene-set"
  )
  short_name <- h2h$display_label
  short_name[short_name == "Signature-score SVM (primary best)"] <- "Signature-score SVM"
  short_name[short_name == "Signature-score elastic-net (primary penalized-linear)"] <- "Penalized-linear primary"
  short_name[short_name == "Gliddon OD-3 (published formula; TB vs LTBI context)"] <- "Gliddon OD-3 (formula)"
  short_name[short_name == "Sweeney OD-3 (published formula)"] <- "Sweeney OD-3 (formula)"
  short_name[short_name == "Gliddon OD-4 (published formula)"] <- "Gliddon OD-4 (formula)"
  h2h$display_name <- short_name

  cov_txt <- ifelse(is.na(h2h$genes_mapped), "", sprintf("; %d/%d genes", h2h$genes_mapped, h2h$genes_total))
  h2h$axis_label <- paste0(
    h2h$display_name, "\n",
    short_role, cov_txt, "; n=", h2h$n_samples, ", ", h2h$n_families, " families"
  )

  # Use canonical primary family-cluster CI for selected models from locked table so numbers match text exactly
  fc <- sf_sanitize(sf_read_tsv("results/ml_final/family_cluster_bootstrap_ci.tsv"))
  h2h$plot_ci_low <- NA_real_
  h2h$plot_ci_high <- NA_real_
  svm_fc <- fc[fc$task == "primary_ATB_vs_OD" & fc$selected_role == "best_performance", ][1, ]
  en_fc  <- fc[fc$task == "primary_ATB_vs_OD" & fc$selected_role == "best_sparse", ][1, ]
  idx_svm <- which(h2h$comparator_id == "Signature_score_SVM")
  idx_en  <- which(h2h$comparator_id == "Signature_score_ElasticNet")
  h2h$plot_ci_low[idx_svm]  <- svm_fc$AUROC_ci_low
  h2h$plot_ci_high[idx_svm] <- svm_fc$AUROC_ci_high
  h2h$plot_ci_low[idx_en]   <- en_fc$AUROC_ci_low
  h2h$plot_ci_high[idx_en]  <- en_fc$AUROC_ci_high
  # Also show family-cluster 95% CI on published fixed formulas for transparent inference
  pf_idx <- which(grepl("^Tier 1", h2h$tier))
  h2h$plot_ci_low[pf_idx]  <- h2h$ci_6fam_low[pf_idx]
  h2h$plot_ci_high[pf_idx] <- h2h$ci_6fam_high[pf_idx]
  h2h$has_auroc_ci <- is.finite(h2h$plot_ci_low) & is.finite(h2h$plot_ci_high) & (h2h$plot_ci_high > h2h$plot_ci_low)

  h2h <- h2h[order(h2h$AUROC), ]
  h2h$axis_label <- factor(h2h$axis_label, levels = unique(h2h$axis_label))
  shared_y_levels <- levels(h2h$axis_label)
  shared_y_expand <- ggplot2::expansion(mult = c(0.02, 0.04))

  cat_vals <- c(
    "Final locked ML model" = sf_cols$primary,
    "Penalized-linear ML model" = sf_cols$sparse,
    "Published fixed formula" = "#4E8A8B",
    "7-signature signed ensemble" = sf_cols$ensemble,
    "Signed gene-set (\u226560%)" = sf_cols$signature,
    "Unsigned gene-set (\u226560%)" = sf_cols$negative
  )

  # Panel A: development OOF spectrum and tiered external evidence anchors (coverage >=60%)
  dev_grid <- sf_sanitize(sf_read_tsv("results/ml_final/development_combination_performance.tsv"))
  dev_grid <- dev_grid[is.finite(dev_grid$AUROC), , drop = FALSE]
  dev_grid$task_group <- sf_short_task(dev_grid$task)
  dev_grid$selector_group <- sf_selector_group(dev_grid$selector)
  selector_levels <- c("Stepwise GLM selectors", "Model-based selectors", "Stable gene panels", "Stable genes + signatures", "Reference-signature scores")
  dev_grid$selector_group <- factor(dev_grid$selector_group, levels = selector_levels)
  dev_grid$selector_y <- as.numeric(dev_grid$selector_group)
  group_median <- stats::aggregate(AUROC ~ selector_group + selector_y, dev_grid, median, na.rm = TRUE)
  ext_grid <- sf_sanitize(sf_read_tsv("results/ml_final/all_model_development_external_evaluation.tsv"))
  ext_grid <- ext_grid[ext_grid$task == "primary_ATB_vs_OD" & is.finite(ext_grid$external_AUROC), , drop = FALSE]
  wf_src <- sf_sanitize(sf_read_tsv("results/ml_final/negative_control_family_stratified_permutation.tsv"))
  floor_row <- wf_src[wf_src$task == "primary_ATB_vs_OD" & wf_src$selected_role == "best_performance", , drop = FALSE][1, ]
  final_row <- h2h[h2h$comparator_id == "Signature_score_SVM", , drop = FALSE][1, ]
  ens_row   <- h2h[h2h$comparator_id == "mean_7_signed_signatures", , drop = FALSE][1, ]
  sween_row <- h2h[h2h$comparator_id == "Sweeney_OD_3_formula", , drop = FALSE][1, ]

  spectrum <- data.frame(
    point_type = "anchor",
    anchor_role = c("within_family_permutation_benchmark", "final_locked_model", "published_formula_benchmark", "signed_ensemble_benchmark"),
    label = c(
      sprintf("Within-family\npermutation %.3f", floor_row$AUROC_median),
      sprintf("Final SVM\n%.3f", final_row$AUROC),
      sprintf("Sweeney formula\n%.3f (5 fam)", sween_row$AUROC),
      sprintf("7-sig signed\nensemble %.3f", ens_row$AUROC)
    ),
    AUROC = c(floor_row$AUROC_median, final_row$AUROC, sween_row$AUROC, ens_row$AUROC),
    anchor_class = c("negative_control", "final_model", "published_formula", "ensemble_benchmark"),
    label_y = 1 + c(-.30, .30, -.30, .30),
    y = 1,
    stringsAsFactors = FALSE
  )

  external_y <- max(dev_grid$selector_y, na.rm = TRUE) + .55

  p3a_anchor <- ggplot2::ggplot() +
    ggplot2::geom_segment(ggplot2::aes(x = floor_row$AUROC_median, xend = ens_row$AUROC, y = 1, yend = 1), linewidth = 1.05, colour = sf_cols$warning) +
    ggplot2::geom_point(data = spectrum[spectrum$anchor_class == "negative_control", ], ggplot2::aes(x = AUROC, y = y), shape = 21, size = 4.0, fill = sf_cols$warning, colour = sf_cols$ink, stroke = .34) +
    ggplot2::geom_point(data = spectrum[spectrum$anchor_class == "final_model", ], ggplot2::aes(x = AUROC, y = y), shape = 21, size = 3.5, fill = sf_cols$primary, colour = sf_cols$ink, stroke = .30) +
    ggplot2::geom_point(data = spectrum[spectrum$anchor_class == "published_formula", ], ggplot2::aes(x = AUROC, y = y), shape = 21, size = 3.5, fill = "#4E8A8B", colour = sf_cols$ink, stroke = .30) +
    ggplot2::geom_point(data = spectrum[spectrum$anchor_class == "ensemble_benchmark", ], ggplot2::aes(x = AUROC, y = y), shape = 21, size = 4.0, fill = sf_cols$ensemble, colour = sf_cols$ink, stroke = .34) +
    ggrepel::geom_label_repel(
      data = spectrum,
      ggplot2::aes(x = AUROC, y = y, label = label, fill = anchor_class),
      nudge_y = spectrum$label_y - 1,
      nudge_x = c(0, -0.015, -0.018, 0.022),
      min.segment.length = 0, segment.size = .18, size = 1.95,
      label.padding = grid::unit(.08, "lines"), max.overlaps = Inf,
      colour = sf_cols$ink, show.legend = FALSE
    ) +
    ggplot2::scale_x_continuous(limits = c(.48, .86), breaks = c(.5, .6, .7, .8), labels = NULL, expand = c(0, 0)) +
    ggplot2::scale_y_continuous(breaks = 1, labels = "Evidence\nanchors") +
    ggplot2::scale_fill_manual(values = c(
      "negative_control" = sf_cols$warning_light,
      "final_model" = sf_cols$primary_light,
      "published_formula" = "#E2F1F1",
      "ensemble_benchmark" = "#E4F1EE"
    ), guide = "none") +
    ggplot2::coord_cartesian(xlim = c(.48, .86), ylim = c(.52, 1.48), clip = "off") +
    ggplot2::labs(x = NULL, y = NULL) +
    sf_theme(7.0) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_text(size = 6.0, colour = sf_cols$ink),
      axis.ticks.y = ggplot2::element_blank(),
      panel.border = ggplot2::element_blank(),
      legend.position = "none",
      plot.margin = ggplot2::margin(4, 5.5, 0, 5.5)
    ) +
    sf_panel_tag("A")

  p3a_points <- ggplot2::ggplot() +
    ggplot2::geom_point(data = dev_grid, ggplot2::aes(x = AUROC, y = selector_y, colour = selector_group, shape = task_group), alpha = .40, size = 1.10, position = ggplot2::position_jitter(height = .12, width = 0)) +
    ggplot2::geom_segment(data = group_median, ggplot2::aes(x = AUROC, xend = AUROC, y = selector_y - .28, yend = selector_y + .28), linewidth = .55, colour = sf_cols$ink) +
    ggplot2::geom_point(data = ext_grid, ggplot2::aes(x = external_AUROC, y = external_y), shape = 23, fill = sf_cols$signature_light, colour = sf_cols$ink, stroke = .25, alpha = .92, size = 2.35, position = ggplot2::position_jitter(height = .055, width = 0)) +
    ggplot2::scale_y_continuous(
      breaks = c(seq_along(selector_levels), external_y),
      labels = c(selector_levels, sprintf("Locked external\npredictions (n=%d)", nrow(ext_grid)))
    ) +
    ggplot2::scale_colour_manual(values = c(
      "Reference-signature scores" = sf_cols$ensemble,
      "Stable genes + signatures" = sf_cols$expanded,
      "Stable gene panels" = sf_cols$signature,
      "Model-based selectors" = sf_cols$primary,
      "Stepwise GLM selectors" = sf_cols$warning
    ), guide = "none") +
    ggplot2::scale_shape_manual(values = c("Primary" = 16, "Expanded" = 1), name = NULL) +
    ggplot2::coord_cartesian(xlim = c(.48, .86), ylim = c(.35, external_y + .45), clip = "on") +
    ggplot2::labs(x = "AUROC", y = NULL) +
    sf_theme(7.0) +
    ggplot2::guides(shape = ggplot2::guide_legend(override.aes = list(colour = sf_cols$ink, size = 2.3), nrow = 1)) +
    ggplot2::theme(
      axis.text.y = ggplot2::element_text(size = 6.0, colour = sf_cols$ink),
      axis.ticks.y = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(fill = NA, colour = sf_cols$border, linewidth = .34),
      legend.position = "bottom",
      legend.justification = "left",
      legend.box.just = "left",
      plot.margin = ggplot2::margin(0, 5.5, 3, 5.5)
    )
  p3a <- p3a_anchor / p3a_points + patchwork::plot_layout(heights = c(.36, .80))

  # Panel B: Tiered, coverage-filtered (>=60%) primary benchmark
  auroc_col_x <- 0.975
  auprc_col_x <- 1.045
  p3rank <- ggplot2::ggplot(h2h, ggplot2::aes(y = axis_label, x = AUROC)) +
    ggplot2::geom_segment(
      data = h2h[h2h$has_auroc_ci, , drop = FALSE],
      ggplot2::aes(x = plot_ci_low, xend = plot_ci_high, yend = axis_label),
      linewidth = .48, colour = sf_cols$ink, alpha = .68
    ) +
    ggplot2::geom_point(ggplot2::aes(fill = category), shape = 21, size = 2.45, colour = sf_cols$ink, stroke = .22) +
    ggplot2::geom_text(ggplot2::aes(x = auroc_col_x, label = sprintf("%0.3f", AUROC)), hjust = 1, size = 1.82, colour = sf_cols$muted, family = "mono") +
    ggplot2::geom_text(ggplot2::aes(x = auprc_col_x, label = sprintf("%0.3f", AUPRC)), hjust = 1, size = 1.82, colour = sf_cols$muted, family = "mono") +
    ggplot2::annotate("text", x = auroc_col_x, y = Inf, label = "AUROC", hjust = 1, vjust = 1.35, size = 1.90, fontface = "bold", colour = sf_cols$muted, family = "mono") +
    ggplot2::annotate("text", x = auprc_col_x, y = Inf, label = "AUPRC", hjust = 1, vjust = 1.35, size = 1.90, fontface = "bold", colour = sf_cols$muted, family = "mono") +
    ggplot2::scale_fill_manual(values = cat_vals, name = NULL) +
    ggplot2::scale_y_discrete(limits = shared_y_levels, expand = shared_y_expand) +
    ggplot2::scale_x_continuous(breaks = c(0.6, 0.7, 0.8), expand = ggplot2::expansion(mult = c(0, 0))) +
    ggplot2::coord_cartesian(xlim = c(0.54, 1.07), clip = "off") +
    ggplot2::labs(x = "AUROC on locked external primary task (coverage \u226560%)", y = NULL) +
    sf_theme(6.8) +
    ggplot2::guides(fill = ggplot2::guide_legend(nrow = 2, byrow = TRUE, override.aes = list(size = 2.4))) +
    ggplot2::theme(
      legend.position = "bottom",
      legend.justification = "left",
      legend.text = ggplot2::element_text(size = 5.5),
      legend.key.height = grid::unit(2.6, "mm"),
      legend.key.width = grid::unit(3.6, "mm"),
      axis.text.y = ggplot2::element_text(size = 4.9, lineheight = .82),
      plot.tag = ggplot2::element_text(face = "bold", size = 9.6, colour = sf_cols$ink, hjust = 0, vjust = 1),
      plot.margin = ggplot2::margin(6, 7, 4, 5.5)
    ) +
    sf_panel_tag("B", x = 0.00, y = 1.00)

  # Panel C: Paired delta AUROC (SVM minus comparator, 6-family cluster 95% CI)
  delta <- h2h[h2h$comparator_id != "Signature_score_SVM", , drop = FALSE]
  delta_xlim <- range(c(delta$delta_ci_6fam_low, delta$delta_ci_6fam_high), na.rm = TRUE)
  delta_xlim[1] <- floor((delta_xlim[1] - 0.01) / 0.05) * 0.05
  delta_xlim[2] <- ceiling((delta_xlim[2] + 0.01) / 0.05) * 0.05
  p3c <- ggplot2::ggplot(delta, ggplot2::aes(y = axis_label, x = paired_delta_svm_minus_comp)) +
    ggplot2::geom_vline(xintercept = 0, linetype = 2, colour = sf_cols$muted, linewidth = .24) +
    ggplot2::geom_segment(ggplot2::aes(x = delta_ci_6fam_low, xend = delta_ci_6fam_high, yend = axis_label), linewidth = .48, colour = sf_cols$ink) +
    ggplot2::geom_point(ggplot2::aes(fill = paired_delta_svm_minus_comp < 0), shape = 21, size = 2.25, colour = sf_cols$ink, stroke = .22) +
    ggplot2::scale_fill_manual(values = c("TRUE" = sf_cols$warning, "FALSE" = sf_cols$primary_light), guide = "none") +
    ggplot2::scale_y_discrete(limits = shared_y_levels, drop = FALSE, expand = shared_y_expand) +
    ggplot2::coord_cartesian(xlim = delta_xlim, clip = "on") +
    ggplot2::labs(x = "Paired delta AUROC (SVM - comparator)", y = NULL) +
    sf_theme(6.8) +
    ggplot2::theme(
      axis.text.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      plot.tag = ggplot2::element_text(face = "bold", size = 9.6, colour = sf_cols$ink, hjust = 0, vjust = 1),
      plot.margin = ggplot2::margin(6, 5.5, 22, 16)
    ) +
    sf_panel_tag("C", x = -0.075, y = 1.00)

  # Panel D: Within-family permutation negative control
  wf <- sf_sanitize(sf_read_tsv("results/ml_final/negative_control_family_stratified_permutation.tsv"))
  wf$task_label <- sf_short_task(wf$task)
  wf$role_label <- paste(wf$task_label, ifelse(wf$selected_role == "best_performance", "best", "penalized-\nlinear"), sep = "\n")
  wf$role_label <- factor(wf$role_label, levels = wf$role_label[order(wf$AUROC_median)])
  wf$display_value <- sprintf("%.3f", wf$AUROC_median)
  p3d <- ggplot2::ggplot(wf, ggplot2::aes(x = role_label, y = AUROC_median, fill = task_label)) +
    ggplot2::geom_hline(yintercept = 0.5, linetype = 2, linewidth = .22, colour = sf_cols$muted) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = AUROC_q025, ymax = AUROC_q975), linewidth = .54, colour = sf_cols$ink) +
    ggplot2::geom_point(shape = 21, size = 3.0, colour = sf_cols$ink, stroke = .24) +
    ggplot2::geom_text(ggplot2::aes(label = display_value), vjust = -1.0, size = 2.05, colour = sf_cols$ink) +
    ggplot2::scale_fill_manual(values = c("Primary" = sf_cols$failure_light, "Expanded" = sf_cols$expanded_light), guide = "none") +
    ggplot2::coord_cartesian(ylim = c(0.495, 0.62), clip = "off") +
    ggplot2::labs(x = NULL, y = "AUROC median") +
    sf_theme(6.8) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 0, hjust = .5, lineheight = .80, size = 5.2),
      panel.border = ggplot2::element_rect(fill = NA, colour = sf_cols$border, linewidth = .34),
      plot.tag = ggplot2::element_text(face = "bold", size = 9.6, colour = sf_cols$ink, hjust = 0, vjust = 1),
      plot.margin = ggplot2::margin(6, 5.5, 22, 5.5)
    ) +
    sf_panel_tag("D", x = 0.00, y = 1.00)

  sf_write_data(h2h, "Figure2_scoreboard.tsv")
  sf_write_data(delta, "Figure2_delta.tsv")
  sf_write_data(wf, "Figure2_within_family_negative_control.tsv")
  fig <- patchwork::wrap_plots(
    A = p3a,
    B = p3rank,
    C = p3c,
    D = p3d,
    design = "
      AAA
      BCD
    ",
    heights = c(0.95, 1.32),
    widths = c(1.28, .82, .62),
    guides = "keep"
  ) +
    sf_annotation()
  sf_save(fig, "figures_submission/main/Figure2_locked_external_benchmark", 12.6, 9.4)
}
