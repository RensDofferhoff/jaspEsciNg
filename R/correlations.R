# ESCI Correlations (2 analyses):
#   - jasp_estimate_r         (hybrid input_mode = "multi")
#   - jasp_estimate_rdiff_two (hybrid input_mode = "multi")

.run_esci_test_corr <- function(fn, est, opts, context) {
  ru <- as.numeric(opts$null_boundary)
  nv <- as.numeric(opts$null_value)
  tr <- .call_esci(fn, list(estimate = est, rope = c(nv - ru, nv + ru), output_html = FALSE), context = context)
  .format_he_table_df(if (ru > 0) tr$interval_null else tr$point_null)
}

.emit_es_r_table <- function(report, df, opts, from_raw = TRUE, has_group = FALSE,
                             grp_title = "Grouping variable", difference = FALSE) {
  ci_ot <- .ci_overtitle(opts$conf_level)
  eff_title <- if (!has_group) "Effect" else if (difference) grp_title else paste0(grp_title, " Effect")
  cols <- .col_list(
    jaspNg::jasp_col("x_variable_name", "X variable", "string", combine_above = TRUE),
    jaspNg::jasp_col("y_variable_name", "Y variable", "string", combine_above = TRUE),
    jaspNg::jasp_col("effect", eff_title, "string"),
    jaspNg::jasp_col("effect_size", "r", "number"),
    jaspNg::jasp_col("LL", "LL", "number", overtitle = ci_ot),
    jaspNg::jasp_col("UL", "UL", "number", overtitle = ci_ot),
    if (from_raw && !has_group && "syx" %in% names(df)) jaspNg::jasp_col("syx", "s_Y.X", "number"),
    if (isTRUE(opts$show_details)) jaspNg::jasp_col("SE", "SE_r", "number"),
    jaspNg::jasp_col("n", "n_pairs", "int"),
    jaspNg::jasp_col("df", "df", "int")
  )
  .emit_df_table(report, "es_r", if (!has_group) "Linear Correlation" else "Correlation Between Measures", cols, df)
}

.emit_regression_table <- function(report, df, opts) {
  ci_ot <- .ci_overtitle(opts$conf_level)
  cols <- list(
    jaspNg::jasp_col("component", "Component", "string", combine_above = TRUE),
    jaspNg::jasp_col("values", "Value", "number"),
    jaspNg::jasp_col("LL", "LL", "number", overtitle = ci_ot),
    jaspNg::jasp_col("UL", "UL", "number", overtitle = ci_ot)
  )
  .emit_df_table(report, "regression", "Regression", cols, df)
}

.emit_es_r_difference_table <- function(report, df, opts, grp_title = "Grouping variable") {
  ci_ot <- .ci_overtitle(opts$conf_level)
  cols <- list(
    jaspNg::jasp_col("x_variable_name", "X-variable", "string", combine_above = TRUE),
    jaspNg::jasp_col("y_variable_name", "Y-variable", "string", combine_above = TRUE),
    jaspNg::jasp_col("effect", paste0(grp_title, " Effect"), "string"),
    jaspNg::jasp_col("effect_size", "r", "number"),
    jaspNg::jasp_col("LL", "LL", "number", overtitle = ci_ot),
    jaspNg::jasp_col("UL", "UL", "number", overtitle = ci_ot),
    jaspNg::jasp_col("n", "n_pairs", "int"),
    jaspNg::jasp_col("df", "df", "int")
  )
  .emit_df_table(report, "es_r_difference", "Difference in Correlation", cols, df)
}

# ==============================================================================
# 1. jasp_estimate_r
# ==============================================================================

step_estimate_r_raw <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, x_col, y_col, conf_level) {
  prep <- .prepare_safe_df(view, num_cols = c(x_col, y_col), include_row_id = TRUE)
  sx <- unname(prep$alias_map$to_safe[[x_col]])
  sy <- unname(prep$alias_map$to_safe[[y_col]])
  xv <- prep$df[[sx]]; yv <- prep$df[[sy]]
  if (sum(is.finite(xv) & is.finite(yv)) < 3L) {
    jaspNg::jasp_validation_error("At least 3 complete numeric (X, Y) pairs are required.")
  }

  est <- .call_esci(
    esci::estimate_r,
    list(data = prep$df[, c(sx, sy), drop = FALSE], x = sx, y = sy, conf_level = conf_level, save_raw_data = FALSE),
    context = "ESCI Correlation"
  )
  if (!is.null(est$properties$lm)) est$es_r$syx <- summary(est$properties$lm)$sigma
  est$overview$moe <- (est$overview$mean_UL - est$overview$mean_LL) / 2

  list(
    estimate  = .strip_esci_for_cas(est),
    x_vals    = as.numeric(xv),
    y_vals    = as.numeric(yv),
    row_ids   = as.integer(prep$df[["__row_id"]]),
    alias_map = prep$alias_map
  )
}

step_estimate_r_summary <- jaspNg::jasp_step(cache = "auto") %jasp% function(r_val, n_val, x_name, y_name, conf_level) {
  est <- .call_esci(
    esci::estimate_r,
    list(r = r_val, n = n_val, x_variable_name = x_name, y_variable_name = y_name, conf_level = conf_level),
    context = "ESCI Correlation (summary)"
  )
  list(estimate = .strip_esci_for_cas(est))
}

#' ESCI Correlations: Single Group (`jasp_estimate_r`).
#' @export
jasp_estimate_r <- jaspNg::jasp_analysis(
  "jasp_estimate_r",
  options    = EstimateROptions,
  input_mode = "multi"
) %jasp% function(datasets, opts) {
  report <- jaspNg::jasp_report()
  data <- jaspNg::jasp_resolve_dataset(datasets)
  from_raw <- identical(opts$switch, "from_raw")
  evaluate_h <- isTRUE(opts$evaluate_hypotheses)

  if (from_raw) {
    xc <- opts$x; yc <- opts$y
    if (!.has_req_cols(data, xc, yc)) return(report)
    fit <- step_estimate_r_raw(data$select(c(xc, yc)), xc, yc, opts$conf_level)
    est <- fit$estimate; am <- fit$alias_map
    ov_df  <- .decode_df_aliases(est$overview, am, data)
    r_df   <- .decode_df_aliases(est$es_r, am, data)
    reg_df <- .decode_df_aliases(est$regression, am, data)

    .emit_means_overview_table(report, ov_df, opts, from_raw = TRUE, levels_n = 1L, effect_size = "r", assume_equal_variance = TRUE)
    .emit_es_r_table(report, r_df, opts, from_raw = TRUE, has_group = FALSE, difference = TRUE)
    if (isTRUE(opts$do_regression) && !is.null(reg_df)) .emit_regression_table(report, reg_df, opts)
    if (evaluate_h) {
      he_df <- .decode_df_aliases(.run_esci_test_corr(esci::test_correlation, est, opts, "ESCI Correlation hypothesis evaluation"), am, data)
      .emit_he_table(report, he_df, opts, kind = "r", show_outcome_variable = TRUE)
    }

    do_reg <- isTRUE(opts$do_regression)
    sp_spec <- .plot_esci_scatterplot(
      fit$x_vals, fit$y_vals, fit$row_ids,
      x_label = .col_display(data, xc), y_label = .col_display(data, yc), opts = opts,
      show_line      = do_reg && isTRUE(opts$show_line),
      show_line_ci   = do_reg && isTRUE(opts$show_line_CI),
      show_pi        = do_reg && isTRUE(opts$show_PI),
      show_residuals = do_reg && isTRUE(opts$show_residuals),
      predict_from_x = if (do_reg) opts$predict_from_x else NULL,
      r_value        = r_df$effect_size[1L]
    )
    if (!is.null(sp_spec)) report$plot("scatterPlot", "Scatterplot", sp_spec)
  } else {
    .emit_summary_dirty_callout(report, opts$summary_dirty)
    if (is.null(opts$r) || is.null(opts$n) || !is.finite(opts$r) || opts$r <= -1 || opts$r >= 1 || opts$n <= 2L) {
      return(report)
    }
    est <- step_estimate_r_summary(
      opts$r, as.integer(opts$n),
      .text_fix(opts$x_variable_name, "X variable"),
      .text_fix(opts$y_variable_name, "Y variable"),
      opts$conf_level
    )$estimate
    r_df <- est$es_r

    .emit_es_r_table(report, r_df, opts, from_raw = FALSE, has_group = FALSE, difference = TRUE)
    if (evaluate_h) {
      he_df <- .run_esci_test_corr(esci::test_correlation, est, opts, "ESCI Correlation hypothesis evaluation")
      .emit_he_table(report, he_df, opts, kind = "r", show_outcome_variable = TRUE)
    }
  }

  r1 <- r_df[1L, , drop = FALSE]
  summaries <- list(list(label = as.character(r1$effect), est = r1$effect_size, ll = r1$LL, ul = r1$UL, se = NULL, df = NULL))
  he_b <- .resolve_he_bounds(opts)
  est_spec <- .plot_single_estimation(
    summaries, opts, raw_points = NULL, y_title = "Correlation (r)",
    y_domain = c(-1, 1), rope = he_b$rope, null_value = he_b$null_value, error_layout_override = "none"
  )
  if (!is.null(est_spec)) report$plot("mdiffPlot", "Estimation Figure", est_spec)

  report
}

# ==============================================================================
# 2. jasp_estimate_rdiff_two
# ==============================================================================

step_estimate_rdiff_two_raw <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, x_col, y_col, grp_col, conf_level) {
  prep <- .prepare_safe_df(view, num_cols = c(x_col, y_col), fac_cols = grp_col, include_row_id = TRUE)
  sx <- unname(prep$alias_map$to_safe[[x_col]])
  sy <- unname(prep$alias_map$to_safe[[y_col]])
  sg <- unname(prep$alias_map$to_safe[[grp_col]])
  lvls <- prep$fac_levels[[grp_col]]
  if (length(lvls) < 2L) {
    jaspNg::jasp_validation_error("Grouping variable must have at least 2 levels.", option = "grouping_variable", variable = grp_col)
  }

  est <- .call_esci(
    esci::estimate_rdiff_two,
    list(data = prep$df[, c(sx, sy, sg), drop = FALSE], x = sx, y = sy, grouping_variable = sg, conf_level = conf_level, save_raw_data = FALSE),
    context = "ESCI Two-Group Correlation"
  )
  est$overview$moe <- (est$overview$mean_UL - est$overview$mean_LL) / 2
  list(
    estimate  = .strip_esci_for_cas(est),
    levels    = lvls,
    x_vals    = as.numeric(prep$df[[sx]]),
    y_vals    = as.numeric(prep$df[[sy]]),
    g_vals    = as.character(prep$df[[sg]]),
    row_ids   = as.integer(prep$df[["__row_id"]]),
    alias_map = prep$alias_map
  )
}

step_estimate_rdiff_two_summary <- jaspNg::jasp_step(cache = "auto") %jasp% function(ref_r, ref_n, comp_r, comp_n,
                                                                                     x_name, y_name, grp_name,
                                                                                     ref_lbl, comp_lbl, conf_level) {
  est <- .call_esci(
    esci::estimate_rdiff_two,
    list(
      reference_r = ref_r, reference_n = ref_n, comparison_r = comp_r, comparison_n = comp_n,
      x_variable_name = x_name, y_variable_name = y_name, grouping_variable_name = grp_name,
      grouping_variable_levels = c(ref_lbl, comp_lbl), conf_level = conf_level
    ),
    context = "ESCI Two-Group Correlation (summary)"
  )
  list(estimate = .strip_esci_for_cas(est))
}

#' ESCI Correlations: Two Groups (`jasp_estimate_rdiff_two`).
#' @export
jasp_estimate_rdiff_two <- jaspNg::jasp_analysis(
  "jasp_estimate_rdiff_two",
  options    = EstimateRdiffTwoOptions,
  input_mode = "multi"
) %jasp% function(datasets, opts) {
  report <- jaspNg::jasp_report()
  data <- jaspNg::jasp_resolve_dataset(datasets)
  from_raw <- identical(opts$switch, "from_raw")
  evaluate_h <- isTRUE(opts$evaluate_hypotheses)

  if (from_raw) {
    xc <- opts$x; yc <- opts$y; gc <- opts$grouping_variable
    if (!.has_req_cols(data, xc, yc, gc)) return(report)
    fit <- step_estimate_rdiff_two_raw(data$select(c(xc, yc, gc)), xc, yc, gc, opts$conf_level)
    est <- fit$estimate; am <- fit$alias_map
    g_disp <- .col_display(data, gc)
    ov_df  <- .decode_df_aliases(est$overview, am, data)
    r_df   <- .decode_df_aliases(est$es_r, am, data)
    rd_df  <- .decode_df_aliases(est$es_r_difference, am, data)

    .emit_means_overview_table(report, ov_df, opts, from_raw = TRUE, levels_n = length(fit$levels), grp_title = g_disp, effect_size = "r", assume_equal_variance = TRUE)
    .emit_es_r_table(report, r_df, opts, from_raw = TRUE, has_group = TRUE, grp_title = g_disp, difference = TRUE)
    .emit_es_r_difference_table(report, rd_df, opts, grp_title = g_disp)
    if (evaluate_h) {
      he_df <- .decode_df_aliases(.run_esci_test_corr(esci::test_rdiff, est, opts, "ESCI Two-Group Correlation hypothesis evaluation"), am, data)
      .emit_he_table(report, he_df, opts, kind = "r", show_outcome_variable = TRUE)
    }

    sp_spec <- .plot_esci_scatterplot(
      fit$x_vals, fit$y_vals, fit$row_ids,
      x_label = .col_display(data, xc), y_label = .col_display(data, yc), opts = opts,
      groups = fit$g_vals, group_order = fit$levels[1:min(2L, length(fit$levels))], group_title = g_disp,
      show_line = isTRUE(opts$show_line), show_line_ci = isTRUE(opts$show_line_CI), r_value = r_df$effect_size[1L]
    )
    if (!is.null(sp_spec)) report$plot("scatterPlot", "Scatterplot", sp_spec)
    grp_title_plot <- g_disp
  } else {
    .emit_summary_dirty_callout(report, opts$summary_dirty)
    if (is.null(opts$reference_r) || is.null(opts$comparison_r) ||
        is.null(opts$reference_n) || is.null(opts$comparison_n) ||
        opts$reference_r <= -1 || opts$reference_r >= 1 ||
        opts$comparison_r <= -1 || opts$comparison_r >= 1 ||
        opts$reference_n <= 2L || opts$comparison_n <= 2L) {
      return(report)
    }
    g_name <- .text_fix(opts$grouping_variable_name, "Grouping variable")
    est <- step_estimate_rdiff_two_summary(
      opts$reference_r, as.integer(opts$reference_n), opts$comparison_r, as.integer(opts$comparison_n),
      .text_fix(opts$x_variable_name, "X variable"), .text_fix(opts$y_variable_name, "Y variable"),
      g_name, .text_fix(opts$reference_level_name, "Reference level"),
      .text_fix(opts$comparison_level_name, "Comparison level"), opts$conf_level
    )$estimate
    rd_df <- est$es_r_difference

    .emit_es_r_table(report, est$es_r, opts, from_raw = FALSE, has_group = TRUE, grp_title = g_name, difference = TRUE)
    .emit_es_r_difference_table(report, rd_df, opts, grp_title = g_name)
    if (evaluate_h) {
      he_df <- .run_esci_test_corr(esci::test_rdiff, est, opts, "ESCI Two-Group Correlation hypothesis evaluation")
      .emit_he_table(report, he_df, opts, kind = "r", show_outcome_variable = TRUE)
    }
    grp_title_plot <- g_name
  }

  he_b <- .resolve_he_bounds(opts)
  est_spec <- .plot_estimation_diff(
    .groups_info_from_diff_df(rd_df),
    .diff_info_from_df(rd_df, opts, include_se = FALSE, include_df = FALSE),
    opts, raw_points = NULL,
    y_title = "Correlation (r)", x_title = grp_title_plot, diff_title = "r Difference",
    y_domain = c(-1, 1), rope = he_b$rope, null_value = he_b$null_value, error_layout_override = "none"
  )
  if (!is.null(est_spec)) report$plot("mdiffPlot", "Estimation Figure", est_spec)

  report
}
