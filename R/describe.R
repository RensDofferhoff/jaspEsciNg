# ESCI: Describe (`jasp_describe`, input_mode = "single", requiresData = true)

step_esci_describe <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, outcome_var, conf_level) {
  prep <- .prepare_safe_df(view, num_cols = outcome_var, include_row_id = TRUE)
  safe_ov <- unname(prep$alias_map$to_safe[[outcome_var]])
  vals <- prep$df[[safe_ov]]
  rids <- prep$df[["__row_id"]]

  if (sum(is.finite(vals)) < 3L) {
    jaspNg::jasp_validation_error(
      "At least 3 valid numeric observations are required for ESCI Describe.",
      option = "outcome_variable"
    )
  }

  est <- .call_esci(
    esci::estimate_magnitude,
    list(
      data             = prep$df[, safe_ov, drop = FALSE],
      outcome_variable = safe_ov,
      conf_level       = conf_level,
      save_raw_data    = FALSE
    ),
    context = "ESCI Describe"
  )

  ov <- est$overview
  ov$moe <- (ov$mean_UL - ov$mean_LL) / 2

  list(
    overview  = ov,
    values    = as.numeric(vals),
    row_ids   = as.integer(rids),
    alias_map = prep$alias_map,
    props_msg = if (!is.null(est$overview_properties)) est$overview_properties$message_html else NULL
  )
}

#' ESCI: Describe analysis (`jasp_describe`).
#' @export
jasp_describe <- jaspNg::jasp_analysis(
  "jasp_describe",
  options    = DescribeOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  ov_col <- opts$outcome_variable
  if (!.has_req_cols(data, ov_col)) return(report)

  fit <- step_esci_describe(data$select(ov_col), ov_col, opts$conf_level)
  ov_df <- .decode_df_aliases(fit$overview, fit$alias_map, data)
  var_label <- .col_display(data, ov_col)
  ci_ot <- .ci_overtitle(opts$conf_level)
  show_details <- isTRUE(opts$show_details)

  cols <- .col_list(
    jaspNg::jasp_col("outcome_variable_name", "Outcome variable", "string", combine_above = TRUE),
    jaspNg::jasp_col("mean", "M", "number"),
    if (show_details) list(
      jaspNg::jasp_col("mean_LL", "LL", "number", overtitle = ci_ot),
      jaspNg::jasp_col("mean_UL", "UL", "number", overtitle = ci_ot),
      jaspNg::jasp_col("moe", "MoE", "number"),
      jaspNg::jasp_col("mean_SE", "SE_Mean", "number")
    ),
    jaspNg::jasp_col("median", "Mdn", "number"),
    if (show_details) list(
      jaspNg::jasp_col("median_LL", "LL", "number", overtitle = ci_ot),
      jaspNg::jasp_col("median_UL", "UL", "number", overtitle = ci_ot)
    ),
    jaspNg::jasp_col("sd", "s", "number"),
    jaspNg::jasp_col("min", "Minimum", "number"),
    jaspNg::jasp_col("max", "Maximum", "number"),
    jaspNg::jasp_col("q1", "25th", "number", overtitle = "Percentile"),
    jaspNg::jasp_col("q3", "75th", "number", overtitle = "Percentile"),
    jaspNg::jasp_col("n", "N", "int"),
    jaspNg::jasp_col("missing", "Missing", "int"),
    if (show_details) jaspNg::jasp_col("df", "df", "int")
  )

  .emit_df_table(report, "overviewTable", "Overview", cols, ov_df, footnotes = fit$props_msg)

  m_ci <- if (all(c("mean_LL", "mean_UL") %in% names(ov_df))) c(ov_df$mean_LL[1L], ov_df$mean_UL[1L]) else NULL
  mdn_ci <- if (all(c("median_LL", "median_UL") %in% names(ov_df))) c(ov_df$median_LL[1L], ov_df$median_UL[1L]) else NULL
  hist_res <- .plot_describe_histogram(fit$values, var_label, opts, mean_ci = m_ci, median_ci = mdn_ci)
  if (!is.null(hist_res)) {
    report$plot("histogram", "Histogram", hist_res$spec)
    dot_spec <- .plot_describe_dotplot(fit$values, fit$row_ids, var_label, hist_res$x_dom, opts)
    if (!is.null(dot_spec)) report$plot("dotplot", "Dotplot", dot_spec)
  }

  report
}
