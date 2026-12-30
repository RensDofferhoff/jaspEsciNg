# ESCI Proportions (3 analyses):
#   - jasp_estimate_pdiff_one    (hybrid input_mode = "multi")
#   - jasp_estimate_pdiff_two    (hybrid input_mode = "multi")
#   - jasp_estimate_pdiff_paired (hybrid input_mode = "multi")

.run_esci_test_pdiff <- function(est, null_boundary) {
  ru <- as.numeric(null_boundary %||% 0)
  res <- .call_esci(
    esci::test_pdiff,
    list(estimate = est, rope = c(-ru, ru), output_html = FALSE),
    context = "ESCI Proportion hypothesis evaluation"
  )
  tbl <- if (ru > 0) res$interval_null else res$point_null
  .format_he_table_df(tbl, is_pdiff = TRUE, is_2x2 = FALSE)
}

.emit_poverview_table <- function(report, df, opts, levels_n = 1L, grp_title = "Grouping variable") {
  ci_ot <- .ci_overtitle(opts$conf_level)
  cols <- list()
  if (levels_n > 1L) {
    cols <- c(cols, list(
      jaspNg::jasp_col("grouping_variable_name", "Grouping variable", "string", combine_above = TRUE),
      jaspNg::jasp_col("grouping_variable_level", grp_title, "string", combine_above = TRUE)
    ))
  }
  cols <- c(cols, list(
    jaspNg::jasp_col("outcome_variable_name", "Outcome variable", "string", combine_above = TRUE),
    jaspNg::jasp_col("outcome_variable_level", "Level", "string", combine_above = TRUE),
    jaspNg::jasp_col("cases", "Cases", "int"),
    jaspNg::jasp_col("n", if (levels_n > 1L) "n" else "N", "int"),
    jaspNg::jasp_col("P", "P", "number"),
    jaspNg::jasp_col("P_LL", "LL", "number", overtitle = ci_ot),
    jaspNg::jasp_col("P_UL", "UL", "number", overtitle = ci_ot)
  ))
  if (isTRUE(opts$show_details)) {
    cols <- c(cols, list(
      jaspNg::jasp_col("P_SE", "SE_Proportion", "number"),
      jaspNg::jasp_col("P_adjusted", "P_adjusted", "number")
    ))
  }
  .emit_df_table(report, "overviewTable", "Overview", cols, df)
}

.emit_es_proportion_table <- function(report, df, opts, table_id, table_title,
                                      effect_label = "P", grp_title = "Grouping variable",
                                      show_outcome_variable = TRUE) {
  ci_ot <- .ci_overtitle(opts$conf_level)
  is_phi <- identical(table_id, "es_phi")
  cols <- list()
  if (!is_phi && isTRUE(show_outcome_variable)) {
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("outcome_variable_name", "Outcome variable", "string", combine_above = TRUE)
  }
  eff_title <- if (nzchar(trimws(grp_title))) paste0(grp_title, " Effect") else "Effect"
  cols[[length(cols) + 1L]] <- jaspNg::jasp_col(if (!is_phi) "effect_plus" else "effect", eff_title, "string")
  cols[[length(cols) + 1L]] <- jaspNg::jasp_col("effect_size", effect_label, "number")
  cols[[length(cols) + 1L]] <- jaspNg::jasp_col("LL", "LL", "number", overtitle = ci_ot)
  cols[[length(cols) + 1L]] <- jaspNg::jasp_col("UL", "UL", "number", overtitle = ci_ot)
  if (isTRUE(opts$show_details) && table_id %in% c("es_proportion_difference", "es_phi")) {
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("SE", "SE", "number")
  }
  if (isTRUE(opts$show_details) && identical(table_id, "es_proportion_difference")) {
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("effect_size_adjusted", "P_adjusted", "number")
  }
  .emit_df_table(report, table_id, table_title, cols, df)
}

.emit_chi_square_table <- function(report, cs, ov_title, grp_title, chi_option) {
  if (is.null(cs) || is.null(cs$observed) || is.null(cs$expected)) return(invisible(NULL))
  obs <- cs$observed
  exp_m <- cs$expected
  rn <- rownames(obs) %||% paste0("Row ", seq_len(nrow(obs)))
  cn <- colnames(obs) %||% paste0("Col ", seq_len(ncol(obs)))

  show_obs <- chi_option %in% c("observed", "both")
  show_exp <- chi_option %in% c("expected", "both")

  col_keys <- vapply(seq_along(cn), function(j) paste0("col_", j), character(1L))
  cols <- list(jaspNg::jasp_col("outcome_variable_level", ov_title, "string"))
  for (j in seq_along(cn)) {
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col(col_keys[j], cn[j], "string", overtitle = grp_title)
  }
  cols[[length(cols) + 1L]] <- jaspNg::jasp_col("esci_Totals", "Total", "string")

  rows <- vector("list", nrow(obs) + 1L)
  for (i in seq_len(nrow(obs))) {
    rec <- list(outcome_variable_level = rn[i])
    for (j in seq_len(ncol(obs))) {
      o_s <- if (show_obs) format(obs[i, j], digits = 1, trim = TRUE) else ""
      e_s <- if (show_exp) sprintf("(%.2f)", exp_m[i, j]) else ""
      rec[[col_keys[j]]] <- trimws(paste(o_s, e_s))
    }
    rec$esci_Totals <- format(sum(obs[i, ]), trim = TRUE)
    rows[[i]] <- rec
  }
  tot_rec <- list(outcome_variable_level = "Total")
  csums <- colSums(obs)
  for (j in seq_along(cn)) tot_rec[[col_keys[j]]] <- format(csums[j], trim = TRUE)
  tot_rec$esci_Totals <- format(sum(obs), trim = TRUE)
  rows[[nrow(obs) + 1L]] <- tot_rec

  fn_txt <- sprintf(
    "\u03c7\u00b2(%s) = %s, p = %s. Continuity correction has not been applied.",
    format(cs$parameter, digits = 2, trim = TRUE),
    format(cs$statistic, digits = 2, trim = TRUE),
    .esci_pvalr(cs$p.value)
  )
  report$table(
    id        = "chi_square",
    title     = "Chi-Square Analysis",
    columns   = cols,
    rows      = rows,
    footnotes = jaspNg::jasp_make_footnotes(fn_txt, prefix = "chi_square")
  )
}

# ==============================================================================
# 1. jasp_estimate_pdiff_one
# ==============================================================================

step_pdiff_one_raw <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, ov, reference_p, conf_level, count_na) {
  prep <- .prepare_safe_df(view, fac_cols = ov, include_row_id = FALSE)
  s_ov <- unname(prep$alias_map$to_safe[[ov]])
  lvls <- prep$fac_levels[[ov]]
  if (length(lvls) < 2L) {
    jaspNg::jasp_validation_error("Outcome variable must have at least 2 levels.", option = "outcome_variable", variable = ov)
  }

  est <- .call_esci(
    esci::estimate_pdiff_one,
    list(
      data             = prep$df[, s_ov, drop = FALSE],
      outcome_variable = s_ov,
      reference_p      = reference_p,
      conf_level       = conf_level,
      count_NA         = count_na
    ),
    context = "ESCI Single Proportion"
  )
  list(estimate = .strip_esci_for_cas(est), alias_map = prep$alias_map)
}

step_pdiff_one_summary <- jaspNg::jasp_step(cache = "auto") %jasp% function(cases_v, n_v, reference_p,
                                                                           case_lbl, ov_name, conf_level, count_na) {
  est <- .call_esci(
    esci::estimate_pdiff_one,
    list(
      comparison_cases      = cases_v,
      comparison_n          = n_v,
      reference_p           = reference_p,
      case_label            = case_lbl,
      outcome_variable_name = ov_name,
      conf_level            = conf_level,
      count_NA              = count_na
    ),
    context = "ESCI Single Proportion (summary)"
  )
  list(estimate = .strip_esci_for_cas(est))
}

#' ESCI Proportions: Single Group (`jasp_estimate_pdiff_one`).
#' @export
jasp_estimate_pdiff_one <- jaspNg::jasp_analysis(
  "jasp_estimate_pdiff_one",
  options    = PdiffOneOptions,
  input_mode = "multi"
) %jasp% function(datasets, opts) {
  report <- jaspNg::jasp_report()
  data <- .extract_primary_dataset(datasets)
  from_raw <- identical(opts$switch, "from_raw")
  evaluate_h <- isTRUE(opts$evaluate_hypotheses)
  null_val <- if (evaluate_h) as.numeric(opts$null_value) else 0.0

  if (from_raw) {
    ovs <- opts$outcome_variable
    if (length(ovs) == 0L || !.has_cols(data, ovs)) return(report)

    fits <- lapply(ovs, function(ov) {
      step_pdiff_one_raw(data$select(ov), ov, null_val, opts$conf_level, isTRUE(opts$count_NA))
    })
    ov_all <- .rbind_dfs(lapply(fits, function(f) .decode_df_aliases(f$estimate$overview, f$alias_map, data)))
    .emit_poverview_table(report, ov_all, opts, levels_n = 1L)

    if (evaluate_h) {
      he_all <- .rbind_dfs(lapply(fits, function(f) {
        .decode_df_aliases(.run_esci_test_pdiff(f$estimate, opts$null_boundary), f$alias_map, data)
      }))
      .emit_he_table(report, he_all, opts, kind = "pdiff", show_outcome_variable = TRUE)
    }

    for (i in seq_along(ovs)) {
      f <- fits[[i]]
      ov_disp <- .col_display(data, ovs[i])
      ov_i <- .decode_df_aliases(f$estimate$overview, f$alias_map, data)
      r1 <- ov_i[1L, , drop = FALSE]
      summaries <- list(list(
        label = sprintf("P(%s)", as.character(r1$outcome_variable_level)),
        est = r1$P, ll = r1$P_LL, ul = r1$P_UL, se = NULL, df = NULL
      ))
      nv <- if (evaluate_h) null_val else NULL
      rope_v <- if (evaluate_h && opts$null_boundary > 0) c(null_val - opts$null_boundary, null_val + opts$null_boundary) else NULL
      spec <- .plot_single_estimation(
        summaries, opts, raw_points = NULL, y_title = paste0("Proportion (", ov_disp, ")"),
        y_domain = c(0, 1), rope = rope_v, null_value = nv,
        plot_possible_n = if (isTRUE(opts$plot_possible)) as.integer(r1$n) else NULL,
        error_layout_override = "none"
      )
      if (!is.null(spec)) {
        pid <- jaspNg::jasp_slug_id(paste0("pdiff_one_plot_", i, "_", ov_disp))
        ptitle <- if (length(ovs) == 1L) "Estimation Figure" else paste0("Estimation Figure - ", ov_disp)
        report$plot(pid, ptitle, spec)
      }
    }
  } else {
    .emit_summary_dirty_callout(report, opts$summary_dirty)
    if (is.null(opts$cases) || is.null(opts$not_cases) ||
        opts$cases < 0L || opts$not_cases < 0L || (opts$cases + opts$not_cases) <= 0L) {
      return(report)
    }
    ov_name <- .text_fix(opts$outcome_variable_name, "Outcome variable")
    case_lbl <- .text_fix(opts$case_label, "Affected")
    tot_n <- as.integer(opts$cases + opts$not_cases)
    fit <- step_pdiff_one_summary(as.integer(opts$cases), tot_n, null_val, case_lbl, ov_name, opts$conf_level, isTRUE(opts$count_NA))
    est <- fit$estimate

    .emit_poverview_table(report, est$overview, opts, levels_n = 1L)
    if (evaluate_h) {
      he_df <- .run_esci_test_pdiff(est, opts$null_boundary)
      .emit_he_table(report, he_df, opts, kind = "pdiff", show_outcome_variable = TRUE)
    }

    r1 <- est$overview[1L, , drop = FALSE]
    summaries <- list(list(label = sprintf("P(%s)", as.character(r1$outcome_variable_level)), est = r1$P, ll = r1$P_LL, ul = r1$P_UL, se = NULL, df = NULL))
    nv <- if (evaluate_h) null_val else NULL
    rope_v <- if (evaluate_h && opts$null_boundary > 0) c(null_val - opts$null_boundary, null_val + opts$null_boundary) else NULL
    spec <- .plot_single_estimation(
      summaries, opts, raw_points = NULL, y_title = paste0("Proportion (", ov_name, ")"),
      y_domain = c(0, 1), rope = rope_v, null_value = nv,
      plot_possible_n = if (isTRUE(opts$plot_possible)) tot_n else NULL,
      error_layout_override = "none"
    )
    if (!is.null(spec)) report$plot("mdiffPlot", "Estimation Figure", spec)
  }

  report
}

# ==============================================================================
# 2. jasp_estimate_pdiff_two
# ==============================================================================

step_pdiff_two_raw <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, ov, grp, conf_level, count_na) {
  prep <- .prepare_safe_df(view, fac_cols = c(ov, grp), include_row_id = FALSE)
  s_ov <- unname(prep$alias_map$to_safe[[ov]])
  s_g <- unname(prep$alias_map$to_safe[[grp]])

  if (length(prep$fac_levels[[grp]]) < 2L) {
    jaspNg::jasp_validation_error("Grouping variable must have at least 2 levels.", option = "grouping_variable", variable = grp)
  }
  if (length(prep$fac_levels[[ov]]) < 2L) {
    jaspNg::jasp_validation_error("Outcome variable must have at least 2 levels.", option = "outcome_variable", variable = ov)
  }

  est <- .call_esci(
    esci::estimate_pdiff_two,
    list(
      data              = prep$df[, c(s_ov, s_g), drop = FALSE],
      outcome_variable  = s_ov,
      grouping_variable = s_g,
      conf_level        = conf_level,
      count_NA          = count_na
    ),
    context = "ESCI Two-Group Proportions"
  )
  list(estimate = .strip_esci_for_cas(est), grp_levels = prep$fac_levels[[grp]], alias_map = prep$alias_map)
}

step_pdiff_two_summary <- jaspNg::jasp_step(cache = "auto") %jasp% function(ref_c, ref_n, comp_c, comp_n,
                                                                           ov_name, grp_name, g_lvls,
                                                                           case_lbl, not_case_lbl, conf_level) {
  est <- .call_esci(
    esci::estimate_pdiff_two,
    list(
      reference_cases          = ref_c,
      reference_n              = ref_n,
      comparison_cases         = comp_c,
      comparison_n             = comp_n,
      outcome_variable_name    = ov_name,
      grouping_variable_name   = grp_name,
      grouping_variable_levels = g_lvls,
      case_label               = case_lbl,
      not_case_label           = not_case_lbl,
      conf_level               = conf_level
    ),
    context = "ESCI Two-Group Proportions (summary)"
  )
  list(estimate = .strip_esci_for_cas(est))
}

#' ESCI Proportions: Two Groups (`jasp_estimate_pdiff_two`).
#' @export
jasp_estimate_pdiff_two <- jaspNg::jasp_analysis(
  "jasp_estimate_pdiff_two",
  options    = PdiffTwoOptions,
  input_mode = "multi"
) %jasp% function(datasets, opts) {
  report <- jaspNg::jasp_report()
  data <- .extract_primary_dataset(datasets)
  from_raw <- identical(opts$switch, "from_raw")
  evaluate_h <- isTRUE(opts$evaluate_hypotheses)

  if (from_raw) {
    ovs <- opts$outcome_variable; grp <- opts$grouping_variable
    if (length(ovs) == 0L || is.null(grp) || !nzchar(grp) || !.has_cols(data, c(ovs, grp))) {
      return(report)
    }
    grp_disp <- .col_display(data, grp)

    fits <- lapply(ovs, function(ov) {
      step_pdiff_two_raw(data$select(c(ov, grp)), ov, grp, opts$conf_level, isTRUE(opts$count_NA))
    })

    ov_all <- .rbind_dfs(lapply(fits, function(f) .decode_df_aliases(f$estimate$overview, f$alias_map, data)))
    pdiff_all <- .rbind_dfs(lapply(fits, function(f) {
      d <- .decode_df_aliases(f$estimate$es_proportion_difference, f$alias_map, data)
      d$effect_plus <- .format_peffect_label(d$case_label, d$effect)
      d
    }))
    or_all <- .rbind_dfs(lapply(fits, function(f) {
      if (is.null(f$estimate$es_odds_ratio)) return(NULL)
      d <- .decode_df_aliases(f$estimate$es_odds_ratio, f$alias_map, data)
      d$effect_plus <- .format_peffect_label(d$case_label, d$effect)
      d
    }))
    phi_all <- .rbind_dfs(lapply(fits, function(f) {
      if (is.null(f$estimate$es_phi)) return(NULL)
      .decode_df_aliases(f$estimate$es_phi, f$alias_map, data)
    }))

    if (isTRUE(opts$show_phi) && is.null(phi_all)) {
      cs0 <- fits[[1L]]$estimate$properties$chi_square
      d1 <- if (!is.null(cs0$observed)) nrow(cs0$observed) else NA_integer_
      d2 <- if (!is.null(cs0$observed)) ncol(cs0$observed) else NA_integer_
      report$callout(
        "phi_error",
        sprintf("Correlation (\u03c6) table not shown because analysis did not produce a 2x2 contingency table (%s x %s).", d1, d2),
        level = "info",
        title = "Correlation cannot be computed"
      )
    }

    .emit_poverview_table(report, ov_all, opts, levels_n = length(fits[[1L]]$grp_levels), grp_title = grp_disp)
    .emit_es_proportion_table(report, pdiff_all, opts, "es_proportion_difference", "Proportion Difference", "P", grp_disp)
    if (isTRUE(opts$show_ratio) && !is.null(or_all)) {
      .emit_es_proportion_table(report, or_all, opts, "es_odds_ratio", "Odds Ratio", "OR", grp_disp)
    }
    if (isTRUE(opts$show_phi) && !is.null(phi_all)) {
      .emit_es_proportion_table(report, phi_all, opts, "es_phi", "Correlation", "\u03c6", grp_disp)
    }
    if (isTRUE(opts$show_chi_square) && !is.null(fits[[1L]]$estimate$properties$chi_square)) {
      .emit_chi_square_table(
        report, fits[[1L]]$estimate$properties$chi_square,
        ov_title = .col_display(data, ovs[1L]), grp_title = grp_disp,
        chi_option = opts$chi_table_option
      )
    }
    if (evaluate_h) {
      he_all <- .rbind_dfs(lapply(fits, function(f) {
        .decode_df_aliases(.run_esci_test_pdiff(f$estimate, opts$null_boundary), f$alias_map, data)
      }))
      .emit_he_table(report, he_all, opts, kind = "pdiff", show_outcome_variable = TRUE)
    }

    for (i in seq_along(ovs)) {
      f <- fits[[i]]
      ov_disp <- .col_display(data, ovs[i])
      pd_i <- .decode_df_aliases(f$estimate$es_proportion_difference, f$alias_map, data)
      ref_row <- pd_i[pd_i$type == "Reference", , drop = FALSE][1L, , drop = FALSE]
      comp_row <- pd_i[pd_i$type == "Comparison", , drop = FALSE][1L, , drop = FALSE]
      diff_row <- pd_i[pd_i$type == "Difference", , drop = FALSE][1L, , drop = FALSE]
      groups_info <- list(
        list(label = as.character(ref_row$effect), est = ref_row$effect_size, ll = ref_row$LL, ul = ref_row$UL, se = NULL, df = NULL),
        list(label = as.character(comp_row$effect), est = comp_row$effect_size, ll = comp_row$LL, ul = comp_row$UL, se = NULL, df = NULL)
      )
      diff_info <- list(
        label    = if (isTRUE(opts$simple_contrast_labels)) "Difference" else as.character(diff_row$effect),
        est      = diff_row$effect_size, ll = diff_row$LL, ul = diff_row$UL,
        se       = NULL, df = NULL, ref_est = ref_row$effect_size, comp_est = comp_row$effect_size
      )
      nv <- if (evaluate_h) as.numeric(opts$null_value) else NULL
      rope_v <- if (evaluate_h && opts$null_boundary > 0) c(nv - opts$null_boundary, nv + opts$null_boundary) else NULL
      spec <- .plot_estimation_diff(
        groups_info, diff_info, opts, raw_points = NULL,
        y_title = paste0("Proportion (", ov_disp, ")"), x_title = grp_disp,
        diff_title = "Proportion Difference", y_domain = c(0, 1),
        rope = rope_v, null_value = nv, error_layout_override = "none"
      )
      if (!is.null(spec)) {
        pid <- jaspNg::jasp_slug_id(paste0("pdiff_two_plot_", i, "_", ov_disp))
        ptitle <- if (length(ovs) == 1L) "Estimation Figure" else paste0("Estimation Figure - ", ov_disp)
        report$plot(pid, ptitle, spec)
      }
    }
  } else {
    .emit_summary_dirty_callout(report, opts$summary_dirty)
    ref_n <- as.integer(opts$reference_cases + opts$reference_not_cases)
    comp_n <- as.integer(opts$comparison_cases + opts$comparison_not_cases)
    if (ref_n <= 0L || comp_n <= 0L) return(report)

    ov_name <- .text_fix(opts$outcome_variable_name, "Outcome variable")
    grp_name <- .text_fix(opts$grouping_variable_name, "Grouping variable")
    g_lvls <- c(
      .text_fix(opts$grouping_variable_level1, "Control"),
      .text_fix(opts$grouping_variable_level2, "Treated")
    )
    case_lbl <- .text_fix(opts$case_label, "Sick")
    not_case_lbl <- .text_fix(opts$not_case_label, "Well")

    fit <- step_pdiff_two_summary(
      as.integer(opts$reference_cases), ref_n,
      as.integer(opts$comparison_cases), comp_n,
      ov_name, grp_name, g_lvls, case_lbl, not_case_lbl, opts$conf_level
    )
    est <- fit$estimate
    pd <- est$es_proportion_difference
    pd$effect_plus <- .format_peffect_label(pd$case_label, pd$effect)

    .emit_poverview_table(report, est$overview, opts, levels_n = 2L, grp_title = grp_name)
    .emit_es_proportion_table(report, pd, opts, "es_proportion_difference", "Proportion Difference", "P", grp_name)
    if (isTRUE(opts$show_ratio) && !is.null(est$es_odds_ratio)) {
      or_df <- est$es_odds_ratio
      or_df$effect_plus <- .format_peffect_label(or_df$case_label, or_df$effect)
      .emit_es_proportion_table(report, or_df, opts, "es_odds_ratio", "Odds Ratio", "OR", grp_name)
    }
    if (isTRUE(opts$show_phi) && !is.null(est$es_phi)) {
      .emit_es_proportion_table(report, est$es_phi, opts, "es_phi", "Correlation", "\u03c6", grp_name)
    }
    if (isTRUE(opts$show_chi_square) && !is.null(est$properties$chi_square)) {
      .emit_chi_square_table(report, est$properties$chi_square, ov_name, grp_name, opts$chi_table_option)
    }
    if (evaluate_h) {
      he_df <- .run_esci_test_pdiff(est, opts$null_boundary)
      .emit_he_table(report, he_df, opts, kind = "pdiff", show_outcome_variable = TRUE)
    }

    ref_row <- pd[pd$type == "Reference", , drop = FALSE][1L, , drop = FALSE]
    comp_row <- pd[pd$type == "Comparison", , drop = FALSE][1L, , drop = FALSE]
    diff_row <- pd[pd$type == "Difference", , drop = FALSE][1L, , drop = FALSE]
    groups_info <- list(
      list(label = as.character(ref_row$effect), est = ref_row$effect_size, ll = ref_row$LL, ul = ref_row$UL, se = NULL, df = NULL),
      list(label = as.character(comp_row$effect), est = comp_row$effect_size, ll = comp_row$LL, ul = comp_row$UL, se = NULL, df = NULL)
    )
    diff_info <- list(
      label    = if (isTRUE(opts$simple_contrast_labels)) "Difference" else as.character(diff_row$effect),
      est      = diff_row$effect_size, ll = diff_row$LL, ul = diff_row$UL,
      se       = NULL, df = NULL, ref_est = ref_row$effect_size, comp_est = comp_row$effect_size
    )
    nv <- if (evaluate_h) as.numeric(opts$null_value) else NULL
    rope_v <- if (evaluate_h && opts$null_boundary > 0) c(nv - opts$null_boundary, nv + opts$null_boundary) else NULL
    spec <- .plot_estimation_diff(
      groups_info, diff_info, opts, raw_points = NULL,
      y_title = paste0("Proportion (", ov_name, ")"), x_title = grp_name,
      diff_title = "Proportion Difference", y_domain = c(0, 1),
      rope = rope_v, null_value = nv, error_layout_override = "none"
    )
    if (!is.null(spec)) report$plot("mdiffPlot", "Estimation Figure", spec)
  }

  report
}

# ==============================================================================
# 3. jasp_estimate_pdiff_paired
# ==============================================================================

step_pdiff_paired_raw <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, ref_col, comp_col, conf_level) {
  prep <- .prepare_safe_df(view, fac_cols = c(ref_col, comp_col), include_row_id = FALSE)
  s_ref <- unname(prep$alias_map$to_safe[[ref_col]])
  s_comp <- unname(prep$alias_map$to_safe[[comp_col]])
  rlevels <- prep$fac_levels[[ref_col]]
  clevels <- prep$fac_levels[[comp_col]]
  if (!identical(rlevels, clevels)) {
    return(list(
      level_mismatch = TRUE,
      rlevels        = rlevels,
      clevels        = clevels
    ))
  }

  est <- .call_esci(
    esci::estimate_pdiff_paired,
    list(
      data               = prep$df[, c(s_ref, s_comp), drop = FALSE],
      reference_measure  = s_ref,
      comparison_measure = s_comp,
      conf_level         = conf_level
    ),
    context = "ESCI Paired Proportions"
  )
  list(level_mismatch = FALSE, estimate = .strip_esci_for_cas(est), alias_map = prep$alias_map)
}

step_pdiff_paired_summary <- jaspNg::jasp_step(cache = "auto") %jasp% function(cc, ci, ncc, nci,
                                                                              ref_name, comp_name,
                                                                              case_lbl, not_case_lbl, conf_level) {
  est <- .call_esci(
    esci::estimate_pdiff_paired,
    list(
      cases_consistent        = cc,
      cases_inconsistent      = ci,
      not_cases_consistent    = ncc,
      not_cases_inconsistent  = nci,
      reference_measure_name  = ref_name,
      comparison_measure_name = comp_name,
      case_label              = case_lbl,
      not_case_label          = not_case_lbl,
      conf_level              = conf_level
    ),
    context = "ESCI Paired Proportions (summary)"
  )
  list(estimate = .strip_esci_for_cas(est))
}

#' ESCI Proportions: Paired (`jasp_estimate_pdiff_paired`).
#' @export
jasp_estimate_pdiff_paired <- jaspNg::jasp_analysis(
  "jasp_estimate_pdiff_paired",
  options    = PdiffPairedOptions,
  input_mode = "multi"
) %jasp% function(datasets, opts) {
  report <- jaspNg::jasp_report()
  data <- .extract_primary_dataset(datasets)
  from_raw <- identical(opts$switch, "from_raw")
  evaluate_h <- isTRUE(opts$evaluate_hypotheses)

  if (from_raw) {
    rc <- opts$reference_measure; cc <- opts$comparison_measure
    if (is.null(rc) || !nzchar(rc) || is.null(cc) || !nzchar(cc) || !.has_cols(data, c(rc, cc))) {
      return(report)
    }
    fit <- step_pdiff_paired_raw(data$select(c(rc, cc)), rc, cc, opts$conf_level)
    if (isTRUE(fit$level_mismatch)) {
      report$callout(
        "level_errors",
        sprintf(
          "For this analysis the Reference and Comparison measures must have the exact same levels. Instead, %s has %d (%s) and %s has %d (%s).",
          .col_display(data, cc), length(fit$clevels), paste(fit$clevels, collapse = "; "),
          .col_display(data, rc), length(fit$rlevels), paste(fit$rlevels, collapse = "; ")
        ),
        level = "warning",
        title = "Warning!"
      )
      return(report)
    }
    est <- fit$estimate; am <- fit$alias_map
    ov_df <- .decode_df_aliases(est$overview, am, data)
    pd_df <- .decode_df_aliases(est$es_proportion_difference, am, data)
    pd_df$effect_plus <- .format_peffect_label(pd_df$case_label, pd_df$effect)

    .emit_poverview_table(report, ov_df, opts, levels_n = 1L)
    .emit_es_proportion_table(report, pd_df, opts, "es_proportion_difference", "Proportion Difference", "P", "", show_outcome_variable = FALSE)
    if (evaluate_h) {
      he_df <- .decode_df_aliases(.run_esci_test_pdiff(est, opts$null_boundary), am, data)
      .emit_he_table(report, he_df, opts, kind = "pdiff", show_outcome_variable = FALSE)
    }
  } else {
    .emit_summary_dirty_callout(report, opts$summary_dirty)
    if ((opts$cases_consistent + opts$cases_inconsistent) <= 0L ||
        (opts$not_cases_consistent + opts$not_cases_inconsistent) <= 0L) {
      return(report)
    }
    ref_name <- .text_fix(opts$reference_measure_name, "Reference measure")
    comp_name <- .text_fix(opts$comparison_measure_name, "Comparison measure")
    case_lbl <- .text_fix(opts$case_label, "Sick")
    not_case_lbl <- .text_fix(opts$not_case_label, "Well")

    fit <- step_pdiff_paired_summary(
      as.integer(opts$cases_consistent), as.integer(opts$cases_inconsistent),
      as.integer(opts$not_cases_consistent), as.integer(opts$not_cases_inconsistent),
      ref_name, comp_name, case_lbl, not_case_lbl, opts$conf_level
    )
    est <- fit$estimate
    pd_df <- est$es_proportion_difference
    pd_df$effect_plus <- .format_peffect_label(pd_df$case_label, pd_df$effect)

    .emit_poverview_table(report, est$overview, opts, levels_n = 1L)
    .emit_es_proportion_table(report, pd_df, opts, "es_proportion_difference", "Proportion Difference", "P", "", show_outcome_variable = FALSE)
    if (evaluate_h) {
      he_df <- .run_esci_test_pdiff(est, opts$null_boundary)
      .emit_he_table(report, he_df, opts, kind = "pdiff", show_outcome_variable = FALSE)
    }
  }

  ref_row <- pd_df[pd_df$type == "Reference", , drop = FALSE][1L, , drop = FALSE]
  comp_row <- pd_df[pd_df$type == "Comparison", , drop = FALSE][1L, , drop = FALSE]
  diff_row <- pd_df[pd_df$type == "Difference", , drop = FALSE][1L, , drop = FALSE]
  groups_info <- list(
    list(label = as.character(ref_row$effect), est = ref_row$effect_size, ll = ref_row$LL, ul = ref_row$UL, se = NULL, df = NULL),
    list(label = as.character(comp_row$effect), est = comp_row$effect_size, ll = comp_row$LL, ul = comp_row$UL, se = NULL, df = NULL)
  )
  diff_info <- list(
    label    = if (isTRUE(opts$simple_contrast_labels)) "Difference" else as.character(diff_row$effect),
    est      = diff_row$effect_size, ll = diff_row$LL, ul = diff_row$UL,
    se       = NULL, df = NULL, ref_est = ref_row$effect_size, comp_est = comp_row$effect_size
  )
  nv <- if (evaluate_h) as.numeric(opts$null_value) else NULL
  rope_v <- if (evaluate_h && opts$null_boundary > 0) c(nv - opts$null_boundary, nv + opts$null_boundary) else NULL
  spec <- .plot_estimation_diff(
    groups_info, diff_info, opts, raw_points = NULL,
    y_title = "Proportion", x_title = "Measure",
    diff_title = "Proportion Difference", y_domain = c(0, 1),
    rope = rope_v, null_value = nv, error_layout_override = "none"
  )
  if (!is.null(spec)) report$plot("mdiffPlot", "Estimation Figure", spec)

  report
}
