# ESCI Means & Medians (5 analyses):
#   - jasp_estimate_mdiff_one          (hybrid input_mode = "multi")
#   - jasp_estimate_mdiff_two          (hybrid input_mode = "multi")
#   - jasp_estimate_mdiff_paired       (hybrid input_mode = "multi")
#   - jasp_estimate_mdiff_ind_contrast (strict input_mode = "single")
#   - jasp_estimate_mdiff_2x2          (hybrid input_mode = "multi")

# ── Shared test_mdiff helper ──────────────────────────────────────────────────

.run_esci_test_mdiff <- function(est, effect_size, null_boundary, rope_units = "raw") {
  es_arg <- if (effect_size %in% c("mean", "mean_difference")) "mean" else "median"
  ru <- as.numeric(null_boundary %||% 0)
  res <- .call_esci(
    esci::test_mdiff,
    list(
      estimate    = est,
      effect_size = es_arg,
      rope        = c(-ru, ru),
      rope_units  = rope_units %||% "raw",
      output_html = FALSE
    ),
    context = "ESCI hypothesis evaluation"
  )
  tbl <- if (ru > 0) res$interval_null else res$point_null
  .format_he_table_df(tbl, is_pdiff = FALSE, is_2x2 = FALSE)
}

.rbind_dfs <- function(lst) {
  valid <- lst[!vapply(lst, is.null, logical(1L))]
  if (length(valid) == 0L) return(NULL)
  do.call(rbind, valid)
}

# ==============================================================================
# 1. jasp_estimate_mdiff_one
# ==============================================================================

step_mdiff_one_raw <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, ov, reference_mean, conf_level) {
  prep <- .prepare_safe_df(view, num_cols = ov, include_row_id = TRUE)
  safe_ov <- unname(prep$alias_map$to_safe[[ov]])
  vals <- prep$df[[safe_ov]]
  rids <- prep$df[["__row_id"]]

  if (sum(is.finite(vals)) < 3L) {
    jaspNg::jasp_validation_error(
      "Each outcome variable must have at least 3 valid numeric observations.",
      option = "outcome_variable",
      variable = ov
    )
  }

  est <- .call_esci(
    esci::estimate_mdiff_one,
    list(
      data             = prep$df[, safe_ov, drop = FALSE],
      outcome_variable = safe_ov,
      reference_mean   = reference_mean,
      conf_level       = conf_level,
      save_raw_data    = FALSE
    ),
    context = "ESCI Single Group"
  )

  alpha <- 1 - conf_level
  est$overview$t_multiplier <- stats::qt(1 - alpha / 2, est$overview$df)
  est$overview$s_component <- est$overview$sd
  est$overview$n_component <- 1 / sqrt(est$overview$n)
  est$overview$moe <- (est$overview$mean_UL - est$overview$mean_LL) / 2
  est$es_smd$reference_value <- reference_mean
  est$es_smd$mean <- est$es_smd$numerator + reference_mean

  list(
    estimate  = .strip_esci_for_cas(est),
    values    = as.numeric(vals),
    row_ids   = as.integer(rids),
    alias_map = prep$alias_map
  )
}

step_mdiff_one_summary <- jaspNg::jasp_step(cache = "auto") %jasp% function(mean_v, sd_v, n_v,
                                                                           reference_mean,
                                                                           conf_level,
                                                                           ov_name) {
  est <- .call_esci(
    esci::estimate_mdiff_one,
    list(
      comparison_mean       = mean_v,
      comparison_sd         = sd_v,
      comparison_n          = n_v,
      outcome_variable_name = ov_name,
      reference_mean        = reference_mean,
      conf_level            = conf_level
    ),
    context = "ESCI Single Group (summary)"
  )
  alpha <- 1 - conf_level
  est$overview$t_multiplier <- stats::qt(1 - alpha / 2, est$overview$df)
  est$overview$s_component <- est$overview$sd
  est$overview$n_component <- 1 / sqrt(est$overview$n)
  est$overview$moe <- (est$overview$mean_UL - est$overview$mean_LL) / 2
  est$es_smd$reference_value <- reference_mean
  est$es_smd$mean <- est$es_smd$numerator + reference_mean
  list(estimate = .strip_esci_for_cas(est))
}

#' ESCI Means and Medians: Single Group (`jasp_estimate_mdiff_one`).
#' @export
jasp_estimate_mdiff_one <- jaspNg::jasp_analysis(
  "jasp_estimate_mdiff_one",
  options    = MdiffOneOptions,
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
    eff <- opts$effect_size

    # Loop OUTSIDE the step so per-variable CAS hits on add/remove/reorder
    fits <- lapply(ovs, function(ov) {
      step_mdiff_one_raw(data$select(ov), ov, null_val, opts$conf_level)
    })

    ov_dfs <- lapply(fits, function(f) .decode_df_aliases(f$estimate$overview, f$alias_map, data))
    smd_dfs <- lapply(fits, function(f) .decode_df_aliases(f$estimate$es_smd, f$alias_map, data))
    ov_all <- .rbind_dfs(ov_dfs)
    smd_all <- .rbind_dfs(smd_dfs)
    smd_props <- fits[[1L]]$estimate$es_smd_properties

    he_all <- if (evaluate_h) {
      .rbind_dfs(lapply(fits, function(f) {
        .decode_df_aliases(.run_esci_test_mdiff(f$estimate, eff, opts$null_boundary, opts$rope_units), f$alias_map, data)
      }))
    } else NULL

    .emit_means_overview_table(
      report, ov_all, opts, from_raw = TRUE, levels_n = 1L,
      effect_size = eff, assume_equal_variance = TRUE,
      show_calculations = isTRUE(opts$show_calculations)
    )
    if (evaluate_h && identical(eff, "mean")) {
      .emit_smd_table(report, smd_all, opts, smd_props = smd_props, one_group = TRUE)
    }
    if (evaluate_h) {
      .emit_he_table(report, he_all, opts, kind = if (identical(eff, "mean")) "mean" else "median", show_outcome_variable = TRUE)
    }

    # Build estimation plot combining all outcome variables
    summaries <- list()
    raw_list <- list()
    for (i in seq_along(ovs)) {
      lbl <- .col_display(data, ovs[i])
      row_i <- ov_dfs[[i]][1L, , drop = FALSE]
      is_m <- identical(eff, "mean")
      summaries[[i]] <- list(
        label = lbl,
        est   = if (is_m) row_i$mean else row_i$median,
        ll    = if (is_m) row_i$mean_LL else row_i$median_LL,
        ul    = if (is_m) row_i$mean_UL else row_i$median_UL,
        se    = if (is_m) row_i$mean_SE else row_i$median_SE,
        df    = if (is_m) row_i$df else NULL
      )
      ok <- is.finite(fits[[i]]$values)
      raw_list[[i]] <- data.frame(
        group     = rep(lbl, sum(ok)),
        y         = fits[[i]]$values[ok],
        `_row_id` = fits[[i]]$row_ids[ok],
        check.names = FALSE,
        stringsAsFactors = FALSE
      )
    }
    raw_pts <- .rbind_dfs(raw_list)
    rope_v <- if (evaluate_h && opts$null_boundary > 0) c(null_val - opts$null_boundary, null_val + opts$null_boundary) else NULL
    y_ttl <- if (length(ovs) == 1L) .col_display(data, ovs[1L]) else "Outcome"
    spec <- .plot_single_estimation(
      summaries, opts, raw_points = raw_pts, y_title = y_ttl,
      rope = rope_v, null_value = if (evaluate_h) null_val else NULL,
      error_layout_override = if (identical(eff, "median")) "none" else NULL
    )
    if (!is.null(spec)) report$plot("mdiffPlot", "Estimation Figure", spec)
  } else {
    .emit_summary_dirty_callout(report, opts$summary_dirty)
    if (is.null(opts$n) || is.null(opts$sd) || is.null(opts$mean) ||
        !is.finite(opts$mean) || !is.finite(opts$sd) || opts$sd <= 0 || opts$n <= 0L) {
      return(report)
    }
    ov_name <- .text_fix(opts$outcome_variable_name, "Outcome variable")
    fit <- step_mdiff_one_summary(opts$mean, opts$sd, as.integer(opts$n), null_val, opts$conf_level, ov_name)
    est <- fit$estimate

    .emit_means_overview_table(
      report, est$overview, opts, from_raw = FALSE, levels_n = 1L,
      effect_size = "mean", assume_equal_variance = TRUE,
      show_calculations = isTRUE(opts$show_calculations)
    )
    if (evaluate_h) {
      .emit_smd_table(report, est$es_smd, opts, smd_props = est$es_smd_properties, one_group = TRUE)
      he_df <- .run_esci_test_mdiff(est, "mean", opts$null_boundary, opts$rope_units)
      .emit_he_table(report, he_df, opts, kind = "mean", show_outcome_variable = TRUE)
    }

    row1 <- est$overview[1L, , drop = FALSE]
    summaries <- list(list(
      label = ov_name, est = row1$mean, ll = row1$mean_LL, ul = row1$mean_UL,
      se = row1$mean_SE, df = row1$df
    ))
    rope_v <- if (evaluate_h && opts$null_boundary > 0) c(null_val - opts$null_boundary, null_val + opts$null_boundary) else NULL
    spec <- .plot_single_estimation(
      summaries, opts, raw_points = NULL, y_title = ov_name,
      rope = rope_v, null_value = if (evaluate_h) null_val else NULL
    )
    if (!is.null(spec)) report$plot("mdiffPlot", "Estimation Figure", spec)
  }

  report
}

# ==============================================================================
# 2. jasp_estimate_mdiff_two
# ==============================================================================

.augment_mdiff_two_tables <- function(est, conf_level) {
  est$es_mean_difference$moe <- (est$es_mean_difference$UL - est$es_mean_difference$LL) / 2
  est$overview$moe <- (est$overview$mean_UL - est$overview$mean_LL) / 2
  alpha <- 1 - conf_level
  est$es_mean_difference$t_multiplier <- stats::qt(1 - alpha / 2, est$es_mean_difference$df)
  est$overview$s_pooled <- NA_real_
  est$es_mean_difference$s_component <- NA_real_
  if (!is.null(est$es_smd) && nrow(est$es_smd) > 0L) {
    for (x in seq_len(nrow(est$es_smd))) {
      ov_x <- est$es_smd$outcome_variable_name[x]
      den_x <- est$es_smd$denominator[x]
      est$overview$s_pooled[est$overview$outcome_variable_name == ov_x] <- den_x
      idx_m <- c(x * 3L - 2L, x * 3L - 1L, x * 3L)
      idx_m <- idx_m[idx_m <= nrow(est$es_mean_difference)]
      est$es_mean_difference$s_component[idx_m] <- den_x
    }
  }
  est$es_mean_difference$n_component <- est$es_mean_difference$SE / est$es_mean_difference$s_component
  est
}

step_mdiff_two_raw <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, ov, grp, conf_level,
                                                                       assume_equal_variance,
                                                                       switch_comparison_order) {
  prep <- .prepare_safe_df(view, num_cols = ov, fac_cols = grp, include_row_id = TRUE)
  safe_ov <- unname(prep$alias_map$to_safe[[ov]])
  safe_grp <- unname(prep$alias_map$to_safe[[grp]])
  lvls <- prep$fac_levels[[grp]]

  if (length(lvls) < 2L) {
    jaspNg::jasp_validation_error(
      "Grouping variable must have at least 2 levels.",
      option = "grouping_variable",
      variable = grp
    )
  }

  sub_df <- prep$df[, c(safe_ov, safe_grp), drop = FALSE]
  # Check at least 3 observations in each of the first 2 levels
  first2 <- lvls[1:2]
  for (lv in first2) {
    n_lv <- sum(is.finite(sub_df[[safe_ov]]) & !is.na(sub_df[[safe_grp]]) & as.character(sub_df[[safe_grp]]) == lv)
    if (n_lv < 3L) {
      jaspNg::jasp_validation_error(
        sprintf("Group '%s' has fewer than 3 valid observations.", lv),
        option = "grouping_variable",
        variable = grp
      )
    }
  }

  est <- .call_esci(
    esci::estimate_mdiff_two,
    list(
      data                    = sub_df,
      outcome_variable        = safe_ov,
      grouping_variable       = safe_grp,
      grouping_variable_name  = safe_grp,
      conf_level              = conf_level,
      assume_equal_variance   = assume_equal_variance,
      switch_comparison_order = switch_comparison_order,
      save_raw_data           = FALSE
    ),
    context = "ESCI Two Groups"
  )
  est <- .augment_mdiff_two_tables(est, conf_level)

  vals <- prep$df[[safe_ov]]
  gvec <- as.character(prep$df[[safe_grp]])
  rids <- prep$df[["__row_id"]]
  has_neg <- any(vals[is.finite(vals)] < 0)

  list(
    estimate   = .strip_esci_for_cas(est),
    levels     = lvls,
    has_neg    = has_neg,
    values     = as.numeric(vals),
    groups     = gvec,
    row_ids    = as.integer(rids),
    alias_map  = prep$alias_map
  )
}

step_mdiff_two_summary <- jaspNg::jasp_step(cache = "auto") %jasp% function(ref_m, ref_sd, ref_n,
                                                                           comp_m, comp_sd, comp_n,
                                                                           ov_name, grp_name,
                                                                           ref_lbl, comp_lbl,
                                                                           conf_level,
                                                                           assume_equal_variance) {
  est <- .call_esci(
    esci::estimate_mdiff_two,
    list(
      reference_mean           = ref_m,
      reference_sd             = ref_sd,
      reference_n              = ref_n,
      comparison_mean          = comp_m,
      comparison_sd            = comp_sd,
      comparison_n             = comp_n,
      outcome_variable_name    = ov_name,
      grouping_variable_name   = grp_name,
      grouping_variable_levels = c(ref_lbl, comp_lbl),
      conf_level               = conf_level,
      assume_equal_variance    = assume_equal_variance
    ),
    context = "ESCI Two Groups (summary)"
  )
  est <- .augment_mdiff_two_tables(est, conf_level)
  list(estimate = .strip_esci_for_cas(est))
}

#' ESCI Means and Medians: Two Groups (`jasp_estimate_mdiff_two`).
#' @export
jasp_estimate_mdiff_two <- jaspNg::jasp_analysis(
  "jasp_estimate_mdiff_two",
  options    = MdiffTwoOptions,
  input_mode = "multi"
) %jasp% function(datasets, opts) {
  report <- jaspNg::jasp_report()
  data <- .extract_primary_dataset(datasets)
  from_raw <- identical(opts$switch, "from_raw")
  evaluate_h <- isTRUE(opts$evaluate_hypotheses)

  if (from_raw) {
    ovs <- opts$outcome_variable
    grp <- opts$grouping_variable
    if (length(ovs) == 0L || is.null(grp) || !nzchar(grp) || !.has_cols(data, c(ovs, grp))) {
      return(report)
    }
    eff <- opts$effect_size
    is_mean <- identical(eff, "mean_difference")
    grp_disp <- .col_display(data, grp)

    # Per-variable CAS step loop OUTSIDE the step
    fits <- lapply(ovs, function(ov) {
      step_mdiff_two_raw(
        data$select(c(ov, grp)), ov, grp,
        opts$conf_level, isTRUE(opts$assume_equal_variance), isTRUE(opts$switch_comparison_order)
      )
    })

    lvls <- fits[[1L]]$levels
    if (length(lvls) > 2L) {
      report$callout(
        id      = "level_errors",
        content = sprintf(
          "The grouping variable (%s) had %d levels. Only the first 2 levels were used for effect-size calculations.",
          grp_disp, length(lvls)
        ),
        level   = "warning",
        title   = "Warning!"
      )
    }

    any_neg <- any(vapply(fits, function(f) isTRUE(f$has_neg), logical(1L)))
    if (isTRUE(opts$show_ratio) && any_neg) {
      report$callout(
        id      = "neg_errors",
        content = "The ratio between group effect size is appropriate only for true ratio scales where values < 0 are impossible. One or more of your outcome variables includes at least one negative value, so the requested ratio effect size is not reported.",
        level   = "warning",
        title   = "Warning!"
      )
    }

    ov_all <- .rbind_dfs(lapply(fits, function(f) .decode_df_aliases(f$estimate$overview, f$alias_map, data)))
    diff_key <- if (is_mean) "es_mean_difference" else "es_median_difference"
    diff_all <- .rbind_dfs(lapply(fits, function(f) .decode_df_aliases(f$estimate[[diff_key]], f$alias_map, data)))
    smd_all <- .rbind_dfs(lapply(fits, function(f) .decode_df_aliases(f$estimate$es_smd, f$alias_map, data)))

    .emit_means_overview_table(
      report, ov_all, opts, from_raw = TRUE, levels_n = length(lvls),
      grp_title = grp_disp, effect_size = eff,
      assume_equal_variance = isTRUE(opts$assume_equal_variance)
    )
    .emit_m_difference_table(
      report, diff_all, opts, is_mean = is_mean, grp_title = grp_disp,
      assume_equal_variance = isTRUE(opts$assume_equal_variance),
      show_calculations = isTRUE(opts$show_calculations)
    )
    if (is_mean) {
      .emit_smd_table(
        report, smd_all, opts, smd_props = fits[[1L]]$estimate$es_smd_properties,
        one_group = FALSE, grp_title = grp_disp
      )
    }
    if (isTRUE(opts$show_ratio) && !any_neg) {
      rkey <- if (is_mean) "es_mean_ratio" else "es_median_ratio"
      ratio_all <- .rbind_dfs(lapply(fits, function(f) .decode_df_aliases(f$estimate[[rkey]], f$alias_map, data)))
      used_lvls <- if (isTRUE(opts$switch_comparison_order)) rev(lvls[1:2]) else lvls[1:2]
      .emit_m_ratio_table(report, ratio_all, opts, is_mean = is_mean, levels = used_lvls, grp_title = grp_disp)
    }
    if (evaluate_h) {
      he_all <- .rbind_dfs(lapply(fits, function(f) {
        .decode_df_aliases(.run_esci_test_mdiff(f$estimate, eff, opts$null_boundary, opts$rope_units), f$alias_map, data)
      }))
      .emit_he_table(report, he_all, opts, kind = if (is_mean) "mean" else "median", show_outcome_variable = TRUE)
    }

    # Estimation plot per outcome variable
    for (i in seq_along(ovs)) {
      f <- fits[[i]]
      ov_disp <- .col_display(data, ovs[i])
      df_d <- .decode_df_aliases(f$estimate[[diff_key]], f$alias_map, data)
      df_o <- .decode_df_aliases(f$estimate$overview, f$alias_map, data)
      ref_row <- df_d[df_d$type == "Reference", , drop = FALSE][1L, , drop = FALSE]
      comp_row <- df_d[df_d$type == "Comparison", , drop = FALSE][1L, , drop = FALSE]
      diff_row <- df_d[df_d$type == "Difference", , drop = FALSE][1L, , drop = FALSE]

      g_order <- c(as.character(ref_row$effect), as.character(comp_row$effect))
      groups_info <- lapply(g_order, function(gl) {
        rr <- df_o[as.character(df_o$grouping_variable_level) == gl, , drop = FALSE][1L, , drop = FALSE]
        list(
          label = gl,
          est   = if (is_mean) rr$mean else rr$median,
          ll    = if (is_mean) rr$mean_LL else rr$median_LL,
          ul    = if (is_mean) rr$mean_UL else rr$median_UL,
          se    = if (is_mean) rr$mean_SE else rr$median_SE,
          df    = if (is_mean) rr$df else NULL
        )
      })
      diff_info <- list(
        label    = if (isTRUE(opts$simple_contrast_labels)) "Difference" else as.character(diff_row$effect),
        est      = diff_row$effect_size,
        ll       = diff_row$LL,
        ul       = diff_row$UL,
        se       = diff_row$SE,
        df       = if (is_mean) diff_row$df else NULL,
        ref_est  = ref_row$effect_size,
        comp_est = comp_row$effect_size
      )
      ok <- is.finite(f$values) & !is.na(f$groups) & (f$groups %in% g_order)
      raw_pts <- data.frame(
        group     = f$groups[ok],
        y         = f$values[ok],
        `_row_id` = f$row_ids[ok],
        check.names = FALSE,
        stringsAsFactors = FALSE
      )
      sd_div <- if (is_mean && !is.null(f$estimate$es_smd) && nrow(f$estimate$es_smd) >= 1L) f$estimate$es_smd$denominator[1L] else NULL
      nv <- if (evaluate_h) as.numeric(opts$null_value) else NULL
      rope_v <- if (evaluate_h && opts$null_boundary > 0) {
        b <- as.numeric(opts$null_boundary)
        if (identical(opts$rope_units, "sd") && !is.null(sd_div) && is.finite(sd_div)) b <- b * sd_div
        c(nv - b, nv + b)
      } else NULL

      spec <- .plot_estimation_diff(
        groups_info, diff_info, opts,
        raw_points = raw_pts, y_title = ov_disp, x_title = grp_disp,
        diff_title = if (is_mean) "Mean Difference" else "Median Difference",
        rope = rope_v, null_value = nv, sd_divisor = sd_div,
        error_layout_override = if (!is_mean) "none" else NULL
      )
      if (!is.null(spec)) {
        pid <- jaspNg::jasp_slug_id(paste0("mdiff_plot_", i, "_", ov_disp))
        ptitle <- if (length(ovs) == 1L) "Estimation Figure" else paste0("Estimation Figure - ", ov_disp)
        report$plot(pid, ptitle, spec)
      }
    }
  } else {
    .emit_summary_dirty_callout(report, opts$summary_dirty)
    if (opts$reference_n < 2L || opts$comparison_n < 2L || opts$reference_sd <= 0 || opts$comparison_sd <= 0) {
      return(report)
    }
    ov_name <- .text_fix(opts$outcome_variable_name, "Outcome variable")
    grp_name <- .text_fix(opts$grouping_variable_name, "Grouping variable")
    ref_lbl <- .text_fix(opts$reference_level_name, "Reference group")
    comp_lbl <- .text_fix(opts$comparison_level_name, "Comparison group")

    fit <- step_mdiff_two_summary(
      opts$reference_mean, opts$reference_sd, as.integer(opts$reference_n),
      opts$comparison_mean, opts$comparison_sd, as.integer(opts$comparison_n),
      ov_name, grp_name, ref_lbl, comp_lbl,
      opts$conf_level, isTRUE(opts$assume_equal_variance)
    )
    est <- fit$estimate

    .emit_means_overview_table(
      report, est$overview, opts, from_raw = FALSE, levels_n = 2L,
      grp_title = grp_name, effect_size = "mean_difference",
      assume_equal_variance = isTRUE(opts$assume_equal_variance)
    )
    .emit_m_difference_table(
      report, est$es_mean_difference, opts, is_mean = TRUE, grp_title = grp_name,
      assume_equal_variance = isTRUE(opts$assume_equal_variance),
      show_calculations = isTRUE(opts$show_calculations)
    )
    .emit_smd_table(
      report, est$es_smd, opts, smd_props = est$es_smd_properties,
      one_group = FALSE, grp_title = grp_name
    )
    if (evaluate_h) {
      he_df <- .run_esci_test_mdiff(est, "mean_difference", opts$null_boundary, opts$rope_units)
      .emit_he_table(report, he_df, opts, kind = "mean", show_outcome_variable = TRUE)
    }

    df_d <- est$es_mean_difference
    df_o <- est$overview
    ref_row <- df_d[df_d$type == "Reference", , drop = FALSE][1L, , drop = FALSE]
    comp_row <- df_d[df_d$type == "Comparison", , drop = FALSE][1L, , drop = FALSE]
    diff_row <- df_d[df_d$type == "Difference", , drop = FALSE][1L, , drop = FALSE]
    groups_info <- lapply(c(ref_lbl, comp_lbl), function(gl) {
      rr <- df_o[as.character(df_o$grouping_variable_level) == gl, , drop = FALSE][1L, , drop = FALSE]
      list(label = gl, est = rr$mean, ll = rr$mean_LL, ul = rr$mean_UL, se = rr$mean_SE, df = rr$df)
    })
    diff_info <- list(
      label    = if (isTRUE(opts$simple_contrast_labels)) "Difference" else as.character(diff_row$effect),
      est      = diff_row$effect_size, ll = diff_row$LL, ul = diff_row$UL,
      se       = diff_row$SE, df = diff_row$df,
      ref_est  = ref_row$effect_size, comp_est = comp_row$effect_size
    )
    sd_div <- est$es_smd$denominator[1L]
    nv <- if (evaluate_h) as.numeric(opts$null_value) else NULL
    rope_v <- if (evaluate_h && opts$null_boundary > 0) {
      b <- as.numeric(opts$null_boundary)
      if (identical(opts$rope_units, "sd") && is.finite(sd_div)) b <- b * sd_div
      c(nv - b, nv + b)
    } else NULL
    spec <- .plot_estimation_diff(
      groups_info, diff_info, opts, raw_points = NULL,
      y_title = ov_name, x_title = grp_name, diff_title = "Mean Difference",
      rope = rope_v, null_value = nv, sd_divisor = sd_div
    )
    if (!is.null(spec)) report$plot("mdiffPlot", "Estimation Figure", spec)
  }

  report
}

# ==============================================================================
# 3. jasp_estimate_mdiff_paired
# ==============================================================================

.augment_mdiff_paired_tables <- function(est, conf_level) {
  est$es_mean_difference$moe <- (est$es_mean_difference$UL - est$es_mean_difference$LL) / 2
  est$overview$moe <- (est$overview$mean_UL - est$overview$mean_LL) / 2
  alpha <- 1 - conf_level
  est$es_mean_difference$t_multiplier <- stats::qt(1 - alpha / 2, est$es_mean_difference$df)
  est$es_mean_difference$n_component <- 1 / sqrt(est$es_mean_difference$df + 1)
  est$es_mean_difference$s_component <- est$es_mean_difference$moe / est$es_mean_difference$t_multiplier / est$es_mean_difference$n_component
  est
}

step_mdiff_paired_raw <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, ref_col, comp_col, conf_level) {
  prep <- .prepare_safe_df(view, num_cols = c(ref_col, comp_col), include_row_id = TRUE)
  s_ref <- unname(prep$alias_map$to_safe[[ref_col]])
  s_comp <- unname(prep$alias_map$to_safe[[comp_col]])

  yr <- prep$df[[s_ref]]
  yc <- prep$df[[s_comp]]
  ok <- is.finite(yr) & is.finite(yc)
  if (sum(ok) < 3L) {
    jaspNg::jasp_validation_error("At least 3 complete paired observations are required.")
  }

  est <- .call_esci(
    esci::estimate_mdiff_paired,
    list(
      data               = prep$df[, c(s_ref, s_comp), drop = FALSE],
      reference_measure  = s_ref,
      comparison_measure = s_comp,
      conf_level         = conf_level,
      save_raw_data      = FALSE
    ),
    context = "ESCI Paired"
  )
  est <- .augment_mdiff_paired_tables(est, conf_level)
  has_neg <- any(yr[is.finite(yr)] < 0) || any(yc[is.finite(yc)] < 0)

  list(
    estimate  = .strip_esci_for_cas(est),
    y_ref     = as.numeric(yr[ok]),
    y_comp    = as.numeric(yc[ok]),
    row_ids   = as.integer(prep$df[["__row_id"]][ok]),
    has_neg   = has_neg,
    alias_map = prep$alias_map
  )
}

step_mdiff_paired_summary <- jaspNg::jasp_step(cache = "auto") %jasp% function(ref_m, ref_sd,
                                                                              comp_m, comp_sd,
                                                                              n_v, corr_v,
                                                                              ref_name, comp_name,
                                                                              conf_level) {
  est <- .call_esci(
    esci::estimate_mdiff_paired,
    list(
      reference_mean          = ref_m,
      reference_sd            = ref_sd,
      comparison_mean         = comp_m,
      comparison_sd           = comp_sd,
      n                       = n_v,
      correlation             = corr_v,
      reference_measure_name  = ref_name,
      comparison_measure_name = comp_name,
      conf_level              = conf_level
    ),
    context = "ESCI Paired (summary)"
  )
  est <- .augment_mdiff_paired_tables(est, conf_level)
  list(estimate = .strip_esci_for_cas(est))
}

#' ESCI Means and Medians: Paired (`jasp_estimate_mdiff_paired`).
#' @export
jasp_estimate_mdiff_paired <- jaspNg::jasp_analysis(
  "jasp_estimate_mdiff_paired",
  options    = MdiffPairedOptions,
  input_mode = "multi"
) %jasp% function(datasets, opts) {
  report <- jaspNg::jasp_report()
  data <- .extract_primary_dataset(datasets)
  from_raw <- identical(opts$switch, "from_raw")
  evaluate_h <- isTRUE(opts$evaluate_hypotheses)

  if (from_raw) {
    rc <- opts$reference_measure
    cc <- opts$comparison_measure
    if (is.null(rc) || !nzchar(rc) || is.null(cc) || !nzchar(cc) || !.has_cols(data, c(rc, cc))) {
      return(report)
    }
    if (identical(rc, cc)) {
      jaspNg::jasp_validation_error("Reference and comparison measures must be distinct columns.")
    }
    eff <- opts$effect_size
    is_mean <- identical(eff, "mean_difference")
    fit <- step_mdiff_paired_raw(data$select(c(rc, cc)), rc, cc, opts$conf_level)
    est <- fit$estimate
    am <- fit$alias_map

    if (isTRUE(opts$show_ratio) && isTRUE(fit$has_neg)) {
      report$callout(
        id      = "neg_errors",
        content = "The ratio between group effect size is appropriate only for true ratio scales where values < 0 are impossible. One or more of your measures includes at least one negative value, so the requested ratio effect size is not reported.",
        level   = "warning",
        title   = "Warning!"
      )
    }

    ov_df <- .decode_df_aliases(est$overview, am, data)
    r_df <- .decode_df_aliases(est$es_r, am, data)
    diff_key <- if (is_mean) "es_mean_difference" else "es_median_difference"
    diff_df <- .decode_df_aliases(est[[diff_key]], am, data)
    smd_df <- .decode_df_aliases(est$es_smd, am, data)
    ref_disp <- .col_display(data, rc)
    comp_disp <- .col_display(data, cc)

    .emit_means_overview_table(report, ov_df, opts, from_raw = TRUE, levels_n = 1L, paired = TRUE, effect_size = eff, assume_equal_variance = FALSE)
    .emit_paired_r_table(report, r_df, opts)
    sdiff_note <- if (is_mean && nrow(diff_df) >= 3L && is.finite(diff_df$s_component[3L])) {
      sprintf("s_diff = %.2f", diff_df$s_component[3L])
    } else NULL
    .emit_m_difference_table(
      report, diff_df, opts, is_mean = is_mean, paired = TRUE,
      assume_equal_variance = FALSE, show_calculations = isTRUE(opts$show_calculations),
      extra_footnotes = sdiff_note
    )
    if (is_mean) {
      .emit_smd_table(report, smd_df, opts, smd_props = est$es_smd_properties, one_group = FALSE, is_paired = TRUE)
    }
    if (isTRUE(opts$show_ratio) && !isTRUE(fit$has_neg)) {
      rkey <- if (is_mean) "es_mean_ratio" else "es_median_ratio"
      ratio_df <- .decode_df_aliases(est[[rkey]], am, data)
      .emit_m_ratio_table(report, ratio_df, opts, is_mean = is_mean, levels = c(ref_disp, comp_disp), is_paired = TRUE)
    }
    if (evaluate_h) {
      he_df <- .decode_df_aliases(.run_esci_test_mdiff(est, eff, opts$null_boundary, opts$rope_units), am, data)
      .emit_he_table(report, he_df, opts, kind = if (is_mean) "mean" else "median", show_outcome_variable = FALSE)
    }

    ref_row <- diff_df[diff_df$type == "Reference", , drop = FALSE][1L, , drop = FALSE]
    comp_row <- diff_df[diff_df$type == "Comparison", , drop = FALSE][1L, , drop = FALSE]
    diff_row <- diff_df[diff_df$type == "Difference", , drop = FALSE][1L, , drop = FALSE]
    groups_info <- lapply(c(ref_disp, comp_disp), function(lbl) {
      rr <- ov_df[as.character(ov_df$outcome_variable_name) == lbl, , drop = FALSE][1L, , drop = FALSE]
      list(
        label = lbl,
        est   = if (is_mean) rr$mean else rr$median,
        ll    = if (is_mean) rr$mean_LL else rr$median_LL,
        ul    = if (is_mean) rr$mean_UL else rr$median_UL,
        se    = if (is_mean) rr$mean_SE else rr$median_SE,
        df    = if (is_mean) rr$df else NULL
      )
    })
    diff_info <- list(
      label    = if (isTRUE(opts$simple_contrast_labels)) "Difference" else as.character(diff_row$effect),
      est      = diff_row$effect_size, ll = diff_row$LL, ul = diff_row$UL,
      se       = diff_row$SE, df = if (is_mean) diff_row$df else NULL,
      ref_est  = ref_row$effect_size, comp_est = comp_row$effect_size
    )
    raw_pts <- data.frame(
      group     = c(rep(ref_disp, length(fit$y_ref)), rep(comp_disp, length(fit$y_comp))),
      y         = c(fit$y_ref, fit$y_comp),
      `_row_id` = c(fit$row_ids, fit$row_ids),
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
    paired_lines <- data.frame(y_ref = fit$y_ref, y_comp = fit$y_comp)
    sd_div <- if (is_mean) est$es_smd$denominator[1L] else NULL
    nv <- if (evaluate_h) as.numeric(opts$null_value) else NULL
    rope_v <- if (evaluate_h && opts$null_boundary > 0) {
      b <- as.numeric(opts$null_boundary)
      if (identical(opts$rope_units, "sd") && !is.null(sd_div) && is.finite(sd_div)) b <- b * sd_div
      c(nv - b, nv + b)
    } else NULL
    spec <- .plot_estimation_diff(
      groups_info, diff_info, opts,
      raw_points = raw_pts, paired_lines = paired_lines,
      y_title = "Measure", x_title = "Measure",
      diff_title = if (is_mean) "Mean Difference" else "Median Difference",
      rope = rope_v, null_value = nv, sd_divisor = sd_div,
      error_layout_override = if (!is_mean) "none" else NULL
    )
    if (!is.null(spec)) report$plot("mdiffPlot", "Estimation Figure", spec)
  } else {
    .emit_summary_dirty_callout(report, opts$summary_dirty)
    if (opts$n < 3L || opts$reference_sd <= 0 || opts$comparison_sd <= 0) return(report)
    corr_val <- as.numeric(opts$correlation)
    if (identical(opts$enter_r_or_sdiff, "enter_sdiff") && is.finite(opts$sdiff) && opts$sdiff > 0) {
      calc_r <- (opts$sdiff^2 - opts$reference_sd^2 - opts$comparison_sd^2) / (-2 * opts$reference_sd * opts$comparison_sd)
      if (is.finite(calc_r) && abs(calc_r) < 1) corr_val <- calc_r
    }
    if (!is.finite(corr_val) || corr_val <= -1 || corr_val >= 1) {
      jaspNg::jasp_validation_error("Correlation r must lie strictly between -1 and 1.", option = "correlation")
    }
    ref_name <- .text_fix(opts$reference_measure_name, "Reference measure")
    comp_name <- .text_fix(opts$comparison_measure_name, "Comparison measure")

    fit <- step_mdiff_paired_summary(
      opts$reference_mean, opts$reference_sd,
      opts$comparison_mean, opts$comparison_sd,
      as.integer(opts$n), corr_val, ref_name, comp_name, opts$conf_level
    )
    est <- fit$estimate

    .emit_means_overview_table(report, est$overview, opts, from_raw = FALSE, levels_n = 1L, paired = TRUE, effect_size = "mean_difference", assume_equal_variance = FALSE)
    .emit_paired_r_table(report, est$es_r, opts)
    sdiff_note <- if (nrow(est$es_mean_difference) >= 3L && is.finite(est$es_mean_difference$s_component[3L])) {
      sprintf("s_diff = %.2f", est$es_mean_difference$s_component[3L])
    } else NULL
    .emit_m_difference_table(
      report, est$es_mean_difference, opts, is_mean = TRUE, paired = TRUE,
      assume_equal_variance = FALSE, show_calculations = isTRUE(opts$show_calculations),
      extra_footnotes = sdiff_note
    )
    .emit_smd_table(report, est$es_smd, opts, smd_props = est$es_smd_properties, one_group = FALSE, is_paired = TRUE)
    if (evaluate_h) {
      he_df <- .run_esci_test_mdiff(est, "mean_difference", opts$null_boundary, opts$rope_units)
      .emit_he_table(report, he_df, opts, kind = "mean", show_outcome_variable = FALSE)
    }

    diff_df <- est$es_mean_difference
    ov_df <- est$overview
    ref_row <- diff_df[diff_df$type == "Reference", , drop = FALSE][1L, , drop = FALSE]
    comp_row <- diff_df[diff_df$type == "Comparison", , drop = FALSE][1L, , drop = FALSE]
    diff_row <- diff_df[diff_df$type == "Difference", , drop = FALSE][1L, , drop = FALSE]
    groups_info <- lapply(c(ref_name, comp_name), function(lbl) {
      rr <- ov_df[as.character(ov_df$outcome_variable_name) == lbl, , drop = FALSE][1L, , drop = FALSE]
      list(label = lbl, est = rr$mean, ll = rr$mean_LL, ul = rr$mean_UL, se = rr$mean_SE, df = rr$df)
    })
    diff_info <- list(
      label    = if (isTRUE(opts$simple_contrast_labels)) "Difference" else as.character(diff_row$effect),
      est      = diff_row$effect_size, ll = diff_row$LL, ul = diff_row$UL,
      se       = diff_row$SE, df = diff_row$df,
      ref_est  = ref_row$effect_size, comp_est = comp_row$effect_size
    )
    sd_div <- est$es_smd$denominator[1L]
    nv <- if (evaluate_h) as.numeric(opts$null_value) else NULL
    rope_v <- if (evaluate_h && opts$null_boundary > 0) {
      b <- as.numeric(opts$null_boundary)
      if (identical(opts$rope_units, "sd") && is.finite(sd_div)) b <- b * sd_div
      c(nv - b, nv + b)
    } else NULL
    spec <- .plot_estimation_diff(
      groups_info, diff_info, opts, raw_points = NULL,
      y_title = "Measure", x_title = "Measure", diff_title = "Mean Difference",
      rope = rope_v, null_value = nv, sd_divisor = sd_div
    )
    if (!is.null(spec)) report$plot("mdiffPlot", "Estimation Figure", spec)
  }

  report
}

.emit_paired_r_table <- function(report, df, opts) {
  ci_ot <- .ci_overtitle(opts$conf_level)
  cols <- list(
    jaspNg::jasp_col("effect", "Measures", "string"),
    jaspNg::jasp_col("effect_size", "r", "number"),
    jaspNg::jasp_col("LL", "LL", "number", overtitle = ci_ot),
    jaspNg::jasp_col("UL", "UL", "number", overtitle = ci_ot)
  )
  if (isTRUE(opts$show_details)) {
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("SE", "SE", "number")
  }
  cols <- c(cols, list(
    jaspNg::jasp_col("n", "N_pairs", "int"),
    jaspNg::jasp_col("df", "df", "int")
  ))
  .emit_df_table(report, "es_r", "Correlation Between Paired Measures", cols, df)
}

# ==============================================================================
# 4. jasp_estimate_mdiff_ind_contrast (`input_mode = "single"`, requiresData = true)
# ==============================================================================

step_mdiff_ind_contrast_raw <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, ov, grp, contrast,
                                                                                 conf_level,
                                                                                 assume_equal_variance) {
  prep <- .prepare_safe_df(view, num_cols = ov, fac_cols = grp, include_row_id = TRUE)
  safe_ov <- unname(prep$alias_map$to_safe[[ov]])
  safe_grp <- unname(prep$alias_map$to_safe[[grp]])
  lvls <- prep$fac_levels[[grp]]

  if (length(lvls) < 2L) {
    jaspNg::jasp_validation_error("Grouping variable must have at least 2 levels.", option = "grouping_variable", variable = grp)
  }

  est <- .call_esci(
    esci::estimate_mdiff_ind_contrast,
    list(
      data                   = prep$df[, c(safe_ov, safe_grp), drop = FALSE],
      outcome_variable       = safe_ov,
      grouping_variable      = safe_grp,
      grouping_variable_name = safe_grp,
      contrast               = contrast,
      conf_level             = conf_level,
      assume_equal_variance  = assume_equal_variance,
      save_raw_data          = FALSE
    ),
    context = "ESCI Independent Groups Contrast"
  )
  est$overview$moe <- (est$overview$mean_UL - est$overview$mean_LL) / 2
  if (!is.null(contrast) && !is.null(est$es_mean_difference)) {
    est$es_mean_difference$moe <- (est$es_mean_difference$UL - est$es_mean_difference$LL) / 2
  }

  list(
    estimate  = .strip_esci_for_cas(est),
    levels    = lvls,
    values    = as.numeric(prep$df[[safe_ov]]),
    groups    = as.character(prep$df[[safe_grp]]),
    row_ids   = as.integer(prep$df[["__row_id"]]),
    alias_map = prep$alias_map
  )
}

step_mdiff_ind_contrast_summary <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, lvl_col, m_col, s_col, n_col,
                                                                                     contrast, ov_name, grp_name,
                                                                                     conf_level, assume_equal_variance) {
  prep <- .prepare_safe_df(view, num_cols = c(m_col, s_col, n_col), fac_cols = lvl_col, include_row_id = FALSE)
  sl <- unname(prep$alias_map$to_safe[[lvl_col]])
  sm <- unname(prep$alias_map$to_safe[[m_col]])
  ss <- unname(prep$alias_map$to_safe[[s_col]])
  sn <- unname(prep$alias_map$to_safe[[n_col]])

  raw_lvls <- as.character(prep$df[[sl]])
  valid <- which(!is.na(raw_lvls) & nzchar(trimws(raw_lvls)))
  n_dropped <- length(raw_lvls) - length(valid)
  gl <- raw_lvls[valid]
  mv <- prep$df[[sm]][valid]
  sv <- prep$df[[ss]][valid]
  nv <- prep$df[[sn]][valid]

  if (length(gl) < 2L) jaspNg::jasp_validation_error("At least 2 groups are required.")
  if (any(duplicated(gl))) jaspNg::jasp_validation_error("Grouping variable levels contain duplicate values.", option = "grouping_variable_levels")
  if (any(!is.finite(mv) | !is.finite(sv) | !is.finite(nv))) jaspNg::jasp_validation_error("Group means, SDs, and sample sizes must be finite numbers.")
  if (any(sv <= 0)) jaspNg::jasp_validation_error("All group standard deviations must be positive.", option = "sds")
  if (any(nv < 3) || any(abs(nv - round(nv)) > 1e-8)) {
    jaspNg::jasp_validation_error("All group sample sizes must be integers >= 3.", option = "ns")
  }

  est <- .call_esci(
    esci::estimate_mdiff_ind_contrast,
    list(
      means                    = mv,
      sds                      = sv,
      ns                       = as.integer(round(nv)),
      grouping_variable_levels = gl,
      contrast                 = contrast,
      outcome_variable_name    = ov_name,
      grouping_variable_name   = grp_name,
      conf_level               = conf_level,
      assume_equal_variance    = assume_equal_variance
    ),
    context = "ESCI Independent Groups Contrast (summary)"
  )
  est$overview$moe <- (est$overview$mean_UL - est$overview$mean_LL) / 2
  if (!is.null(contrast) && !is.null(est$es_mean_difference)) {
    est$es_mean_difference$moe <- (est$es_mean_difference$UL - est$es_mean_difference$LL) / 2
  }
  list(estimate = .strip_esci_for_cas(est), levels = gl, n_dropped = n_dropped)
}

#' ESCI Means and Medians: Independent Groups Contrast (`jasp_estimate_mdiff_ind_contrast`).
#' @export
jasp_estimate_mdiff_ind_contrast <- jaspNg::jasp_analysis(
  "jasp_estimate_mdiff_ind_contrast",
  options    = MdiffIndContrastOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  from_raw <- identical(opts$switch, "from_raw")
  evaluate_h <- isTRUE(opts$evaluate_hypotheses)

  if (from_raw) {
    ovs <- opts$outcome_variable
    grp <- opts$grouping_variable
    if (length(ovs) == 0L || is.null(grp) || !nzchar(grp) || !.has_cols(data, c(ovs, grp))) {
      return(report)
    }
    grp_disp <- .col_display(data, grp)
    grp_vec <- data$select(grp)$to_data_frame()[[grp]]
    valid_levels <- jaspNg::jasp_factor_levels(grp_vec)
    level_source <- grp_disp
  } else {
    lvl_col <- opts$grouping_variable_levels
    m_col <- opts$means; s_col <- opts$sds; n_col <- opts$ns
    if (is.null(lvl_col) || !nzchar(lvl_col) || is.null(m_col) || !nzchar(m_col) ||
        is.null(s_col) || !nzchar(s_col) || is.null(n_col) || !nzchar(n_col) ||
        !.has_cols(data, c(lvl_col, m_col, s_col, n_col))) {
      return(report)
    }
    lvl_vec <- as.character(data$select(lvl_col)$to_data_frame()[[lvl_col]])
    valid_levels <- unique(lvl_vec[!is.na(lvl_vec) & nzchar(trimws(lvl_vec))])
    level_source <- .col_display(data, lvl_col)
  }

  # Validate reference & comparison contrast subsets
  ref_res <- .check_contrast_labels(opts$reference_labels, valid_levels, level_source, "Reference")
  if (!is.null(ref_res$error)) {
    report$callout("reference_error", ref_res$error, level = "info", title = "Reference subset")
  }
  comp_res <- .check_contrast_labels(
    opts$comparison_labels, valid_levels, level_source, "Comparison",
    sequential = !is.null(ref_res$error)
  )
  if (!is.null(comp_res$error)) {
    report$callout("comparison_error", comp_res$error, level = "info", title = "Comparison subset")
  }

  contrast <- NULL
  if (isTRUE(ref_res$ok) && isTRUE(comp_res$ok)) {
    overlap <- intersect(ref_res$labels, comp_res$labels)
    if (length(overlap) > 0L) {
      report$callout(
        "o_error",
        sprintf("Reference and comparison subsets must be distinct, but %s has been entered in both.", paste(overlap, collapse = ", ")),
        level = "warning",
        title = "Overlapping subsets"
      )
    } else {
      contrast <- .create_contrast_vec(ref_res$labels, comp_res$labels)
    }
  }

  eff <- if (from_raw) opts$effect_size else "mean_difference"
  is_mean <- identical(eff, "mean_difference")
  diff_key <- if (is_mean) "es_mean_difference" else "es_median_difference"

  if (from_raw) {
    fits <- lapply(ovs, function(ov) {
      step_mdiff_ind_contrast_raw(
        data$select(c(ov, grp)), ov, grp, contrast,
        opts$conf_level, isTRUE(opts$assume_equal_variance)
      )
    })
    ov_all <- .rbind_dfs(lapply(fits, function(f) .decode_df_aliases(f$estimate$overview, f$alias_map, data)))
    diff_all <- if (!is.null(contrast)) .rbind_dfs(lapply(fits, function(f) .decode_df_aliases(f$estimate[[diff_key]], f$alias_map, data))) else NULL
    smd_all <- if (!is.null(contrast) && is_mean) .rbind_dfs(lapply(fits, function(f) .decode_df_aliases(f$estimate$es_smd, f$alias_map, data))) else NULL

    .emit_means_overview_table(
      report, ov_all, opts, from_raw = TRUE, levels_n = length(valid_levels),
      grp_title = grp_disp, effect_size = eff,
      assume_equal_variance = isTRUE(opts$assume_equal_variance),
      has_reference_labels = TRUE
    )
    .emit_m_difference_table(
      report, diff_all, opts, is_mean = is_mean, grp_title = grp_disp,
      assume_equal_variance = isTRUE(opts$assume_equal_variance)
    )
    if (is_mean) {
      .emit_smd_table(
        report, smd_all, opts, smd_props = fits[[1L]]$estimate$es_smd_properties,
        one_group = FALSE, grp_title = grp_disp
      )
    }
    if (evaluate_h) {
      he_all <- if (!is.null(contrast)) {
        .rbind_dfs(lapply(fits, function(f) {
          .decode_df_aliases(.run_esci_test_mdiff(f$estimate, eff, opts$null_boundary, opts$rope_units), f$alias_map, data)
        }))
      } else NULL
      .emit_he_table(report, he_all, opts, kind = if (is_mean) "mean" else "median", show_outcome_variable = TRUE)
    }

    for (i in seq_along(ovs)) {
      f <- fits[[i]]
      ov_disp <- .col_display(data, ovs[i])
      df_o <- .decode_df_aliases(f$estimate$overview, f$alias_map, data)
      groups_info <- lapply(seq_len(nrow(df_o)), function(r) {
        rr <- df_o[r, , drop = FALSE]
        list(
          label = as.character(rr$grouping_variable_level),
          est   = if (is_mean) rr$mean else rr$median,
          ll    = if (is_mean) rr$mean_LL else rr$median_LL,
          ul    = if (is_mean) rr$mean_UL else rr$median_UL,
          se    = if (is_mean) rr$mean_SE else rr$median_SE,
          df    = if (is_mean) rr$df else NULL
        )
      })
      diff_info <- NULL
      sd_div <- NULL
      nv <- NULL
      rope_v <- NULL
      if (!is.null(contrast) && !is.null(f$estimate[[diff_key]])) {
        df_d <- .decode_df_aliases(f$estimate[[diff_key]], f$alias_map, data)
        ref_row <- df_d[df_d$type == "Reference", , drop = FALSE][1L, , drop = FALSE]
        comp_row <- df_d[df_d$type == "Comparison", , drop = FALSE][1L, , drop = FALSE]
        diff_row <- df_d[df_d$type == "Difference", , drop = FALSE][1L, , drop = FALSE]
        diff_info <- list(
          label    = if (isTRUE(opts$simple_contrast_labels)) "Difference" else as.character(diff_row$effect),
          est      = diff_row$effect_size, ll = diff_row$LL, ul = diff_row$UL,
          se       = diff_row$SE, df = if (is_mean) diff_row$df else NULL,
          ref_est  = ref_row$effect_size, comp_est = comp_row$effect_size
        )
        sd_div <- if (is_mean && !is.null(f$estimate$es_smd) && nrow(f$estimate$es_smd) >= 1L) f$estimate$es_smd$denominator[1L] else NULL
        if (evaluate_h) {
          nv <- as.numeric(opts$null_value)
          if (opts$null_boundary > 0) {
            b <- as.numeric(opts$null_boundary)
            if (identical(opts$rope_units, "sd") && !is.null(sd_div) && is.finite(sd_div)) b <- b * sd_div
            rope_v <- c(nv - b, nv + b)
          }
        }
      }
      ok <- is.finite(f$values) & !is.na(f$groups)
      raw_pts <- data.frame(
        group     = f$groups[ok],
        y         = f$values[ok],
        `_row_id` = f$row_ids[ok],
        check.names = FALSE,
        stringsAsFactors = FALSE
      )
      spec <- .plot_estimation_diff(
        groups_info, diff_info, opts,
        raw_points = raw_pts, y_title = ov_disp, x_title = grp_disp,
        diff_title = if (is_mean) "Mean Difference" else "Median Difference",
        rope = rope_v, null_value = nv, sd_divisor = sd_div,
        error_layout_override = if (!is_mean) "none" else NULL
      )
      if (!is.null(spec)) {
        pid <- jaspNg::jasp_slug_id(paste0("ind_contrast_plot_", i, "_", ov_disp))
        ptitle <- if (length(ovs) == 1L) "Estimation Figure" else paste0("Estimation Figure - ", ov_disp)
        report$plot(pid, ptitle, spec)
      }
    }
  } else {
    ov_name <- .text_fix(opts$outcome_variable_name, "Outcome variable")
    grp_name <- .text_fix(opts$grouping_variable_name, "Grouping variable")
    fit <- step_mdiff_ind_contrast_summary(
      data$select(c(lvl_col, m_col, s_col, n_col)),
      lvl_col, m_col, s_col, n_col, contrast, ov_name, grp_name,
      opts$conf_level, isTRUE(opts$assume_equal_variance)
    )
    if (fit$n_dropped > 0L) {
      report$callout(
        "blank_error",
        sprintf("There are %d empty values in %s. Rows with empty group labels have been dropped.", fit$n_dropped, level_source),
        level = "info",
        title = "Empty group label rows"
      )
    }
    est <- fit$estimate
    .emit_means_overview_table(
      report, est$overview, opts, from_raw = FALSE, levels_n = length(fit$levels),
      grp_title = grp_name, effect_size = "mean_difference",
      assume_equal_variance = isTRUE(opts$assume_equal_variance),
      has_reference_labels = TRUE
    )
    .emit_m_difference_table(
      report, if (!is.null(contrast)) est$es_mean_difference else NULL, opts,
      is_mean = TRUE, grp_title = grp_name,
      assume_equal_variance = isTRUE(opts$assume_equal_variance)
    )
    .emit_smd_table(
      report, if (!is.null(contrast)) est$es_smd else NULL, opts,
      smd_props = est$es_smd_properties, one_group = FALSE, grp_title = grp_name
    )
    if (evaluate_h) {
      he_df <- if (!is.null(contrast)) .run_esci_test_mdiff(est, "mean_difference", opts$null_boundary, opts$rope_units) else NULL
      .emit_he_table(report, he_df, opts, kind = "mean", show_outcome_variable = TRUE)
    }

    df_o <- est$overview
    groups_info <- lapply(seq_len(nrow(df_o)), function(r) {
      rr <- df_o[r, , drop = FALSE]
      list(label = as.character(rr$grouping_variable_level), est = rr$mean, ll = rr$mean_LL, ul = rr$mean_UL, se = rr$mean_SE, df = rr$df)
    })
    diff_info <- NULL; sd_div <- NULL; nv <- NULL; rope_v <- NULL
    if (!is.null(contrast) && !is.null(est$es_mean_difference)) {
      df_d <- est$es_mean_difference
      ref_row <- df_d[df_d$type == "Reference", , drop = FALSE][1L, , drop = FALSE]
      comp_row <- df_d[df_d$type == "Comparison", , drop = FALSE][1L, , drop = FALSE]
      diff_row <- df_d[df_d$type == "Difference", , drop = FALSE][1L, , drop = FALSE]
      diff_info <- list(
        label    = if (isTRUE(opts$simple_contrast_labels)) "Difference" else as.character(diff_row$effect),
        est      = diff_row$effect_size, ll = diff_row$LL, ul = diff_row$UL,
        se       = diff_row$SE, df = diff_row$df,
        ref_est  = ref_row$effect_size, comp_est = comp_row$effect_size
      )
      sd_div <- if (!is.null(est$es_smd) && nrow(est$es_smd) >= 1L) est$es_smd$denominator[1L] else NULL
      if (evaluate_h) {
        nv <- as.numeric(opts$null_value)
        if (opts$null_boundary > 0) {
          b <- as.numeric(opts$null_boundary)
          if (identical(opts$rope_units, "sd") && !is.null(sd_div) && is.finite(sd_div)) b <- b * sd_div
          rope_v <- c(nv - b, nv + b)
        }
      }
    }
    spec <- .plot_estimation_diff(
      groups_info, diff_info, opts, raw_points = NULL,
      y_title = ov_name, x_title = grp_name, diff_title = "Mean Difference",
      rope = rope_v, null_value = nv, sd_divisor = sd_div
    )
    if (!is.null(spec)) report$plot("mdiffPlot", "Estimation Figure", spec)
  }

  report
}

# ==============================================================================
# 5. jasp_estimate_mdiff_2x2 (`input_mode = "multi"`, hybrid)
# ==============================================================================

.augment_2x2_estimate <- function(est) {
  est$es_mean_difference$moe <- (est$es_mean_difference$UL - est$es_mean_difference$LL) / 2
  est$overview$moe <- (est$overview$mean_UL - est$overview$mean_LL) / 2
  if (!is.null(est$es_smd) && nrow(est$es_smd) >= 1L) {
    est$overview$s_pooled <- est$es_smd$denominator[1L]
    est$es_mean_difference$s_component <- est$es_smd$denominator[1L]
  }
  est$es_mean_difference$df <- as.numeric(est$es_mean_difference$df)
  est
}

step_mdiff_2x2_between_raw <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, ov, gA, gB, conf_level,
                                                                                assume_equal_variance) {
  prep <- .prepare_safe_df(view, num_cols = ov, fac_cols = c(gA, gB), include_row_id = TRUE)
  s_ov <- unname(prep$alias_map$to_safe[[ov]])
  s_A <- unname(prep$alias_map$to_safe[[gA]])
  s_B <- unname(prep$alias_map$to_safe[[gB]])

  if (length(prep$fac_levels[[gA]]) < 2L || length(prep$fac_levels[[gB]]) < 2L) {
    jaspNg::jasp_validation_error("Both grouping variables A and B must have at least 2 levels.")
  }

  est <- .call_esci(
    esci::estimate_mdiff_2x2_between,
    list(
      data                  = prep$df[, c(s_ov, s_A, s_B), drop = FALSE],
      outcome_variable      = s_ov,
      grouping_variable_A   = s_A,
      grouping_variable_B   = s_B,
      conf_level            = conf_level,
      assume_equal_variance = assume_equal_variance,
      save_raw_data         = FALSE
    ),
    context = "ESCI 2x2 Between"
  )
  est <- .augment_2x2_estimate(est)
  list(
    estimate  = .strip_esci_for_cas(est),
    values    = as.numeric(prep$df[[s_ov]]),
    gA_vals   = as.character(prep$df[[s_A]]),
    gB_vals   = as.character(prep$df[[s_B]]),
    row_ids   = as.integer(prep$df[["__row_id"]]),
    a_levels  = prep$fac_levels[[gA]][1:2],
    b_levels  = prep$fac_levels[[gB]][1:2],
    alias_map = prep$alias_map
  )
}

step_mdiff_2x2_between_summary <- jaspNg::jasp_step(cache = "auto") %jasp% function(means_v, sds_v, ns_v,
                                                                                    a_lvls, b_lvls,
                                                                                    a_name, b_name, ov_name,
                                                                                    conf_level, assume_equal_variance) {
  est <- .call_esci(
    esci::estimate_mdiff_2x2_between,
    list(
      means                      = means_v,
      sds                        = sds_v,
      ns                         = ns_v,
      grouping_variable_A_levels = a_lvls,
      grouping_variable_B_levels = b_lvls,
      grouping_variable_A_name   = a_name,
      grouping_variable_B_name   = b_name,
      outcome_variable_name      = ov_name,
      conf_level                 = conf_level,
      assume_equal_variance      = assume_equal_variance
    ),
    context = "ESCI 2x2 Between (summary)"
  )
  est <- .augment_2x2_estimate(est)
  list(estimate = .strip_esci_for_cas(est), a_levels = a_lvls, b_levels = b_lvls)
}

step_mdiff_2x2_mixed_raw <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, l1, l2, grp,
                                                                              ov_name, rm_name, conf_level) {
  prep <- .prepare_safe_df(view, num_cols = c(l1, l2), fac_cols = grp, include_row_id = TRUE)
  s_l1 <- unname(prep$alias_map$to_safe[[l1]])
  s_l2 <- unname(prep$alias_map$to_safe[[l2]])
  s_g <- unname(prep$alias_map$to_safe[[grp]])

  if (length(prep$fac_levels[[grp]]) < 2L) {
    jaspNg::jasp_validation_error("Grouping variable must have at least 2 levels.", option = "grouping_variable")
  }

  est <- .call_esci(
    esci::estimate_mdiff_2x2_mixed,
    list(
      data                    = prep$df[, c(s_l1, s_l2, s_g), drop = FALSE],
      outcome_variable_level1 = s_l1,
      outcome_variable_level2 = s_l2,
      grouping_variable       = s_g,
      outcome_variable_name   = ov_name,
      repeated_measures_name  = rm_name,
      conf_level              = conf_level,
      save_raw_data           = FALSE
    ),
    context = "ESCI 2x2 Mixed"
  )
  est <- .augment_2x2_estimate(est)
  list(
    estimate  = .strip_esci_for_cas(est),
    y1        = as.numeric(prep$df[[s_l1]]),
    y2        = as.numeric(prep$df[[s_l2]]),
    g_vals    = as.character(prep$df[[s_g]]),
    row_ids   = as.integer(prep$df[["__row_id"]]),
    a_levels  = prep$fac_levels[[grp]][1:2],
    alias_map = prep$alias_map
  )
}

.emit_2x2_overview_table <- function(report, df, opts, from_raw, is_mixed, A_name, B_name, effect_size) {
  ci_ot <- .ci_overtitle(opts$conf_level)
  show_details <- isTRUE(opts$show_details)
  cols <- list(
    jaspNg::jasp_col("outcome_variable_name", "Outcome variable", "string", combine_above = TRUE),
    jaspNg::jasp_col("grouping_variable_A_level", A_name, "string"),
    jaspNg::jasp_col("grouping_variable_B_level", B_name, "string")
  )
  if (effect_size %in% c("mean", "mean_difference")) {
    cols <- c(cols, list(
      jaspNg::jasp_col("mean", "M", "number"),
      jaspNg::jasp_col("mean_LL", "LL", "number", overtitle = ci_ot),
      jaspNg::jasp_col("mean_UL", "UL", "number", overtitle = ci_ot)
    ))
    if (show_details) {
      cols <- c(cols, list(
        jaspNg::jasp_col("moe", "MoE", "number"),
        jaspNg::jasp_col("mean_SE", "SE_Mean", "number")
      ))
    }
    if (from_raw && "median" %in% names(df)) {
      cols <- c(cols, list(jaspNg::jasp_col("median", "Mdn", "number")))
    }
  } else {
    cols <- c(cols, list(
      jaspNg::jasp_col("median", "Mdn", "number"),
      jaspNg::jasp_col("median_LL", "LL", "number", overtitle = ci_ot),
      jaspNg::jasp_col("median_UL", "UL", "number", overtitle = ci_ot)
    ))
    if (show_details) cols <- c(cols, list(jaspNg::jasp_col("median_SE", "SE_Median", "number")))
    cols <- c(cols, list(jaspNg::jasp_col("mean", "M", "number")))
  }
  cols <- c(cols, list(jaspNg::jasp_col("sd", "s", "number")))
  if (show_details && from_raw && all(c("min", "max", "q1", "q3") %in% names(df))) {
    cols <- c(cols, list(
      jaspNg::jasp_col("min", "Minimum", "number"),
      jaspNg::jasp_col("max", "Maximum", "number"),
      jaspNg::jasp_col("q1", "25th", "number", overtitle = "Percentile"),
      jaspNg::jasp_col("q3", "75th", "number", overtitle = "Percentile")
    ))
  }
  cols <- c(cols, list(jaspNg::jasp_col("n", "n", "int")))
  if (show_details && effect_size %in% c("mean", "mean_difference")) {
    cols <- c(cols, list(jaspNg::jasp_col("df", "df", if (isTRUE(opts$assume_equal_variance) || is_mixed) "int" else "number")))
  }
  if (effect_size == "mean_difference" && !is_mixed && isTRUE(opts$assume_equal_variance) && "s_pooled" %in% names(df)) {
    cols <- c(cols, list(jaspNg::jasp_col("s_pooled", "s_p", "number")))
  }
  fns <- character(0)
  if (effect_size == "mean_difference" && !is_mixed) {
    fns <- if (isTRUE(opts$assume_equal_variance)) {
      "Variances are assumed equal, so s_p was used to calculate each CI."
    } else {
      "Variances are not assumed equal, and so the CI was calculated separately for each mean."
    }
  }
  .emit_df_table(report, "overviewTable", "Overview", cols, df, footnotes = fns)
}

#' ESCI Means and Medians: 2x2 Factorial (`jasp_estimate_mdiff_2x2`).
#' @export
jasp_estimate_mdiff_2x2 <- jaspNg::jasp_analysis(
  "jasp_estimate_mdiff_2x2",
  options    = Mdiff2x2Options,
  input_mode = "multi"
) %jasp% function(datasets, opts) {
  report <- jaspNg::jasp_report()
  data <- .extract_primary_dataset(datasets)
  is_mixed <- identical(opts$design, "mixed")
  from_raw <- identical(opts$switch, "from_raw")
  evaluate_h <- isTRUE(opts$evaluate_hypotheses)
  am <- NULL
  raw_pts <- NULL

  if (is_mixed) {
    l1 <- opts$outcome_variable_level1
    l2 <- opts$outcome_variable_level2
    grp <- opts$grouping_variable
    if (is.null(l1) || !nzchar(l1) || is.null(l2) || !nzchar(l2) ||
        is.null(grp) || !nzchar(grp) || !.has_cols(data, c(l1, l2, grp))) {
      return(report)
    }
    ov_name <- .text_fix(opts$outcome_variable_name, "My outcome variable")
    rm_name <- .text_fix(opts$repeated_measures_name, "Time")
    fit <- step_mdiff_2x2_mixed_raw(data$select(c(l1, l2, grp)), l1, l2, grp, ov_name, rm_name, opts$conf_level)
    est <- fit$estimate
    am <- fit$alias_map
    eff <- "mean_difference"
    A_name <- .col_display(data, grp)
    B_name <- rm_name
    b_levels <- c(.col_display(data, l1), .col_display(data, l2))
    a_levels <- fit$a_levels
    from_raw_eff <- TRUE

    # Construct raw points by cell "A_level : B_level"
    ok1 <- is.finite(fit$y1) & !is.na(fit$g_vals)
    ok2 <- is.finite(fit$y2) & !is.na(fit$g_vals)
    raw_pts <- data.frame(
      group     = c(paste0(fit$g_vals[ok1], " - ", b_levels[1L]), paste0(fit$g_vals[ok2], " - ", b_levels[2L])),
      y         = c(fit$y1[ok1], fit$y2[ok2]),
      `_row_id` = c(fit$row_ids[ok1], fit$row_ids[ok2]),
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  } else if (from_raw) {
    ov <- opts$outcome_variable; gA <- opts$grouping_variable_A; gB <- opts$grouping_variable_B
    if (is.null(ov) || !nzchar(ov) || is.null(gA) || !nzchar(gA) ||
        is.null(gB) || !nzchar(gB) || !.has_cols(data, c(ov, gA, gB))) {
      return(report)
    }
    fit <- step_mdiff_2x2_between_raw(
      data$select(c(ov, gA, gB)), ov, gA, gB, opts$conf_level, isTRUE(opts$assume_equal_variance)
    )
    est <- fit$estimate
    am <- fit$alias_map
    eff <- opts$effect_size
    A_name <- .col_display(data, gA)
    B_name <- .col_display(data, gB)
    ov_name <- .col_display(data, ov)
    a_levels <- fit$a_levels
    b_levels <- fit$b_levels
    from_raw_eff <- TRUE

    ok <- is.finite(fit$values) & !is.na(fit$gA_vals) & !is.na(fit$gB_vals)
    raw_pts <- data.frame(
      group     = paste0(fit$gA_vals[ok], " - ", fit$gB_vals[ok]),
      y         = fit$values[ok],
      `_row_id` = fit$row_ids[ok],
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  } else {
    .emit_summary_dirty_callout(report, opts$summary_dirty)
    means_v <- c(opts$A1B1_mean, opts$A1B2_mean, opts$A2B1_mean, opts$A2B2_mean)
    sds_v <- c(opts$A1B1_sd, opts$A1B2_sd, opts$A2B1_sd, opts$A2B2_sd)
    ns_v <- as.integer(c(opts$A1B1_n, opts$A1B2_n, opts$A2B1_n, opts$A2B2_n))
    if (any(!is.finite(means_v)) || any(!is.finite(sds_v) | sds_v <= 0) || any(ns_v < 2L)) {
      return(report)
    }
    a_levels <- c(.text_fix(opts$A1_label, "A1 level"), .text_fix(opts$A2_label, "A2 level"))
    b_levels <- c(.text_fix(opts$B1_label, "B1 level"), .text_fix(opts$B2_label, "B2 level"))
    A_name <- .text_fix(opts$A_label, "Variable A")
    B_name <- .text_fix(opts$B_label, "Variable B")
    ov_name <- .text_fix(opts$outcome_variable_name_bs, "My outcome variable")
    fit <- step_mdiff_2x2_between_summary(
      means_v, sds_v, ns_v, a_levels, b_levels, A_name, B_name, ov_name,
      opts$conf_level, isTRUE(opts$assume_equal_variance)
    )
    est <- fit$estimate
    eff <- "mean_difference"
    from_raw_eff <- FALSE
  }

  is_mean <- identical(eff, "mean_difference")
  diff_key <- if (is_mean) "es_mean_difference" else "es_median_difference"

  ov_df <- .decode_df_aliases(est$overview, am, data)
  diff_df <- .decode_df_aliases(est[[diff_key]], am, data)
  smd_df <- if (!is.null(est$es_smd)) .decode_df_aliases(est$es_smd, am, data) else NULL

  .emit_2x2_overview_table(report, ov_df, opts, from_raw = from_raw_eff, is_mixed = is_mixed, A_name = A_name, B_name = B_name, effect_size = eff)
  .emit_m_difference_table(
    report, diff_df, opts, is_mean = is_mean, is_complex = TRUE, is_mixed = is_mixed,
    assume_equal_variance = isTRUE(opts$assume_equal_variance)
  )
  if (is_mean && !is_mixed && !is.null(smd_df)) {
    .emit_smd_table(report, smd_df, opts, smd_props = est$es_smd_properties, one_group = FALSE, is_complex = TRUE)
  }

  if (evaluate_h) {
    child_names <- c("main_effect_A", "main_effect_B", "simple_effect_B_at_A2", "simple_effect_B_at_A1", "interaction")
    he_rows <- lapply(child_names, function(cn) {
      sub_est <- est[[cn]]
      if (is.null(sub_est) || !inherits(sub_est, "esci_estimate")) return(NULL)
      .run_esci_test_mdiff(sub_est, eff, opts$null_boundary, opts$rope_units)
    })
    he_df <- .rbind_dfs(he_rows)
    if (!is.null(he_df) && !is.null(smd_df) && nrow(he_df) == nrow(smd_df)) {
      he_df$effect_type <- smd_df$effect_type
      he_df$effects_complex <- smd_df$effects_complex
      he_df <- .format_he_table_df(he_df, is_pdiff = FALSE, is_2x2 = TRUE)
      he_df <- .decode_df_aliases(he_df, am, data)
      .emit_he_table(report, he_df, opts, kind = if (is_mean) "mean" else "median", show_outcome_variable = TRUE, is_complex = TRUE)
    }
  }

  # 4 cells summary list in overview order
  groups_info <- lapply(seq_len(nrow(ov_df)), function(r) {
    rr <- ov_df[r, , drop = FALSE]
    lbl <- paste0(as.character(rr$grouping_variable_A_level), " - ", as.character(rr$grouping_variable_B_level))
    list(
      label = lbl,
      est   = if (is_mean) rr$mean else rr$median,
      ll    = if (is_mean) rr$mean_LL else rr$median_LL,
      ul    = if (is_mean) rr$mean_UL else rr$median_UL,
      se    = if (is_mean) rr$mean_SE else rr$median_SE,
      df    = if (is_mean) rr$df else NULL
    )
  })

  # 3 estimation plots: main_effect_A, main_effect_B, interaction
  plot_defs <- list(
    list(key = "main_effect_A", title = paste("Main Effect of", A_name), diff_lbl = paste("Main effect:", A_name)),
    list(key = "main_effect_B", title = paste("Main Effect of", B_name), diff_lbl = paste("Main effect:", B_name)),
    list(key = "interaction",   title = paste("Interaction of", A_name, "and", B_name), diff_lbl = "Difference of differences")
  )
  sd_div <- if (is_mean && !is.null(smd_df) && nrow(smd_df) >= 1L) smd_df$denominator[1L] else NULL

  for (pd in plot_defs) {
    sub_est <- est[[pd$key]]
    if (is.null(sub_est) || is.null(sub_est[[diff_key]])) next
    sub_d <- .decode_df_aliases(sub_est[[diff_key]], am, data)
    ref_row <- sub_d[sub_d$type == "Reference", , drop = FALSE][1L, , drop = FALSE]
    comp_row <- sub_d[sub_d$type == "Comparison", , drop = FALSE][1L, , drop = FALSE]
    diff_row <- sub_d[sub_d$type == "Difference", , drop = FALSE][1L, , drop = FALSE]

    diff_info <- list(
      label    = if (isTRUE(opts$simple_contrast_labels)) pd$diff_lbl else as.character(diff_row$effect),
      est      = diff_row$effect_size, ll = diff_row$LL, ul = diff_row$UL,
      se       = diff_row$SE, df = if (is_mean) diff_row$df else NULL,
      ref_est  = ref_row$effect_size, comp_est = comp_row$effect_size
    )
    nv <- if (evaluate_h) as.numeric(opts$null_value) else NULL
    rope_v <- if (evaluate_h && opts$null_boundary > 0) {
      b <- as.numeric(opts$null_boundary)
      if (identical(opts$rope_units, "sd") && !is.null(sd_div) && is.finite(sd_div)) b <- b * sd_div
      c(nv - b, nv + b)
    } else NULL
    spec <- .plot_estimation_diff(
      groups_info, diff_info, opts,
      raw_points = raw_pts, y_title = ov_name, x_title = paste0(A_name, " \u00d7 ", B_name),
      diff_title = if (is_mean) "Mean Difference" else "Median Difference",
      rope = rope_v, null_value = nv, sd_divisor = sd_div,
      error_layout_override = if (!is_mean) "none" else NULL
    )
    if (!is.null(spec)) report$plot(pd$key, pd$title, spec)
  }

  # Optional interaction profile plot
  if (isTRUE(opts$show_interaction_plot)) {
    cells_df <- data.frame(
      A   = as.character(ov_df$grouping_variable_A_level),
      B   = as.character(ov_df$grouping_variable_B_level),
      est = if (is_mean) as.numeric(ov_df$mean) else as.numeric(ov_df$median),
      ll  = if (is_mean) as.numeric(ov_df$mean_LL) else as.numeric(ov_df$median_LL),
      ul  = if (is_mean) as.numeric(ov_df$mean_UL) else as.numeric(ov_df$median_UL),
      stringsAsFactors = FALSE
    )
    ip_spec <- .plot_interaction_profile(
      cells_df, factor_a_name = A_name, factor_b_name = B_name,
      y_title = ov_name, a_order = unique(cells_df$A), b_order = unique(cells_df$B), opts = opts
    )
    if (!is.null(ip_spec)) report$plot("interaction_plot", "Figure Emphasizing Interaction", ip_spec)
  }

  report
}
