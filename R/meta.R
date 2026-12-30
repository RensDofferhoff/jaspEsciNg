# ESCI Meta-Analysis (5 analyses, ALL input_mode = "single", requiresData = true):
#   - jasp_meta_mean
#   - jasp_meta_mdiff_two
#   - jasp_meta_r
#   - jasp_meta_proportion
#   - jasp_meta_pdiff_two

.postprocess_meta_estimate <- function(est, has_moderator = FALSE) {
  if (!is.null(est$raw_data) && is.data.frame(est$raw_data)) {
    est$raw_data$label <- as.character(est$raw_data$label)
    if (isTRUE(has_moderator) && "moderator" %in% names(est$raw_data)) {
      est$raw_data$moderator <- as.character(est$raw_data$moderator)
    }
  }
  if (!is.null(est$es_heterogeneity) && is.data.frame(est$es_heterogeneity)) {
    mask <- est$es_heterogeneity$moderator_level != "Overall" &
      est$es_heterogeneity$measure == "Diamond Ratio"
    if (any(mask)) {
      est$es_heterogeneity$LL[mask] <- NA_real_
      est$es_heterogeneity$UL[mask] <- NA_real_
    }
    est$es_heterogeneity$measure_fmt <- .format_het_measure(est$es_heterogeneity$measure)
  }
  .strip_esci_for_cas(est)
}

.build_meta_footnotes <- function(opts, est, effect_size_kind, reference_mean = NULL) {
  from_raw <- if (!is.null(opts$switch)) identical(opts$switch, "from_raw") else FALSE
  has_aev <- !is.null(opts$assume_equal_variance)
  is_rd <- !is.null(opts$reported_effect_size) && identical(opts$reported_effect_size, "RD")
  es_lbl <- .clean_es_label(est$properties$effect_size_name_html, "Effect size")

  notes <- character(0)
  raw_notes <- character(0)

  if (!is.null(reference_mean) && is.finite(reference_mean)) {
    rn <- sprintf("Effect sizes are relative to a reference value of %s.", format(reference_mean, digits = 2, trim = TRUE))
    notes <- c(notes, rn); raw_notes <- c(raw_notes, rn)
  }

  if (has_aev) {
    an <- if (isTRUE(opts$assume_equal_variance)) {
      "Effect sizes calculated assuming equal variance."
    } else {
      "Effect sizes calculated without assuming equal variance."
    }
    notes <- c(notes, an); raw_notes <- c(raw_notes, an)
  }

  if (!is.null(opts$switch)) {
    if (from_raw && identical(opts$reported_effect_size, "smd_unbiased")) {
      notes <- c(notes, sprintf("The standardized mean difference (%s) has been corrected for sampling bias.", es_lbl))
      if (is.null(reference_mean) && identical(effect_size_kind, "mean")) {
        rn0 <- "Effect sizes are relative to a reference value of 0."
        notes <- c(notes, rn0); raw_notes <- c(raw_notes, rn0)
      }
    } else if (!from_raw) {
      warn_aev <- if (has_aev && !isTRUE(opts$assume_equal_variance)) {
        " With equal variance not assumed, studies with unequal sample sizes will not have perfect recovery of sampling variance."
      } else ""
      notes <- c(notes, sprintf("This analysis expected the inputted Cohen's d values to already be corrected for bias (%s).%s", es_lbl, warn_aev))
      if (is.null(reference_mean) && identical(effect_size_kind, "mean")) {
        rn0 <- "Effect sizes are relative to a reference value of 0."
        notes <- c(notes, rn0); raw_notes <- c(raw_notes, rn0)
      }
    }
  }

  notes <- c(
    notes,
    if (!identical(opts$random_effects, "fixed_effects")) {
      "Estimate is based on a random effects (RE) model."
    } else {
      "Estimate is based on a fixed effect (FE) model."
    }
  )
  if (is_rd) {
    raw_notes <- c(raw_notes, "P_diff is calculated as P_comparison - P_reference.")
  }
  list(meta = notes, raw = raw_notes)
}

.emit_meta_outputs <- function(report, est, alias_map, data, opts, effect_size_kind,
                               has_moderator = FALSE, reference_mean = NULL,
                               es_title_override = NULL, has_r_col = FALSE) {
  if (!is.null(est$warnings) && length(est$warnings) > 0L) {
    w_txt <- paste(.clean_html_text(.decode_text_aliases(est$warnings, alias_map, data)), collapse = " ")
    if (nzchar(trimws(w_txt))) {
      report$callout("estimate_warnings", w_txt, level = "warning", title = "Warning!")
    }
  }

  raw_df <- .decode_df_aliases(est$raw_data, alias_map, data)
  meta_df <- .decode_df_aliases(est$es_meta, alias_map, data)
  het_df <- .decode_df_aliases(est$es_heterogeneity, alias_map, data)
  diff_df <- if (isTRUE(has_moderator) && !is.null(est$es_meta_difference)) {
    .decode_df_aliases(est$es_meta_difference, alias_map, data)
  } else NULL

  e_title <- es_title_override %||% .clean_es_label(est$properties$effect_size_name_html, "Effect size")
  ci_ot <- .ci_overtitle(opts$conf_level, "CI")
  pi_ot <- .ci_overtitle(opts$conf_level, "PI")
  show_details <- isTRUE(opts$show_details)
  from_raw <- if (!is.null(opts$switch)) identical(opts$switch, "from_raw") else FALSE
  rep_es <- opts$reported_effect_size %||% ""
  aev <- if (!is.null(opts$assume_equal_variance)) isTRUE(opts$assume_equal_variance) else TRUE
  fns <- .build_meta_footnotes(opts, est, effect_size_kind, reference_mean)

  # 1. Table of Studies (meta_raw_dataTable)
  rcols <- list(jaspNg::jasp_col("label", "Study label", "string"))
  if (isTRUE(has_moderator)) rcols[[length(rcols) + 1L]] <- jaspNg::jasp_col("moderator", "Moderator level", "string")
  rcols <- c(rcols, list(
    jaspNg::jasp_col("effect_size", e_title, "number"),
    jaspNg::jasp_col("LL", "LL", "number", overtitle = ci_ot),
    jaspNg::jasp_col("UL", "UL", "number", overtitle = ci_ot)
  ))
  if (identical(effect_size_kind, "r")) {
    rcols[[length(rcols) + 1L]] <- jaspNg::jasp_col("N", "N", "int")
  }
  if (show_details) {
    w_lbl <- if (identical(opts$random_effects, "fixed_effects")) "FE weight" else "RE weight"
    rcols[[length(rcols) + 1L]] <- jaspNg::jasp_col("weight", w_lbl, "number")
  }
  if (show_details && identical(effect_size_kind, "r")) {
    rcols <- c(rcols, list(
      jaspNg::jasp_col("z", "Z_r", "number"),
      jaspNg::jasp_col("SE", "SE_Z", "number"),
      jaspNg::jasp_col("sample_variance", "SE\u00b2_Z", "number"),
      jaspNg::jasp_col("t", "t", "number"),
      jaspNg::jasp_col("p", "p, two tailed", "pvalue")
    ))
  }
  if (show_details && effect_size_kind %in% c("mdiff", "mean", "proportion", "pdiff")) {
    sub_p <- if (effect_size_kind %in% c("pdiff", "proportion")) "_proportion" else ""
    rcols <- c(rcols, list(
      jaspNg::jasp_col("SE", paste0("SE", sub_p), "number"),
      jaspNg::jasp_col("sample_variance", paste0("SE\u00b2", sub_p), "number")
    ))
  }
  if (show_details && identical(effect_size_kind, "proportion")) {
    rcols <- c(rcols, list(
      jaspNg::jasp_col("cases", "Cases", "int"),
      jaspNg::jasp_col("N", "N", "int"),
      jaspNg::jasp_col("P_adjusted", "P_adjusted", "number")
    ))
  }
  if (show_details && identical(effect_size_kind, "pdiff")) {
    rcols <- c(rcols, list(
      jaspNg::jasp_col("reference_P", "P_reference", "number"),
      jaspNg::jasp_col("reference_cases", "Cases_reference", "int"),
      jaspNg::jasp_col("reference_N", "N_reference", "int"),
      jaspNg::jasp_col("comparison_P", "P_comparison", "number"),
      jaspNg::jasp_col("comparison_cases", "Cases_comparison", "int"),
      jaspNg::jasp_col("comparison_N", "N_comparison", "int")
    ))
  }
  if (show_details && from_raw && !identical(rep_es, "mean_difference") && identical(effect_size_kind, "mean")) {
    rcols <- c(rcols, list(
      jaspNg::jasp_col("mean", "M", "number"),
      jaspNg::jasp_col("sd", "s", "number"),
      jaspNg::jasp_col("n", "N", "int"),
      jaspNg::jasp_col("p", "p, two tailed", "pvalue")
    ))
  }
  if (show_details && identical(effect_size_kind, "mdiff")) {
    if (from_raw) {
      rcols <- c(rcols, list(
        jaspNg::jasp_col("reference_mean", "M_reference", "number"),
        jaspNg::jasp_col("reference_sd", "s_reference", "number")
      ))
    }
    rcols[[length(rcols) + 1L]] <- jaspNg::jasp_col("reference_n", "n_reference", "int")
    if (from_raw) {
      rcols <- c(rcols, list(
        jaspNg::jasp_col("comparison_mean", "M_comparison", "number"),
        jaspNg::jasp_col("comparison_sd", "s_comparison", "number")
      ))
    }
    rcols[[length(rcols) + 1L]] <- jaspNg::jasp_col("comparison_n", "n_comparison", "int")
    if (isTRUE(has_r_col)) rcols[[length(rcols) + 1L]] <- jaspNg::jasp_col("r", "r", "number")
    rcols <- c(rcols, list(
      jaspNg::jasp_col("df", "df", if (aev) "int" else "number"),
      jaspNg::jasp_col("p", "p, two tailed", "pvalue")
    ))
  }
  .emit_df_table(report, "meta_raw_dataTable", "Table of Studies", rcols, raw_df, footnotes = fns$raw)

  # 2. Meta-Analytic Effect Sizes (es_metaTable)
  mcols <- list(jaspNg::jasp_col("effect_label", "Effect", "string", combine_above = TRUE))
  if (isTRUE(has_moderator)) {
    mcols <- c(mcols, list(
      jaspNg::jasp_col("moderator_variable_name", "Moderator", "string", combine_above = TRUE),
      jaspNg::jasp_col("moderator_variable_level", "Level", "string")
    ))
  }
  mcols <- c(mcols, list(
    jaspNg::jasp_col("effect_size", e_title, "number"),
    jaspNg::jasp_col("LL", "LL", "number", overtitle = ci_ot),
    jaspNg::jasp_col("UL", "UL", "number", overtitle = ci_ot)
  ))
  if (show_details) mcols[[length(mcols) + 1L]] <- jaspNg::jasp_col("SE", "SE", "number")
  mcols[[length(mcols) + 1L]] <- jaspNg::jasp_col("k", "k", "int")
  if (isTRUE(opts$include_PIs) && identical(opts$random_effects, "random_effects")) {
    mcols <- c(mcols, list(
      jaspNg::jasp_col("PI_LL", "LL", "number", overtitle = pi_ot),
      jaspNg::jasp_col("PI_UL", "UL", "number", overtitle = pi_ot)
    ))
  }
  if (show_details) mcols[[length(mcols) + 1L]] <- jaspNg::jasp_col("p", "p, two tailed", "pvalue")
  if (identical(opts$random_effects, "compare") || show_details) {
    mcols <- c(mcols, list(
      jaspNg::jasp_col("FE_CI_width", "FE CI length", "number"),
      jaspNg::jasp_col("RE_CI_width", "RE CI length", "number")
    ))
  }
  if (identical(opts$random_effects, "compare")) {
    mcols <- c(mcols, list(
      jaspNg::jasp_col("FE_effect_size", "FE effect size", "number"),
      jaspNg::jasp_col("RE_effect_size", "RE effect size", "number")
    ))
  }
  if (show_details && identical(effect_size_kind, "r")) {
    mcols[[length(mcols) + 1L]] <- jaspNg::jasp_col("z", "Z_r", "number")
  }
  .emit_df_table(report, "es_metaTable", "Meta-Analytic Effect Sizes", mcols, meta_df, footnotes = fns$meta)

  # 3. Effect Size Heterogeneity (es_heterogeneityTable)
  hcols <- list(jaspNg::jasp_col("measure_fmt", "Measure", "string", combine_above = TRUE))
  if (isTRUE(has_moderator)) {
    hcols[[length(hcols) + 1L]] <- jaspNg::jasp_col("moderator_level", "Level", "string", combine_above = TRUE)
  }
  hcols <- c(hcols, list(
    jaspNg::jasp_col("estimate", "Estimate", "number"),
    jaspNg::jasp_col("LL", "LL", "number", overtitle = ci_ot),
    jaspNg::jasp_col("UL", "UL", "number", overtitle = ci_ot)
  ))
  .emit_df_table(report, "es_heterogeneityTable", "Effect Size Heterogeneity", hcols, het_df)

  # 4. Moderator Analysis (es_meta_differenceTable)
  if (isTRUE(has_moderator) && !is.null(diff_df)) {
    dcols <- list(
      jaspNg::jasp_col("effect_label", "Effect", "string", combine_above = TRUE),
      jaspNg::jasp_col("moderator_variable_name", "Moderator", "string", combine_above = TRUE),
      jaspNg::jasp_col("moderator_level", "Level", "string"),
      jaspNg::jasp_col("effect_size", e_title, "number"),
      jaspNg::jasp_col("LL", "LL", "number", overtitle = ci_ot),
      jaspNg::jasp_col("UL", "UL", "number", overtitle = ci_ot)
    )
    if (show_details) {
      dcols <- c(dcols, list(
        jaspNg::jasp_col("SE", "SE", "number"),
        jaspNg::jasp_col("p", "p, two tailed", "pvalue")
      ))
    }
    if (show_details && identical(effect_size_kind, "r")) {
      dcols[[length(dcols) + 1L]] <- jaspNg::jasp_col("z", "Z_r", "number")
    }
    .emit_df_table(report, "es_meta_differenceTable", "Moderator Analysis", dcols, diff_df, footnotes = fns$meta)
  }

  # 5. Forest Plot (native VL6 via jaspGraphsNg)
  eff_axis_lbl <- paste0(e_title, ": ", as.character(meta_df$effect_label[1L]))
  fspec <- .plot_meta_forest(
    raw_df, meta_df, diff_df,
    effect_title  = eff_axis_lbl,
    opts          = opts,
    has_moderator = isTRUE(has_moderator)
  )
  if (!is.null(fspec)) {
    report$plot("forest_plot", "Forest Plot", fspec)
  }
}

.validate_meta_moderator <- function(df, s_mod, num_safe_cols) {
  lvls <- levels(df[[s_mod]])
  if (length(lvls) < 2L) {
    jaspNg::jasp_validation_error("Moderator variable must have at least 2 levels.", option = "moderator")
  }
  for (lv in lvls) {
    sub <- df[!is.na(df[[s_mod]]) & as.character(df[[s_mod]]) == lv, num_safe_cols, drop = FALSE]
    if (sum(stats::complete.cases(sub)) < 2L) {
      jaspNg::jasp_validation_error(sprintf("Moderator level '%s' must have at least 2 valid studies.", lv), option = "moderator")
    }
  }
}

# ==============================================================================
# 1. jasp_meta_mean
# ==============================================================================

step_meta_mean <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, switch_mode, means_col, sds_col, ns_col,
                                                                    labels_col, mod_col, effect_label,
                                                                    reference_mean, reported_effect_size,
                                                                    is_re, conf_level) {
  from_raw <- identical(switch_mode, "from_raw")
  num_cols <- if (from_raw) c(means_col, sds_col, ns_col) else c(means_col, ns_col)
  fac_cols <- c(
    if (!is.null(labels_col) && nzchar(labels_col)) labels_col else character(0),
    if (!is.null(mod_col) && nzchar(mod_col)) mod_col else character(0)
  )
  prep <- .prepare_safe_df(view, num_cols = num_cols, fac_cols = fac_cols)
  am <- prep$alias_map
  s_m <- unname(am$to_safe[[means_col]])
  s_n <- unname(am$to_safe[[ns_col]])
  s_s <- if (from_raw) unname(am$to_safe[[sds_col]]) else NULL
  s_lbl <- if (!is.null(labels_col) && nzchar(labels_col)) unname(am$to_safe[[labels_col]]) else NULL
  s_mod <- if (!is.null(mod_col) && nzchar(mod_col)) unname(am$to_safe[[mod_col]]) else NULL

  n_vals <- prep$df[[s_n]]
  if (sum(is.finite(n_vals)) < 2L || any(n_vals[is.finite(n_vals)] < 3)) {
    jaspNg::jasp_validation_error("Sample sizes must be >= 3 with at least 2 studies.", option = "ns")
  }
  if (from_raw) {
    sd_vals <- prep$df[[s_s]]
    if (any(sd_vals[is.finite(sd_vals)] <= 0)) {
      jaspNg::jasp_validation_error("Standard deviations must be positive.", option = "sds")
    }
  }
  if (!is.null(s_mod)) {
    .validate_meta_moderator(prep$df, s_mod, if (from_raw) c(s_m, s_s, s_n) else c(s_m, s_n))
  }

  args <- list(
    data           = prep$df,
    effect_label   = effect_label,
    conf_level     = conf_level,
    random_effects = is_re
  )
  if (from_raw) {
    args$means <- s_m
    args$sds <- s_s
    args$ns <- s_n
    args$reported_effect_size <- reported_effect_size
    if (!is.null(reference_mean) && is.finite(reference_mean)) {
      args$reference_mean <- reference_mean
    }
    fn <- esci::meta_mean
  } else {
    args$ds <- s_m
    args$ns <- s_n
    fn <- esci::meta_d1
  }
  if (!is.null(s_lbl)) args$labels <- s_lbl
  if (!is.null(s_mod)) args$moderator <- s_mod

  est <- .call_esci(fn, args, context = "ESCI Meta-Analysis: Means")
  list(estimate = .postprocess_meta_estimate(est, !is.null(s_mod)), alias_map = am)
}

#' ESCI Meta-Analysis: Means (`jasp_meta_mean`).
#' @export
jasp_meta_mean <- jaspNg::jasp_analysis(
  "jasp_meta_mean",
  options    = MetaMeanOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  from_raw <- identical(opts$switch, "from_raw")
  req_cols <- if (from_raw) c(opts$means, opts$sds, opts$ns) else c(opts$means, opts$ns)
  if (any(vapply(req_cols, function(x) is.null(x) || !nzchar(x), logical(1L))) || !.has_cols(data, req_cols)) {
    return(report)
  }
  has_mod <- !is.null(opts$moderator) && nzchar(opts$moderator) && .has_cols(data, opts$moderator)
  has_lbl <- !is.null(opts$labels) && nzchar(opts$labels) && .has_cols(data, opts$labels)
  all_cols <- unique(c(req_cols, if (has_lbl) opts$labels, if (has_mod) opts$moderator))

  ref_m <- if (from_raw) .numeric_fix(opts$reference_mean, NULL) else NULL
  eff_lbl <- .text_fix(opts$effect_label, "My effect")
  is_re <- opts$random_effects %in% c("random_effects", "compare")

  fit <- step_meta_mean(
    data$select(all_cols), opts$switch, opts$means, opts$sds, opts$ns,
    if (has_lbl) opts$labels else NULL, if (has_mod) opts$moderator else NULL,
    eff_lbl, ref_m, opts$reported_effect_size, is_re, opts$conf_level
  )

  es_ov <- NULL
  if (from_raw && !is.null(ref_m) && identical(opts$reported_effect_size, "mean_difference")) {
    es_ov <- "M - M_Reference"
  }
  .emit_meta_outputs(
    report, fit$estimate, fit$alias_map, data, opts,
    effect_size_kind  = "mean",
    has_moderator     = has_mod,
    reference_mean    = ref_m,
    es_title_override = es_ov
  )
  report
}

# ==============================================================================
# 2. jasp_meta_mdiff_two
# ==============================================================================

step_meta_mdiff_two <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, switch_mode,
                                                                         rm_col, rs_col, rn_col,
                                                                         cm_col, cs_col, cn_col,
                                                                         r_col, labels_col, mod_col,
                                                                         effect_label, reported_effect_size,
                                                                         assume_equal_variance,
                                                                         is_re, conf_level) {
  from_raw <- identical(switch_mode, "from_raw")
  num_cols <- if (from_raw) {
    c(rm_col, rs_col, rn_col, cm_col, cs_col, cn_col)
  } else {
    c(rm_col, rn_col, cn_col)
  }
  if (!is.null(r_col) && nzchar(r_col)) num_cols <- c(num_cols, r_col)
  fac_cols <- c(
    if (!is.null(labels_col) && nzchar(labels_col)) labels_col else character(0),
    if (!is.null(mod_col) && nzchar(mod_col)) mod_col else character(0)
  )
  prep <- .prepare_safe_df(view, num_cols = num_cols, fac_cols = fac_cols)
  am <- prep$alias_map
  s_rm <- unname(am$to_safe[[rm_col]])
  s_rn <- unname(am$to_safe[[rn_col]])
  s_cn <- unname(am$to_safe[[cn_col]])
  s_rs <- if (from_raw) unname(am$to_safe[[rs_col]]) else NULL
  s_cm <- if (from_raw) unname(am$to_safe[[cm_col]]) else NULL
  s_cs <- if (from_raw) unname(am$to_safe[[cs_col]]) else NULL
  s_r <- if (!is.null(r_col) && nzchar(r_col)) unname(am$to_safe[[r_col]]) else NULL
  s_lbl <- if (!is.null(labels_col) && nzchar(labels_col)) unname(am$to_safe[[labels_col]]) else NULL
  s_mod <- if (!is.null(mod_col) && nzchar(mod_col)) unname(am$to_safe[[mod_col]]) else NULL

  if (any(prep$df[[s_rn]][is.finite(prep$df[[s_rn]])] < 3) || any(prep$df[[s_cn]][is.finite(prep$df[[s_cn]])] < 3)) {
    jaspNg::jasp_validation_error("All group sample sizes must be >= 3.")
  }
  if (!is.null(s_mod)) {
    .validate_meta_moderator(prep$df, s_mod, unname(am$to_safe[num_cols]))
  }

  args <- list(
    data                  = prep$df,
    effect_label          = effect_label,
    conf_level            = conf_level,
    assume_equal_variance = assume_equal_variance,
    random_effects        = is_re
  )
  if (from_raw) {
    args$reference_means <- s_rm
    args$reference_sds <- s_rs
    args$reference_ns <- s_rn
    args$comparison_means <- s_cm
    args$comparison_sds <- s_cs
    args$comparison_ns <- s_cn
    args$reported_effect_size <- reported_effect_size
    fn <- esci::meta_mdiff_two
  } else {
    args$ds <- s_rm
    args$reference_ns <- s_rn
    args$comparison_ns <- s_cn
    fn <- esci::meta_d2
  }
  if (!is.null(s_r)) args$r <- s_r
  if (!is.null(s_lbl)) args$labels <- s_lbl
  if (!is.null(s_mod)) args$moderator <- s_mod

  est <- .call_esci(fn, args, context = "ESCI Meta-Analysis: Difference in Means")
  list(estimate = .postprocess_meta_estimate(est, !is.null(s_mod)), alias_map = am)
}

#' ESCI Meta-Analysis: Difference in Means (`jasp_meta_mdiff_two`).
#' @export
jasp_meta_mdiff_two <- jaspNg::jasp_analysis(
  "jasp_meta_mdiff_two",
  options    = MetaMdiffTwoOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  from_raw <- identical(opts$switch, "from_raw")
  req_cols <- if (from_raw) {
    c(opts$reference_means, opts$reference_sds, opts$reference_ns,
      opts$comparison_means, opts$comparison_sds, opts$comparison_ns)
  } else {
    c(opts$reference_means, opts$reference_ns, opts$comparison_ns)
  }
  if (any(vapply(req_cols, function(x) is.null(x) || !nzchar(x), logical(1L))) || !.has_cols(data, req_cols)) {
    return(report)
  }
  has_r <- !is.null(opts$r) && nzchar(opts$r) && .has_cols(data, opts$r)
  has_lbl <- !is.null(opts$labels) && nzchar(opts$labels) && .has_cols(data, opts$labels)
  has_mod <- !is.null(opts$moderator) && nzchar(opts$moderator) && .has_cols(data, opts$moderator)
  all_cols <- unique(c(req_cols, if (has_r) opts$r, if (has_lbl) opts$labels, if (has_mod) opts$moderator))

  eff_lbl <- .text_fix(opts$effect_label, "My effect")
  is_re <- opts$random_effects %in% c("random_effects", "compare")

  fit <- step_meta_mdiff_two(
    data$select(all_cols), opts$switch,
    opts$reference_means, opts$reference_sds, opts$reference_ns,
    opts$comparison_means, opts$comparison_sds, opts$comparison_ns,
    if (has_r) opts$r else NULL,
    if (has_lbl) opts$labels else NULL,
    if (has_mod) opts$moderator else NULL,
    eff_lbl, opts$reported_effect_size, isTRUE(opts$assume_equal_variance),
    is_re, opts$conf_level
  )

  es_ov <- if (from_raw && identical(opts$reported_effect_size, "mean_difference")) "M_diff" else NULL
  .emit_meta_outputs(
    report, fit$estimate, fit$alias_map, data, opts,
    effect_size_kind  = "mdiff",
    has_moderator     = has_mod,
    es_title_override = es_ov,
    has_r_col         = has_r
  )
  report
}

# ==============================================================================
# 3. jasp_meta_r
# ==============================================================================

step_meta_r <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, rs_col, ns_col, labels_col, mod_col,
                                                                 effect_label, is_re, conf_level) {
  fac_cols <- c(
    if (!is.null(labels_col) && nzchar(labels_col)) labels_col else character(0),
    if (!is.null(mod_col) && nzchar(mod_col)) mod_col else character(0)
  )
  prep <- .prepare_safe_df(view, num_cols = c(rs_col, ns_col), fac_cols = fac_cols)
  am <- prep$alias_map
  s_rs <- unname(am$to_safe[[rs_col]])
  s_ns <- unname(am$to_safe[[ns_col]])
  s_lbl <- if (!is.null(labels_col) && nzchar(labels_col)) unname(am$to_safe[[labels_col]]) else NULL
  s_mod <- if (!is.null(mod_col) && nzchar(mod_col)) unname(am$to_safe[[mod_col]]) else NULL

  rv <- prep$df[[s_rs]]; nv <- prep$df[[s_ns]]
  if (any(nv[is.finite(nv)] < 3)) jaspNg::jasp_validation_error("All sample sizes must be >= 3.", option = "ns")
  if (any(rv[is.finite(rv)] < -1 | rv[is.finite(rv)] > 1)) jaspNg::jasp_validation_error("Correlations must lie in [-1, 1].", option = "rs")
  if (!is.null(s_mod)) .validate_meta_moderator(prep$df, s_mod, c(s_rs, s_ns))

  args <- list(
    data           = prep$df,
    rs             = s_rs,
    ns             = s_ns,
    effect_label   = effect_label,
    conf_level     = conf_level,
    random_effects = is_re
  )
  if (!is.null(s_lbl)) args$labels <- s_lbl
  if (!is.null(s_mod)) args$moderator <- s_mod

  est <- .call_esci(esci::meta_r, args, context = "ESCI Meta-Analysis: Correlations")
  list(estimate = .postprocess_meta_estimate(est, !is.null(s_mod)), alias_map = am)
}

#' ESCI Meta-Analysis: Correlations (`jasp_meta_r`).
#' @export
jasp_meta_r <- jaspNg::jasp_analysis(
  "jasp_meta_r",
  options    = MetaROptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  if (is.null(opts$rs) || !nzchar(opts$rs) || is.null(opts$ns) || !nzchar(opts$ns) ||
      !.has_cols(data, c(opts$rs, opts$ns))) {
    return(report)
  }
  has_lbl <- !is.null(opts$labels) && nzchar(opts$labels) && .has_cols(data, opts$labels)
  has_mod <- !is.null(opts$moderator) && nzchar(opts$moderator) && .has_cols(data, opts$moderator)
  all_cols <- unique(c(opts$rs, opts$ns, if (has_lbl) opts$labels, if (has_mod) opts$moderator))

  eff_lbl <- .text_fix(opts$effect_label, "My effect")
  is_re <- opts$random_effects %in% c("random_effects", "compare")

  fit <- step_meta_r(
    data$select(all_cols), opts$rs, opts$ns,
    if (has_lbl) opts$labels else NULL, if (has_mod) opts$moderator else NULL,
    eff_lbl, is_re, opts$conf_level
  )
  .emit_meta_outputs(report, fit$estimate, fit$alias_map, data, opts, effect_size_kind = "r", has_moderator = has_mod)
  report
}

# ==============================================================================
# 4. jasp_meta_proportion
# ==============================================================================

step_meta_proportion <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, cases_col, ns_col, labels_col, mod_col,
                                                                          effect_label, is_re, conf_level) {
  fac_cols <- c(
    if (!is.null(labels_col) && nzchar(labels_col)) labels_col else character(0),
    if (!is.null(mod_col) && nzchar(mod_col)) mod_col else character(0)
  )
  prep <- .prepare_safe_df(view, num_cols = c(cases_col, ns_col), fac_cols = fac_cols)
  am <- prep$alias_map
  s_c <- unname(am$to_safe[[cases_col]])
  s_n <- unname(am$to_safe[[ns_col]])
  s_lbl <- if (!is.null(labels_col) && nzchar(labels_col)) unname(am$to_safe[[labels_col]]) else NULL
  s_mod <- if (!is.null(mod_col) && nzchar(mod_col)) unname(am$to_safe[[mod_col]]) else NULL

  if (any(prep$df[[s_n]][is.finite(prep$df[[s_n]])] < 3)) jaspNg::jasp_validation_error("All sample sizes must be >= 3.", option = "ns")
  if (any(prep$df[[s_c]][is.finite(prep$df[[s_c]])] < 0)) jaspNg::jasp_validation_error("Cases must be non-negative.", option = "cases")
  if (!is.null(s_mod)) .validate_meta_moderator(prep$df, s_mod, c(s_c, s_n))

  args <- list(
    data           = prep$df,
    cases          = s_c,
    ns             = s_n,
    effect_label   = effect_label,
    conf_level     = conf_level,
    random_effects = is_re
  )
  if (!is.null(s_lbl)) args$labels <- s_lbl
  if (!is.null(s_mod)) args$moderator <- s_mod

  est <- .call_esci(esci::meta_proportion, args, context = "ESCI Meta-Analysis: Proportions")
  list(estimate = .postprocess_meta_estimate(est, !is.null(s_mod)), alias_map = am)
}

#' ESCI Meta-Analysis: Proportions (`jasp_meta_proportion`).
#' @export
jasp_meta_proportion <- jaspNg::jasp_analysis(
  "jasp_meta_proportion",
  options    = MetaProportionOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  if (is.null(opts$cases) || !nzchar(opts$cases) || is.null(opts$ns) || !nzchar(opts$ns) ||
      !.has_cols(data, c(opts$cases, opts$ns))) {
    return(report)
  }
  has_lbl <- !is.null(opts$labels) && nzchar(opts$labels) && .has_cols(data, opts$labels)
  has_mod <- !is.null(opts$moderator) && nzchar(opts$moderator) && .has_cols(data, opts$moderator)
  all_cols <- unique(c(opts$cases, opts$ns, if (has_lbl) opts$labels, if (has_mod) opts$moderator))

  eff_lbl <- .text_fix(opts$effect_label, "My effect")
  is_re <- opts$random_effects %in% c("random_effects", "compare")

  fit <- step_meta_proportion(
    data$select(all_cols), opts$cases, opts$ns,
    if (has_lbl) opts$labels else NULL, if (has_mod) opts$moderator else NULL,
    eff_lbl, is_re, opts$conf_level
  )
  .emit_meta_outputs(report, fit$estimate, fit$alias_map, data, opts, effect_size_kind = "proportion", has_moderator = has_mod)
  report
}

# ==============================================================================
# 5. jasp_meta_pdiff_two
# ==============================================================================

step_meta_pdiff_two <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, rc_col, rn_col, cc_col, cn_col,
                                                                         labels_col, mod_col, effect_label,
                                                                         reported_effect_size, is_re, conf_level) {
  fac_cols <- c(
    if (!is.null(labels_col) && nzchar(labels_col)) labels_col else character(0),
    if (!is.null(mod_col) && nzchar(mod_col)) mod_col else character(0)
  )
  num_cols <- c(rc_col, rn_col, cc_col, cn_col)
  prep <- .prepare_safe_df(view, num_cols = num_cols, fac_cols = fac_cols)
  am <- prep$alias_map
  s_rc <- unname(am$to_safe[[rc_col]])
  s_rn <- unname(am$to_safe[[rn_col]])
  s_cc <- unname(am$to_safe[[cc_col]])
  s_cn <- unname(am$to_safe[[cn_col]])
  s_lbl <- if (!is.null(labels_col) && nzchar(labels_col)) unname(am$to_safe[[labels_col]]) else NULL
  s_mod <- if (!is.null(mod_col) && nzchar(mod_col)) unname(am$to_safe[[mod_col]]) else NULL

  if (any(prep$df[[s_rn]][is.finite(prep$df[[s_rn]])] < 3) || any(prep$df[[s_cn]][is.finite(prep$df[[s_cn]])] < 3)) {
    jaspNg::jasp_validation_error("All group sample sizes must be >= 3.")
  }
  if (!is.null(s_mod)) .validate_meta_moderator(prep$df, s_mod, c(s_rc, s_rn, s_cc, s_cn))

  args <- list(
    data                 = prep$df,
    reference_cases      = s_rc,
    reference_ns         = s_rn,
    comparison_cases     = s_cc,
    comparison_ns        = s_cn,
    effect_label         = effect_label,
    reported_effect_size = reported_effect_size,
    conf_level           = conf_level,
    random_effects       = is_re
  )
  if (!is.null(s_lbl)) args$labels <- s_lbl
  if (!is.null(s_mod)) args$moderator <- s_mod

  est <- .call_esci(esci::meta_pdiff_two, args, context = "ESCI Meta-Analysis: Difference in Proportions")
  if (!is.null(est$raw_data) && is.data.frame(est$raw_data)) {
    est$raw_data$reference_P <- est$raw_data$reference_cases / est$raw_data$reference_N
    est$raw_data$comparison_P <- est$raw_data$comparison_cases / est$raw_data$comparison_N
  }
  list(estimate = .postprocess_meta_estimate(est, !is.null(s_mod)), alias_map = am)
}

#' ESCI Meta-Analysis: Difference in Proportions (`jasp_meta_pdiff_two`).
#' @export
jasp_meta_pdiff_two <- jaspNg::jasp_analysis(
  "jasp_meta_pdiff_two",
  options    = MetaPdiffTwoOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  req_cols <- c(opts$reference_cases, opts$reference_ns, opts$comparison_cases, opts$comparison_ns)
  if (any(vapply(req_cols, function(x) is.null(x) || !nzchar(x), logical(1L))) || !.has_cols(data, req_cols)) {
    return(report)
  }
  has_lbl <- !is.null(opts$labels) && nzchar(opts$labels) && .has_cols(data, opts$labels)
  has_mod <- !is.null(opts$moderator) && nzchar(opts$moderator) && .has_cols(data, opts$moderator)
  all_cols <- unique(c(req_cols, if (has_lbl) opts$labels, if (has_mod) opts$moderator))

  eff_lbl <- .text_fix(opts$effect_label, "My effect")
  is_re <- opts$random_effects %in% c("random_effects", "compare")

  fit <- step_meta_pdiff_two(
    data$select(all_cols),
    opts$reference_cases, opts$reference_ns, opts$comparison_cases, opts$comparison_ns,
    if (has_lbl) opts$labels else NULL, if (has_mod) opts$moderator else NULL,
    eff_lbl, opts$reported_effect_size, is_re, opts$conf_level
  )
  .emit_meta_outputs(report, fit$estimate, fit$alias_map, data, opts, effect_size_kind = "pdiff", has_moderator = has_mod)
  report
}
