# Shared infrastructure for jaspEsciNg:
# column checks, D11-safe alias bridging, HTML->Unicode cleaning,
# sandbox-guarded esci invocation, contrast parsing, plot data helpers,
# and canonical neo-v2 table builders across all 16 ESCI analyses.

`%||%` <- function(a, b) if (is.null(a)) b else a

.ESCI_ALIAS_PREFIX <- "jaspcol_"

#' Check whether all required column arguments are non-empty and present in `data`.
.has_req_cols <- function(data, ...) {
  items <- list(...)
  if (is.null(data) || length(items) == 0L) return(FALSE)
  avail <- data$columns
  if (length(avail) == 0L) return(FALSE)
  cols <- character(0)
  for (it in items) {
    if (is.null(it) || length(it) == 0L) return(FALSE)
    s <- as.character(it)
    if (any(is.na(s) | !nzchar(s))) return(FALSE)
    cols <- c(cols, s)
  }
  length(cols) > 0L && all(cols %in% avail)
}

#' Check whether a single optional column token is non-empty and present in `data`.
.has_opt_col <- function(data, col) {
  !is.null(data) && !is.null(col) && length(col) >= 1L &&
    !is.na(col[1L]) && nzchar(as.character(col)[1L]) &&
    (as.character(col)[1L] %in% data$columns)
}

#' Row-bind a list of data.frames, silently dropping `NULL` entries.
.rbind_dfs <- function(lst) {
  valid <- lst[!vapply(lst, is.null, logical(1L))]
  if (length(valid) == 0L) return(NULL)
  do.call(rbind, valid)
}

#' Assemble a flat list of `jasp_col()` definitions, dropping `NULL` entries.
.col_list <- function(...) {
  out <- list()
  for (it in list(...)) {
    if (is.null(it)) next
    if (is.list(it) && is.null(it$key)) {
      for (sub in it) if (!is.null(sub)) out[[length(out) + 1L]] <- sub
    } else {
      out[[length(out) + 1L]] <- it
    }
  }
  out
}

#' Safe display name lookup for a column token (decodes D11 `_end` tokens cleanly).
.col_display <- function(data, col) {
  if (is.null(col) || length(col) == 0L) return("")
  col_s <- as.character(col)[1L]
  if (is.na(col_s) || !nzchar(col_s)) return("")
  if (!is.null(data) && is.function(data[["display_name"]])) {
    out <- tryCatch(data$display_name(col_s), error = function(e) NULL)
    if (is.character(out) && length(out) >= 1L && !is.na(out[1L]) && nzchar(out[1L])) {
      return(out[1L])
    }
  }
  jaspNg::jasp_decode(col_s)
}

#' Mirror Classic `jasp_text_fix`: return `default` if empty, NA, or `"auto"`.
.text_fix <- function(val, default) {
  if (is.null(val) || length(val) == 0L) return(default)
  s <- trimws(as.character(val)[1L])
  if (is.na(s) || tolower(s) %in% c("", "auto")) default else s
}

#' Mirror Classic `jasp_numeric_fix`: parse finite numeric or return `default`.
.numeric_fix <- function(val, default = NULL) {
  if (is.null(val) || length(val) == 0L) return(default)
  if (is.numeric(val) && !is.logical(val)) {
    v <- as.numeric(val)[1L]
    return(if (is.finite(v)) v else default)
  }
  s <- trimws(as.character(val)[1L])
  if (is.na(s) || tolower(s) %in% c("", "auto", "na", "null")) return(default)
  v <- jaspNg::jasp_to_numeric(s)
  if (length(v) == 1L && is.finite(v)) v else default
}

#' Format CI / PI overtitle label cleanly (e.g., `"95% CI"`).
.ci_overtitle <- function(conf_level, suffix = "CI") {
  pct <- 100 * as.numeric(conf_level)[1L]
  if (abs(pct - round(pct)) < 1e-6) {
    sprintf("%d%% %s", as.integer(round(pct)), suffix)
  } else {
    sprintf("%.1f%% %s", pct, suffix)
  }
}

#' Convert Classic ESCI HTML tags & symbols to clean Unicode plain text for NEO tables.
.clean_html_text <- function(x) {
  if (is.null(x) || length(x) == 0L) return(character(0))
  s <- as.character(x)
  ok <- !is.na(s)
  if (!any(ok)) return(s)
  t <- s[ok]
  t <- gsub("&#120536;", "\u03c7", t, fixed = TRUE)
  t <- gsub("&#981;", "\u03c6", t, fixed = TRUE)
  t <- gsub("&lt;", "<", t, fixed = TRUE)
  t <- gsub("&gt;", ">", t, fixed = TRUE)
  t <- gsub("&amp;", "&", t, fixed = TRUE)
  t <- gsub("\u0370", "\u03c1", t, fixed = TRUE) # esci typo character -> rho
  t <- gsub("(?i)</?br\\s*/?>", " ", t, perl = TRUE)
  t <- gsub("(?i)<i>H</i><sub>0</sub>", "H\u2080", t, perl = TRUE)
  t <- gsub("H_0", "H\u2080", t, fixed = TRUE)
  t <- gsub("(?i)<sup>2</sup>", "\u00b2", t, perl = TRUE)
  t <- gsub("(?i)<sub>([^<]+)</sub>", "_\\1", t, perl = TRUE)
  t <- gsub("(?i)<sup>([^<]+)</sup>", "^\\1", t, perl = TRUE)
  t <- gsub("<[^>]+>", "", t, perl = TRUE)
  t <- trimws(gsub("[ \t]+", " ", t, perl = TRUE))
  s[ok] <- t
  s
}

#' Clean effect-size symbol label returned by `esci` (e.g., `Mean` -> `M`, `d_1.unbiased`).
.clean_es_label <- function(html_lbl, fallback = "Effect size") {
  if (is.null(html_lbl) || length(html_lbl) == 0L) return(fallback)
  s <- .clean_html_text(html_lbl[1L])
  if (is.na(s) || !nzchar(s)) return(fallback)
  s <- gsub("^Mean$", "M", s)
  s <- gsub("^Mean_diff$", "M_diff", s)
  gsub("_H$", "_h", s)
}

#' Format heterogeneity measure name cleanly with Unicode.
.format_het_measure <- function(measures) {
  vapply(as.character(measures), function(m) {
    switch(
      m,
      "tau^2"         = "\u03c4\u00b2",
      "tau"           = "\u03c4",
      "I^2(%)"        = "I\u00b2(%)",
      "H^2"           = "H\u00b2",
      "Diamond Ratio" = "Diamond Ratio",
      m
    )
  }, character(1L), USE.NAMES = FALSE)
}

#' Format proportion effect row label (`"P_Yes"`, `"Trt - Ctrl"` -> `"P(Yes): Trt - Ctrl"`).
.format_peffect_label <- function(case_label, effect) {
  if (max(length(case_label), length(effect)) == 0L) return(character(0))
  cl_clean <- trimws(sub("^P_\\s*", "", as.character(case_label), perl = TRUE))
  paste0("P(", cl_clean, "): ", as.character(effect))
}

#' Invoke an `esci` statistical engine function under sandbox guards (single-core,
#' leak-free null PDF device, quiet output/warning capture), translating errors
#' into structured `jaspNg::jasp_validation_error()`.
.call_esci <- function(fn, args, context = "ESCI computation") {
  jaspNg::jasp_with_sandbox_guards(
    tryCatch(
      do.call(fn, args),
      error = function(e) {
        jaspNg::jasp_validation_error(sprintf("%s failed: %s", context, conditionMessage(e)))
      }
    ),
    single_core       = TRUE,
    null_device       = TRUE,
    quiet             = TRUE,
    suppress_warnings = TRUE
  )
}

#' Decode safe column aliases across all character/factor columns of a data.frame.
.decode_df_aliases <- function(df, alias_map, data = NULL) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L) return(df)
  if (is.null(alias_map) || length(alias_map$to_orig) == 0L) return(df)
  out <- df
  for (cn in names(out)) {
    col <- out[[cn]]
    if (is.factor(col)) col <- as.character(col)
    if (is.character(col)) {
      out[[cn]] <- jaspNg::jasp_decode_aliases(col, alias_map, data = data)
    }
  }
  out
}

#' Decode safe column aliases inside an arbitrary text string or character vector.
.decode_text_aliases <- function(txt, alias_map, data = NULL) {
  if (is.null(txt) || length(txt) == 0L) return(txt)
  if (is.null(alias_map) || length(alias_map$to_orig) == 0L) return(as.character(txt))
  jaspNg::jasp_decode_aliases(as.character(txt), alias_map, data = data)
}

#' Strip raw lm payloads and enclosing formula environments from an `esci` estimate
#' before returning from a cached `jasp_step()`.
.strip_esci_for_cas <- function(est) {
  if (is.null(est) || !is.list(est)) return(est)
  out <- est
  if (!is.null(out$properties) && is.list(out$properties)) {
    if (!is.null(out$properties$lm)) out$properties$lm <- NULL
    if (!is.null(out$properties$chi_square) && is.list(out$properties$chi_square)) {
      cs <- out$properties$chi_square
      out$properties$chi_square <- list(
        observed  = as.matrix(cs$observed),
        expected  = as.matrix(cs$expected),
        statistic = as.numeric(cs$statistic),
        parameter = as.numeric(cs$parameter),
        p.value   = as.numeric(cs$p.value)
      )
    }
  }
  jaspNg::jasp_strip_model_env(out)
}

#' Prepare a projected data.frame from a `jasp_dataset_view` with safe aliases,
#' clean numeric coercion (`jasp_to_numeric`), and canonical factor ordering
#' (`jasp_to_factor` / `jasp_factor_levels`).
.prepare_safe_df <- function(view, num_cols = character(0), fac_cols = character(0),
                             include_row_id = FALSE) {
  num_cols <- unique(as.character(num_cols[!is.na(num_cols) & nzchar(num_cols)]))
  fac_cols <- unique(as.character(fac_cols[!is.na(fac_cols) & nzchar(fac_cols)]))
  alias_map <- jaspNg::jasp_alias_map(unique(c(num_cols, fac_cols)), prefix = .ESCI_ALIAS_PREFIX)

  df <- jaspNg::jasp_rename_to_safe(
    view$to_data_frame(include_row_id = isTRUE(include_row_id)),
    alias_map
  )

  for (orig_c in num_cols) {
    sc <- unname(alias_map$to_safe[[orig_c]])
    if (!is.null(sc) && sc %in% names(df)) {
      df[[sc]] <- jaspNg::jasp_to_numeric(df[[sc]])
    }
  }

  fac_levels <- list()
  for (orig_c in fac_cols) {
    sc <- unname(alias_map$to_safe[[orig_c]])
    if (!is.null(sc) && sc %in% names(df)) {
      lvls <- jaspNg::jasp_factor_levels(df[[sc]])
      df[[sc]] <- jaspNg::jasp_to_factor(df[[sc]], levels = lvls)
      fac_levels[[orig_c]] <- lvls
    }
  }

  list(df = df, alias_map = alias_map, fac_levels = fac_levels)
}

#' Emit a strict `neo-v2` TableNode from a data.frame via `jaspNg` cell helpers
#' and `jasp_df_to_rows()`, stripping raw HTML from string cells and footnotes.
.emit_df_table <- function(report, id, title, columns, df, footnotes = NULL, export = NULL) {
  rows <- list()
  if (!is.null(df) && is.data.frame(df) && nrow(df) > 0L) {
    n <- nrow(df)
    out_cols <- vector("list", length(columns))
    names(out_cols) <- vapply(columns, function(c) c$key, character(1L))
    for (i in seq_along(columns)) {
      k <- columns[[i]]$key
      t <- columns[[i]]$type
      if (!(k %in% names(df))) {
        out_cols[[i]] <- rep(NA, n)
        next
      }
      col <- df[[k]]
      if (is.factor(col)) col <- as.character(col)
      out_cols[[i]] <- if (identical(t, "int")) {
        v <- jaspNg::jasp_cell_int(col)
        if (is.null(v)) rep(NA_integer_, n) else v
      } else if (t %in% c("number", "pvalue", "percent")) {
        v <- jaspNg::jasp_cell_num(col)
        if (is.null(v)) rep(NA_real_, n) else v
      } else if (identical(t, "boolean")) {
        v <- as.logical(col)
        v[is.na(v)] <- FALSE
        v
      } else {
        .clean_html_text(as.character(col))
      }
    }
    out_df <- structure(out_cols, class = "data.frame", row.names = .set_row_names(n))
    rows <- jaspNg::jasp_df_to_rows(out_df)
  }

  fn_clean <- if (!is.null(footnotes) && length(footnotes) > 0L) {
    if (is.list(footnotes)) {
      lapply(footnotes, function(x) if (is.character(x)) .clean_html_text(x) else x)
    } else {
      .clean_html_text(as.character(footnotes))
    }
  } else {
    NULL
  }

  report$table(id = id, title = title, columns = columns, rows = rows, footnotes = fn_clean, export = export)
}

#' Emit Classic ESCI sample-summary-data callout when `summary_dirty` is FALSE.
.emit_summary_dirty_callout <- function(report, summary_dirty) {
  if (!isTRUE(summary_dirty)) {
    report$callout(
      id      = "summary_replace",
      content = "For summary data analysis, sample data has been provided. Enter your own values.",
      level   = "info",
      title   = "Summary data: Replace sample data with your own values."
    )
  }
}

#' Format a `p`-value string matching Classic ESCI `esci_pvalr`.
.esci_pvalr <- function(p, sig_limit = 0.001, digits = 3L) {
  if (is.null(p) || is.na(p) || !is.finite(p)) return("")
  if (p < sig_limit) return(sprintf("< %s", format(sig_limit, scientific = FALSE)))
  if (p > 0.1) return(sprintf("%.2f", p))
  sprintf(paste0("%.", digits, "f"), p)
}

#' Validate comma-separated contrast labels (exact port of Classic `jamovi_check_contrast`).
.check_contrast_labels <- function(labels_str, valid_levels, level_source, group_type,
                                   sequential = FALSE) {
  s <- if (is.null(labels_str)) "" else trimws(as.character(labels_str)[1L])
  lvl_txt <- paste(valid_levels, collapse = ", ")
  if (nzchar(s)) {
    parts <- trimws(strsplit(s, ",", fixed = TRUE)[[1L]])
    parts <- parts[nzchar(parts)]
    bad <- parts[!(parts %in% valid_levels)]
    if (length(bad) > 0L) {
      err <- sprintf(
        "%s error: The group '%s' does not exist in %s. Group labels in %s are: %s. Use commas to separate labels.",
        group_type, bad[1L], level_source, level_source, lvl_txt
      )
      return(list(labels = NULL, ok = FALSE, error = err))
    }
    return(list(labels = parts, ok = TRUE, error = NULL))
  }
  err <- if (isTRUE(sequential)) {
    sprintf("%s subset: Do the same for this subset. No group can belong to both subsets.", group_type)
  } else {
    sprintf(
      "%s subset: Type one or more group labels, separated by commas, to form the %s subset. Group labels in %s are: %s.",
      group_type, group_type, level_source, lvl_txt
    )
  }
  list(labels = NULL, ok = FALSE, error = err)
}

#' Construct contrast weight vector summing to -1 on reference and +1 on comparison.
.create_contrast_vec <- function(reference, comparison) {
  stats::setNames(
    c(rep(-1 / length(reference), length(reference)), rep(1 / length(comparison), length(comparison))),
    c(reference, comparison)
  )
}

#' Format an `esci::test_*` data.frame cleanly for the Hypothesis Evaluation table.
.format_he_table_df <- function(df, is_pdiff = FALSE, is_2x2 = FALSE) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L) return(df)
  out <- df
  for (cn in intersect(c("rope_compare", "CI_compare", "null_decision", "conclusion"), names(out))) {
    out[[cn]] <- .clean_html_text(out[[cn]])
  }
  if (isTRUE(is_2x2) && nrow(out) >= 5L && "conclusion" %in% names(out)) {
    out$conclusion[5L] <- gsub("diff", "diffdiff", out$conclusion[5L], fixed = TRUE)
  }
  if (isTRUE(is_pdiff) && "case_label" %in% names(out) && "effect" %in% names(out)) {
    out$effect_plus <- .format_peffect_label(out$case_label, out$effect)
  }
  out
}

# ── Shared Estimation-Plot Data Extractors ────────────────────────────────────

#' Resolve null value and ROPE interval for estimation plots (handles `rope_units == "sd"`).
.resolve_he_bounds <- function(opts, sd_div = NULL) {
  if (!isTRUE(opts$evaluate_hypotheses)) return(list(null_value = NULL, rope = NULL))
  nv <- as.numeric(opts$null_value)
  rope <- NULL
  if (isTRUE(opts$null_boundary > 0)) {
    b <- as.numeric(opts$null_boundary)
    if (identical(opts$rope_units, "sd") && !is.null(sd_div) && is.finite(sd_div)) b <- b * sd_div
    rope <- c(nv - b, nv + b)
  }
  list(null_value = nv, rope = rope)
}

#' Build `groups_info` list from an overview data.frame (ordered optionally by `order`).
.groups_info_from_overview <- function(ov_df, label_col, is_mean = TRUE, order = NULL) {
  rows <- if (!is.null(order)) {
    lapply(as.character(order), function(lbl) {
      ov_df[as.character(ov_df[[label_col]]) == lbl, , drop = FALSE][1L, , drop = FALSE]
    })
  } else {
    lapply(seq_len(nrow(ov_df)), function(r) ov_df[r, , drop = FALSE])
  }
  lapply(rows, function(rr) {
    list(
      label = as.character(rr[[label_col]]),
      est   = if (is_mean) rr$mean else rr$median,
      ll    = if (is_mean) rr$mean_LL else rr$median_LL,
      ul    = if (is_mean) rr$mean_UL else rr$median_UL,
      se    = if (is_mean) rr$mean_SE else rr$median_SE,
      df    = if (is_mean) rr$df else NULL
    )
  })
}

#' Build `groups_info` list directly from `Reference`/`Comparison` rows of a difference table.
.groups_info_from_diff_df <- function(diff_df) {
  lapply(c("Reference", "Comparison"), function(tp) {
    rr <- diff_df[diff_df$type == tp, , drop = FALSE][1L, , drop = FALSE]
    list(label = as.character(rr$effect), est = rr$effect_size, ll = rr$LL, ul = rr$UL, se = NULL, df = NULL)
  })
}

#' Build `diff_info` list from a Reference/Comparison/Difference table.
.diff_info_from_df <- function(diff_df, opts, simple_label = "Difference",
                               include_se = TRUE, include_df = TRUE) {
  ref_row  <- diff_df[diff_df$type == "Reference",  , drop = FALSE][1L, , drop = FALSE]
  comp_row <- diff_df[diff_df$type == "Comparison", , drop = FALSE][1L, , drop = FALSE]
  diff_row <- diff_df[diff_df$type == "Difference", , drop = FALSE][1L, , drop = FALSE]
  list(
    label    = if (isTRUE(opts$simple_contrast_labels)) simple_label else as.character(diff_row$effect),
    est      = diff_row$effect_size,
    ll       = diff_row$LL,
    ul       = diff_row$UL,
    se       = if (isTRUE(include_se) && "SE" %in% names(diff_row)) diff_row$SE else NULL,
    df       = if (isTRUE(include_df) && "df" %in% names(diff_row)) diff_row$df else NULL,
    ref_est  = ref_row$effect_size,
    comp_est = comp_row$effect_size
  )
}

#' Emit a single- or multi-outcome estimation plot with a clean D11-safe ID.
.emit_est_plot <- function(report, spec, prefix, idx, label, total_n) {
  if (is.null(spec)) return(invisible(NULL))
  pid <- jaspNg::jasp_safe_slug_id(prefix, label, idx)
  ptitle <- if (total_n == 1L) "Estimation Figure" else paste0("Estimation Figure - ", label)
  report$plot(pid, ptitle, spec)
}

# ── Canonical Shared Table Emitters ───────────────────────────────────────────

#' Emit Means/Medians/Correlation/2x2 Overview table.
.emit_means_overview_table <- function(report, df, opts, from_raw = TRUE,
                                       levels_n = 1L, paired = FALSE,
                                       is_complex = FALSE, is_mixed = FALSE,
                                       grp_title = "Grouping variable",
                                       grp_cols = NULL,
                                       effect_size = "mean", assume_equal_variance = TRUE,
                                       show_calculations = FALSE,
                                       has_reference_labels = FALSE,
                                       extra_footnotes = NULL) {
  ci_ot <- .ci_overtitle(opts$conf_level)
  show_details <- isTRUE(opts$show_details)
  aev <- isTRUE(assume_equal_variance) || isTRUE(is_mixed)
  is_mean_es <- effect_size %in% c("mean", "mean_difference", "r")
  is_med_es  <- effect_size %in% c("median", "median_difference", "r")
  has_df_col <- function(nms) is.null(df) || all(nms %in% names(df))

  g_col_defs <- if (!is.null(grp_cols)) {
    lapply(grp_cols, function(gc) jaspNg::jasp_col(gc[1L], gc[2L], "string"))
  } else if (levels_n > 1L) {
    list(jaspNg::jasp_col("grouping_variable_level", grp_title, "string", combine_above = TRUE))
  } else NULL

  n_lbl <- if (effect_size %in% c("mean_difference", "median_difference") ||
               (effect_size == "r" && levels_n > 1L)) "n" else "N"

  cols <- .col_list(
    jaspNg::jasp_col("outcome_variable_name", "Outcome variable", "string", combine_above = TRUE),
    g_col_defs,
    if (is_mean_es) list(
      jaspNg::jasp_col("mean", "M", "number"),
      jaspNg::jasp_col("mean_LL", "LL", "number", overtitle = ci_ot),
      jaspNg::jasp_col("mean_UL", "UL", "number", overtitle = ci_ot),
      if (show_details) jaspNg::jasp_col("moe", "MoE", "number"),
      if (show_details) jaspNg::jasp_col("mean_SE", "SE_Mean", "number"),
      if (from_raw && effect_size != "r" && has_df_col("median")) jaspNg::jasp_col("median", "Mdn", "number")
    ),
    if (is_med_es) list(
      jaspNg::jasp_col("median", "Mdn", "number"),
      if (!(effect_size == "r" && !show_details)) jaspNg::jasp_col("median_LL", "LL", "number", overtitle = ci_ot),
      if (!(effect_size == "r" && !show_details)) jaspNg::jasp_col("median_UL", "UL", "number", overtitle = ci_ot),
      if (show_details) jaspNg::jasp_col("median_SE", "SE_Median", "number"),
      if (effect_size != "r") jaspNg::jasp_col("mean", "M", "number")
    ),
    jaspNg::jasp_col("sd", "s", "number"),
    if (show_details && from_raw && has_df_col(c("min", "max", "q1", "q3"))) list(
      jaspNg::jasp_col("min", "Minimum", "number"),
      jaspNg::jasp_col("max", "Maximum", "number"),
      jaspNg::jasp_col("q1", "25th", "number", overtitle = "Percentile"),
      jaspNg::jasp_col("q3", "75th", "number", overtitle = "Percentile")
    ),
    if (!paired) jaspNg::jasp_col("n", n_lbl, "int"),
    if (!paired && from_raw && !is_complex) jaspNg::jasp_col("missing", "Missing", "int"),
    if (show_details && effect_size %in% c("mean", "mean_difference")) {
      jaspNg::jasp_col("df", "df", if (aev) "int" else "number")
    } else if (show_details && effect_size == "r") {
      jaspNg::jasp_col("df", "df", "int")
    },
    if (effect_size == "mean_difference" && !is_mixed && isTRUE(assume_equal_variance) &&
        !isTRUE(has_reference_labels) && !is.null(df) && "s_pooled" %in% names(df)) {
      jaspNg::jasp_col("s_pooled", "s_p", "number")
    },
    if (isTRUE(show_calculations) && effect_size == "mean") list(
      jaspNg::jasp_col("t_multiplier", "t", "number", overtitle = "Calculation component"),
      jaspNg::jasp_col("s_component", "Variability", "number", overtitle = "Calculation component"),
      jaspNg::jasp_col("n_component", "Sample size", "number", overtitle = "Calculation component")
    )
  )

  fns <- character(0)
  if (effect_size == "mean_difference" && !paired && !is_mixed) {
    fns <- c(fns, if (isTRUE(assume_equal_variance)) {
      "Variances are assumed equal, so s_p was used to calculate each CI."
    } else {
      "Variances are not assumed equal, and so the CI was calculated separately for each mean."
    })
  }
  if (!is.null(extra_footnotes)) fns <- c(fns, as.character(extra_footnotes))

  .emit_df_table(report, "overviewTable", "Overview", cols, df, footnotes = fns)
}

#' Emit Mean Difference / Median Difference table.
.emit_m_difference_table <- function(report, df, opts, is_mean = TRUE,
                                     paired = FALSE, is_complex = FALSE, is_mixed = FALSE,
                                     grp_title = "Grouping variable",
                                     assume_equal_variance = TRUE,
                                     show_calculations = FALSE,
                                     extra_footnotes = NULL) {
  ci_ot <- .ci_overtitle(opts$conf_level)
  show_details <- isTRUE(opts$show_details)
  aev <- isTRUE(assume_equal_variance) || isTRUE(is_mixed)
  eff_col <- if (is_complex) "effects_complex" else "effect"
  eff_lbl <- if (!is_complex && !paired) paste0(grp_title, " Effect") else "Effect"

  cols <- .col_list(
    if (!paired) jaspNg::jasp_col("outcome_variable_name", "Outcome variable", "string", combine_above = TRUE),
    if (is_complex) jaspNg::jasp_col("effect_type", "Effect type", "string", combine_above = TRUE),
    jaspNg::jasp_col(eff_col, eff_lbl, "string"),
    jaspNg::jasp_col("effect_size", if (is_mean) "M" else "Mdn", "number"),
    jaspNg::jasp_col("LL", "LL", "number", overtitle = ci_ot),
    jaspNg::jasp_col("UL", "UL", "number", overtitle = ci_ot),
    if (show_details && is_mean) jaspNg::jasp_col("moe", "MoE", "number"),
    if (show_details) jaspNg::jasp_col("SE", "SE", "number"),
    if (show_details && is_mean) jaspNg::jasp_col("df", "df", if (aev) "int" else "number"),
    if (isTRUE(show_calculations) && is_mean && (aev || paired)) list(
      jaspNg::jasp_col("t_multiplier", "t", "number", overtitle = "Calculation component"),
      jaspNg::jasp_col("s_component", "Variability", "number", overtitle = "Calculation component"),
      jaspNg::jasp_col("n_component", "Sample size", "number", overtitle = "Calculation component")
    ),
    if (is_complex && is_mean && show_details && aev && !is_mixed) jaspNg::jasp_col("s_component", "s_p", "number")
  )

  fns <- character(0)
  if (is_mean && !is_mixed && !paired) {
    fns <- c(fns, if (aev) {
      "Variances are assumed equal, so s_p was used to calculate each CI."
    } else {
      "Variances are not assumed equal, so the Welch method was used to calculate each CI on a difference."
    })
  }
  if (!is.null(extra_footnotes)) fns <- c(fns, as.character(extra_footnotes))

  .emit_df_table(report, "es_m_differenceTable", if (is_mean) "Mean Difference" else "Median Difference", cols, df, footnotes = fns)
}

#' Emit Standardized Mean Difference (Cohen's d) table.
.emit_smd_table <- function(report, df, opts, smd_props = NULL,
                            one_group = TRUE, is_paired = FALSE,
                            is_complex = FALSE, grp_title = "Grouping variable") {
  ci_ot <- .ci_overtitle(opts$conf_level)
  show_details <- isTRUE(opts$show_details)
  denom_lbl <- .clean_es_label(if (!is.null(smd_props)) smd_props$denominator_name_html else NULL, "s")
  es_lbl <- .clean_es_label(if (!is.null(smd_props)) smd_props$effect_size_name_html else NULL, "d")
  biased_lbl <- if (grepl("biased", es_lbl, fixed = TRUE)) es_lbl else paste0(es_lbl, ".biased")
  eff_col <- if (is_complex) "effects_complex" else "effect"
  eff_lbl <- if (!is_complex && !one_group && !is_paired) paste0(grp_title, " Effect") else "Effect"

  cols <- .col_list(
    if (!one_group && !is_paired) jaspNg::jasp_col("outcome_variable_name", "Outcome variable", "string", combine_above = TRUE),
    if (is_complex) jaspNg::jasp_col("effect_type", "Effect type", "string", combine_above = TRUE),
    jaspNg::jasp_col(eff_col, eff_lbl, "string"),
    if (one_group) list(
      jaspNg::jasp_col("mean", "M", "number"),
      jaspNg::jasp_col("reference_value", "Reference value", "number")
    ),
    jaspNg::jasp_col("numerator", if (one_group) "M - Reference" else "M_diff", "number", overtitle = "Numerator"),
    jaspNg::jasp_col("denominator", denom_lbl, "number", overtitle = "Standardizer"),
    jaspNg::jasp_col("effect_size", es_lbl, "number"),
    jaspNg::jasp_col("LL", "LL", "number", overtitle = ci_ot),
    jaspNg::jasp_col("UL", "UL", "number", overtitle = ci_ot),
    if (show_details) list(
      jaspNg::jasp_col("SE", "SE", "number"),
      jaspNg::jasp_col("df", "df", "int")
    ),
    jaspNg::jasp_col("d_biased", biased_lbl, "number")
  )

  fns <- if (!is.null(smd_props) && !is.null(smd_props$message_html) && nzchar(trimws(smd_props$message_html))) {
    smd_props$message_html
  } else NULL

  .emit_df_table(report, "smdTable", "Standardized Mean Difference", cols, df, footnotes = fns)
}

#' Emit Ratio of Means / Ratio of Medians table.
.emit_m_ratio_table <- function(report, df, opts, is_mean = TRUE,
                                levels = c("Reference", "Comparison"),
                                is_paired = FALSE, grp_title = "Grouping variable") {
  ci_ot <- .ci_overtitle(opts$conf_level)
  if (is.null(levels) || length(levels) < 2L) levels <- c("Reference", "Comparison")
  prefix <- if (is_mean) "M" else "Mdn"
  c_lbl <- sprintf("%s(%s)", prefix, levels[2L])
  r_lbl <- sprintf("%s(%s)", prefix, levels[1L])

  cols <- .col_list(
    if (!is_paired) jaspNg::jasp_col("outcome_variable_name", "Outcome variable", "string", combine_above = TRUE),
    jaspNg::jasp_col("effect", if (!is_paired) paste0(grp_title, " Effect") else "Effect", "string"),
    jaspNg::jasp_col(if (is_mean) "comparison_mean" else "comparison_median", c_lbl, "number"),
    jaspNg::jasp_col(if (is_mean) "reference_mean" else "reference_median", r_lbl, "number"),
    jaspNg::jasp_col("effect_size", paste0(c_lbl, " / ", r_lbl), "number"),
    jaspNg::jasp_col("LL", "LL", "number", overtitle = ci_ot),
    jaspNg::jasp_col("UL", "UL", "number", overtitle = ci_ot)
  )

  .emit_df_table(
    report, "es_m_ratioTable",
    if (is_mean) "Ratio of Means" else "Ratio of Medians",
    cols, df,
    footnotes = "This effect-size measure is appropriate only for true ratio scales."
  )
}

#' Emit Hypothesis Evaluation table across means, medians, correlations, and proportions.
.emit_he_table <- function(report, df, opts, kind = c("mean", "median", "r", "pdiff"),
                           show_outcome_variable = TRUE, is_complex = FALSE) {
  kind <- match.arg(kind)
  is_interval <- isTRUE(opts$null_boundary > 0)
  eff_col <- if (is_complex) "effects_complex" else if (kind == "pdiff") "effect_plus" else "effect"

  p_cols <- if (kind == "mean" && !is_interval) {
    list(
      jaspNg::jasp_col("t", "t", "number"),
      jaspNg::jasp_col("df", "df", "number"),
      jaspNg::jasp_col("p", "p, two tailed", "pvalue")
    )
  } else if (kind == "pdiff" && !is_interval) {
    list(
      jaspNg::jasp_col("t", "z", "number"),
      jaspNg::jasp_col("p", "p, two tailed", "pvalue")
    )
  } else if (kind == "r" && !is_interval) {
    list(jaspNg::jasp_col("p", "p, two tailed", "pvalue"))
  } else {
    list(jaspNg::jasp_col("p_result", "p, two tailed", "string"))
  }

  cols <- .col_list(
    if (isTRUE(show_outcome_variable) && (is.null(df) || "outcome_variable_name" %in% names(df))) {
      jaspNg::jasp_col("outcome_variable_name", "Outcome variable", "string", combine_above = is_complex)
    },
    if (is_complex) jaspNg::jasp_col("effect_type", "Effect type", "string", combine_above = TRUE),
    jaspNg::jasp_col(eff_col, "Effect", "string"),
    jaspNg::jasp_col(if (is_interval) "rope" else "null_words", "H\u2080", "string"),
    jaspNg::jasp_col("CI", "CI", "string"),
    jaspNg::jasp_col(if (is_interval) "rope_compare" else "CI_compare", "Compare CI with H\u2080", "string"),
    p_cols,
    if (!is_interval) jaspNg::jasp_col("null_decision", "H\u2080 decision", "string"),
    jaspNg::jasp_col("conclusion", "Conclusion", "string")
  )

  .emit_df_table(report, "heTable", "Hypothesis Evaluation", cols, df)
}
