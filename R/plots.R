# Native theme-free Vega-Lite v6 estimation, scatterplot, interaction, and forest plots
# built onto `jaspGraphsNg` (`vl_*`, `jg_build_label_expr`, `jg_beeswarm_offsets`,
# `jg_histogram_bin_edges`, `jg_multi_series_interval`, `jg_forest_plot`) and `jaspStatsNg`.

.vl_safe_domain <- function(vals, lo_override = NULL, hi_override = NULL,
                            pad_frac = 0.08, min_span = 1e-6) {
  v <- suppressWarnings(as.numeric(vals))
  v <- v[is.finite(v)]
  lo <- if (length(v) == 0L) 0.0 else min(v)
  hi <- if (length(v) == 0L) 1.0 else max(v)
  span <- hi - lo
  if (span < min_span) {
    pad <- max(min_span, abs(lo) * 0.1 + 0.5)
    lo <- lo - pad; hi <- hi + pad
  } else {
    lo <- lo - span * pad_frac; hi <- hi + span * pad_frac
  }
  if (!is.null(lo_override) && is.finite(lo_override)) lo <- as.numeric(lo_override)[1L]
  if (!is.null(hi_override) && is.finite(hi_override)) hi <- as.numeric(hi_override)[1L]
  if (hi <= lo) hi <- lo + 1.0
  c(lo, hi)
}

.vl_axis_obj <- function(title, tick_count = NULL, orient = NULL,
                         values = NULL, label_expr = NULL, grid = NULL,
                         label_limit = NULL) {
  tc <- if (!is.null(tick_count) && is.finite(tick_count) && tick_count >= 2) {
    as.integer(round(tick_count))
  } else NULL
  jaspGraphsNg::vl_axis(
    title      = title,
    values     = values,
    labelExpr  = label_expr,
    grid       = grid,
    orient     = orient,
    tickCount  = tc,
    labelLimit = label_limit
  )
}

.vl_group_color <- function(field, title, sort = NULL, range = NULL) {
  sc <- if (!is.null(range)) jaspGraphsNg::vl_scale(domain = sort, range = range) else NULL
  if (is.null(sc)) {
    jaspGraphsNg::vl_n(field, title = title, sort = sort, legend = jaspGraphsNg::vl_legend(title = title))
  } else {
    jaspGraphsNg::vl_n(field, title = title, sort = sort, scale = sc, legend = jaspGraphsNg::vl_legend(title = title))
  }
}

.vl_shared_color <- function(spec, active = TRUE) {
  if (!isTRUE(active)) return(spec)
  spec |>
    jaspGraphsNg::vl_resolve_scale(color = "shared") |>
    jaspGraphsNg::vl_resolve_legend(color = "shared")
}

.vl_points_layer <- function(df, x_enc, y_enc, tooltip, size = 32,
                             op_sel = 0.65, op_unsel = 0.15, op_plain = 0.55,
                             color_enc = NULL) {
  has_rid <- "_row_id" %in% names(df)
  chart <- jaspGraphsNg::vl_chart(df)
  if (has_rid) {
    chart |>
      jaspGraphsNg::vl_mark_circle(size = size, clip = TRUE) |>
      jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points()) |>
      jaspGraphsNg::vl_encode(
        x       = x_enc,
        y       = y_enc,
        color   = color_enc,
        opacity = jaspGraphsNg::vl_cond("jasp_select", op_sel, op_unsel),
        tooltip = tooltip
      )
  } else {
    chart |>
      jaspGraphsNg::vl_mark_circle(size = size, opacity = op_plain, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, color = color_enc, tooltip = tooltip)
  }
}

.vl_rope_null_layers <- function(x_dom, x_scale, x_axis, y_scale, y_axis,
                                 rope = NULL, null_value = NULL,
                                 scale_f = 1.0, opacity = 0.15, color = "#A40122") {
  out <- list()
  if (!is.null(rope) && length(rope) == 2L && is.finite(rope[1L]) && is.finite(rope[2L]) && rope[2L] > rope[1L]) {
    rope_df <- data.frame(x1 = x_dom[1L], x2 = x_dom[2L], y1 = rope[1L] / scale_f, y2 = rope[2L] / scale_f)
    out[[length(out) + 1L]] <- jaspGraphsNg::vl_chart(rope_df) |>
      jaspGraphsNg::vl_mark_rect(opacity = opacity, color = color, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x  = jaspGraphsNg::vl_q("x1", scale = x_scale, axis = x_axis),
        x2 = jaspGraphsNg::vl_field("x2"),
        y  = jaspGraphsNg::vl_q("y1", scale = y_scale, axis = y_axis),
        y2 = jaspGraphsNg::vl_field("y2")
      )
  }
  if (!is.null(null_value) && is.finite(null_value)) {
    out[[length(out) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(y0 = as.numeric(null_value)[1L] / scale_f)) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(5, 4), strokeWidth = 1.5, color = color, clip = TRUE) |>
      jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("y0", scale = y_scale, axis = y_axis))
  }
  out
}

.esci_jitter <- function(values, spread, layout = "random") {
  n <- length(values)
  if (n == 0L || !is.finite(spread) || spread <= 0) return(numeric(n))
  seed_val <- as.integer((n * 1000003 + floor(abs(sum(values)) * 1000)) %% 2147483647)
  if (is.na(seed_val) || seed_val <= 0L) seed_val <- 42L
  if (identical(layout, "swarm") && n > 1L) {
    return(jaspGraphsNg::jg_beeswarm_offsets(values, max_jitter = 0.5 * spread, seed = seed_val))
  }
  jaspNg::jasp_with_seed(seed_val, stats::runif(n, -0.5 * spread, 0.5 * spread))
}

.plausibility_curve_layer <- function(x_center, est, se, df = NULL,
                                      error_layout = "halfeye", error_scale = 0.25,
                                      y_dom = NULL, x_scale, x_axis, y_scale, y_axis,
                                      opacity = 0.25, group = NULL, col_enc = NULL) {
  if (identical(error_layout, "none") || is.null(se) || !is.finite(est) || !is.finite(se) || se <= 0) {
    return(NULL)
  }
  lo <- est - 3.5 * se; hi <- est + 3.5 * se
  if (!is.null(y_dom) && length(y_dom) == 2L) {
    if (is.finite(y_dom[1L])) lo <- max(lo, y_dom[1L])
    if (is.finite(y_dom[2L])) hi <- min(hi, y_dom[2L])
  }
  if (!is.finite(lo) || !is.finite(hi) || hi <= lo) return(NULL)

  ys <- seq(lo, hi, length.out = 71L)
  dens <- if (!is.null(df) && is.finite(df) && df > 0) {
    stats::dt((ys - est) / se, df = df)
  } else {
    stats::dnorm((ys - est) / se)
  }
  dmax <- max(dens)
  if (!is.finite(dmax) || dmax <= 0) return(NULL)
  norm_d <- (dens / dmax) * max(0.05, as.numeric(error_scale))

  cdf <- data.frame(
    y    = ys,
    x_lo = if (identical(error_layout, "eye")) x_center - 0.5 * norm_d else rep(x_center, length(ys)),
    x_hi = if (identical(error_layout, "eye")) x_center + 0.5 * norm_d else x_center + norm_d,
    stringsAsFactors = FALSE
  )
  if (!is.null(group)) cdf$group <- group

  jaspGraphsNg::vl_chart(cdf) |>
    jaspGraphsNg::vl_mark_area(orient = "horizontal", opacity = opacity, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x     = jaspGraphsNg::vl_q("x_lo", scale = x_scale, axis = x_axis),
      x2    = jaspGraphsNg::vl_field("x_hi"),
      y     = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis),
      color = col_enc
    )
}

.clamp_dim <- function(val, lo, hi, fallback) {
  v <- suppressWarnings(as.integer(val))
  if (length(v) != 1L || is.na(v)) v <- as.integer(fallback)
  max(as.integer(lo), min(as.integer(hi), v))
}

.resolve_percentile_cut <- function(arr, mark_percentile) {
  pct <- as.numeric(mark_percentile %||% 0)
  if (!is.finite(pct) || pct <= 0) return(NULL)
  if (pct > 1) pct <- pct / 100
  unname(stats::quantile(arr, probs = min(max(pct, 0), 1), names = FALSE))
}

# ── 1. Describe: Histogram & Stacked Dotplot ──────────────────────────────────

.plot_describe_histogram <- function(values, var_label, opts, mean_ci = NULL, median_ci = NULL) {
  arr <- as.numeric(values)
  arr <- arr[is.finite(arr)]
  if (length(arr) == 0L) return(NULL)

  n_bins <- max(2L, min(80L, as.integer(opts$histogram_bins %||% 12L)))
  edges <- tryCatch(
    as.numeric(jaspGraphsNg::jg_histogram_bin_edges(arr, bin_width_type = "manual", manual_bins = n_bins)$edges),
    error = function(e) seq(min(arr), max(arr), length.out = n_bins + 1L)
  )
  if (length(edges) < 2L || edges[length(edges)] <= edges[1L]) {
    edges <- seq(arr[1L] - 0.5, arr[1L] + 0.5, length.out = 3L)
  }
  k_bins <- length(edges) - 1L
  bins <- pmax(1L, pmin(k_bins, findInterval(arr, edges, left.open = TRUE, rightmost.closed = TRUE)))
  counts <- as.integer(tabulate(bins, nbins = k_bins))
  b_start <- as.numeric(edges[-length(edges)])
  b_end <- as.numeric(edges[-1L])
  mids <- 0.5 * (b_start + b_end)

  ms <- jaspStatsNg::js_safe_mean_and_std(arr)
  mean_v <- ms$mean
  sd_v <- if (is.finite(ms$sd)) ms$sd else 0.0
  med_v <- stats::median(arr)
  qs <- unname(stats::quantile(arr, probs = c(0.25, 0.75), names = FALSE))
  pct_cut <- .resolve_percentile_cut(arr, opts$mark_percentile)
  conf_lvl <- as.numeric(opts$conf_level %||% 0.95)
  if (!is.finite(conf_lvl) || conf_lvl <= 0 || conf_lvl >= 1) conf_lvl <- 0.95

  m_ci <- NULL
  if (!is.null(mean_ci) && length(mean_ci) == 2L && all(is.finite(as.numeric(mean_ci)))) {
    m_ci <- as.numeric(mean_ci)
  } else if (length(arr) > 1L && sd_v > 0) {
    t_c <- stats::qt(1.0 - (1.0 - conf_lvl) / 2.0, df = length(arr) - 1L)
    se_m <- sd_v / sqrt(length(arr))
    m_ci <- c(mean_v - t_c * se_m, mean_v + t_c * se_m)
  }
  mdn_ci <- if (!is.null(median_ci) && length(median_ci) == 2L && all(is.finite(as.numeric(median_ci)))) {
    as.numeric(median_ci)
  } else NULL

  hist_df <- data.frame(
    bin_start = b_start, bin_end = b_end, count = counts,
    region = if (!is.null(pct_cut)) ifelse(mids <= pct_cut, "Highlighted", "Regular") else "Regular",
    stringsAsFactors = FALSE
  )

  mark_mean <- isTRUE(opts$mark_mean)
  mark_median <- isTRUE(opts$mark_median)
  mark_sd <- isTRUE(opts$mark_sd) && sd_v > 0
  mark_quartiles <- isTRUE(opts$mark_quartiles)
  mark_z_lines <- isTRUE(opts$mark_z_lines) && sd_v > 0
  has_any_marker <- mark_mean || mark_median || mark_sd || mark_quartiles || mark_z_lines

  x_extent <- c(b_start[1L], b_end[length(b_end)])
  if (mark_z_lines) x_extent <- c(x_extent, mean_v - 3.0 * sd_v, mean_v + 3.0 * sd_v)
  if (mark_sd) x_extent <- c(x_extent, mean_v - sd_v, mean_v + sd_v)
  if (mark_mean && !is.null(m_ci)) x_extent <- c(x_extent, m_ci)
  if (mark_median && !is.null(mdn_ci)) x_extent <- c(x_extent, mdn_ci)

  x_dom <- .vl_safe_domain(
    x_extent,
    lo_override = .numeric_fix(opts$sp_xmin, NULL),
    hi_override = .numeric_fix(opts$sp_xmax, NULL),
    pad_frac = if (mark_z_lines) 0.085 else 0.05
  )

  # Dedicated non-overlapping vertical tiers above the tallest histogram bar
  bar_top <- max(1.0, as.numeric(max(counts)))
  unit <- bar_top * 0.085
  cursor_y <- bar_top
  y_mean_tier <- NULL; y_med_tier <- NULL
  y_z_line_top <- NULL; y_z_lbl <- NULL
  y_mean_lbl <- NULL; y_med_lbl <- NULL

  if (mark_mean || mark_sd) {
    cursor_y <- cursor_y + 0.95 * unit
    y_mean_tier <- cursor_y
  }
  if (mark_median || mark_quartiles) {
    cursor_y <- cursor_y + 1.15 * unit
    y_med_tier <- cursor_y
  }
  if (mark_z_lines) {
    y_z_line_top <- cursor_y + 0.55 * unit
    y_z_lbl <- y_z_line_top + 0.20 * unit
    cursor_y <- y_z_lbl + 0.85 * unit
  } else if (has_any_marker) {
    cursor_y <- cursor_y + 0.65 * unit
  }
  if (mark_mean) {
    y_mean_lbl <- cursor_y + 0.20 * unit
    cursor_y <- y_mean_lbl + 0.95 * unit
  }
  if (mark_median) {
    y_med_lbl <- cursor_y + 0.20 * unit
    cursor_y <- y_med_lbl + 0.95 * unit
  }

  y_max_auto <- if (has_any_marker) cursor_y + 0.55 * unit else max(1.0, bar_top * 1.15)
  y_dom <- .vl_safe_domain(
    c(0.0, y_max_auto),
    lo_override = .numeric_fix(opts$sp_ymin, 0.0),
    hi_override = .numeric_fix(opts$sp_ymax, NULL),
    pad_frac = 0.0
  )

  x_axis <- .vl_axis_obj(.text_fix(opts$sp_xlab, var_label), tick_count = .numeric_fix(opts$sp_xbreaks, NULL))
  y_axis <- .vl_axis_obj(.text_fix(opts$sp_ylab, "Frequency"), tick_count = .numeric_fix(opts$sp_ybreaks, NULL))
  x_scale <- jaspGraphsNg::vl_scale(domain = x_dom)
  y_scale <- jaspGraphsNg::vl_scale(domain = y_dom)
  col_enc <- if (!is.null(pct_cut)) {
    .vl_group_color("region", "Percentile", sort = c("Highlighted", "Regular"), range = c("#E20134", "#008DF9"))
  } else NULL

  bars <- jaspGraphsNg::vl_chart(hist_df) |>
    jaspGraphsNg::vl_mark_bar(clip = TRUE, opacity = 0.82) |>
    jaspGraphsNg::vl_encode(
      x     = jaspGraphsNg::vl_q("bin_start", bin = list(binned = TRUE), scale = x_scale, axis = x_axis),
      x2    = jaspGraphsNg::vl_field("bin_end"),
      y     = jaspGraphsNg::vl_q("count", scale = y_scale, axis = y_axis),
      color = col_enc,
      tooltip = list(
        jaspGraphsNg::vl_tooltip("bin_start:Q", title = "Bin start", format = ".3f"),
        jaspGraphsNg::vl_tooltip("bin_end:Q", title = "Bin end", format = ".3f"),
        jaspGraphsNg::vl_tooltip("count:Q", title = "Frequency")
      )
    )

  layers <- list(bars)
  ci_pct_str <- sprintf("%g%%", conf_lvl * 100.0)
  mean_col <- "#009E73"
  med_col <- "#D63384"

  # 1. z = -3..+3 dotted vertical lines (stop strictly below z-label row)
  if (mark_z_lines && !is.null(y_z_line_top) && !is.null(y_z_lbl)) {
    kz_all <- -3L:3L
    z_vals <- mean_v + kz_all * sd_v
    in_dom <- z_vals >= x_dom[1L] & z_vals <= x_dom[2L]
    if (any(in_dom)) {
      kz_keep <- kz_all[in_dom]
      z_lbls <- ifelse(kz_keep > 0L, sprintf("z = +%d", kz_keep), sprintf("z = %d", kz_keep))
      zdf <- data.frame(
        x_val = z_vals[in_dom],
        y0    = rep(0.0, length(kz_keep)),
        y1    = rep(y_z_line_top, length(kz_keep)),
        y_lbl = rep(y_z_lbl, length(kz_keep)),
        lbl   = z_lbls,
        stringsAsFactors = FALSE
      )
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(zdf) |>
        jaspGraphsNg::vl_mark_rule(strokeDash = c(2, 3), strokeWidth = 1.0, opacity = 0.55, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x  = jaspGraphsNg::vl_q("x_val", scale = x_scale, axis = x_axis),
          y  = jaspGraphsNg::vl_q("y0", scale = y_scale, axis = y_axis),
          y2 = jaspGraphsNg::vl_field("y1"),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("lbl:N", title = "Z-line"),
            jaspGraphsNg::vl_tooltip("x_val:Q", title = "Value", format = ".3f")
          )
        )
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(zdf) |>
        jaspGraphsNg::vl_mark_text(baseline = "bottom", align = "center", fontSize = 10, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x    = jaspGraphsNg::vl_q("x_val", scale = x_scale, axis = x_axis),
          y    = jaspGraphsNg::vl_q("y_lbl", scale = y_scale, axis = y_axis),
          text = jaspGraphsNg::vl_text("lbl")
        )
    }
  }

  # 2. Mean, ±1 SD, and Mean CI markers on dedicated teal tier
  if (!is.null(y_mean_tier)) {
    if (mark_sd) {
      sd_bar_df <- data.frame(x1 = mean_v - sd_v, x2 = mean_v + sd_v, y = y_mean_tier)
      sd_pts_df <- data.frame(x = c(mean_v - sd_v, mean_v + sd_v), y = c(y_mean_tier, y_mean_tier),
                              lbl = c("-1 SD", "+1 SD"), stringsAsFactors = FALSE)
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(sd_bar_df) |>
        jaspGraphsNg::vl_mark_rule(strokeWidth = 1.6, color = mean_col, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x  = jaspGraphsNg::vl_q("x1", scale = x_scale, axis = x_axis),
          x2 = jaspGraphsNg::vl_field("x2"),
          y  = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis)
        )
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(sd_pts_df) |>
        jaspGraphsNg::vl_mark_point(shape = "cross", size = 75, strokeWidth = 1.8, color = mean_col, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
          y = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("lbl:N", title = "Spread"),
            jaspGraphsNg::vl_tooltip("x:Q", title = "Value", format = ".3f")
          )
        )
    }
    if (mark_mean) {
      m_rule_df <- data.frame(x = mean_v, y0 = 0.0, y1 = y_mean_tier, lbl = sprintf("M = %.2f", mean_v), stringsAsFactors = FALSE)
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(m_rule_df) |>
        jaspGraphsNg::vl_mark_rule(strokeWidth = 2.0, color = mean_col, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x  = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
          y  = jaspGraphsNg::vl_q("y0", scale = y_scale, axis = y_axis),
          y2 = jaspGraphsNg::vl_field("y1"),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("lbl:N", title = "Mean"),
            jaspGraphsNg::vl_tooltip("x:Q", title = "Value", format = ".3f")
          )
        )
      if (!is.null(m_ci)) {
        mci_df <- data.frame(lo = m_ci[1L], hi = m_ci[2L], y = y_mean_tier)
        mtk_df <- data.frame(x = m_ci, y = c(y_mean_tier, y_mean_tier),
                             lbl = c(sprintf("M %s CI LL", ci_pct_str), sprintf("M %s CI UL", ci_pct_str)),
                             stringsAsFactors = FALSE)
        layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(mci_df) |>
          jaspGraphsNg::vl_mark_rule(strokeWidth = 3.6, color = mean_col, opacity = 0.9, clip = TRUE) |>
          jaspGraphsNg::vl_encode(
            x  = jaspGraphsNg::vl_q("lo", scale = x_scale, axis = x_axis),
            x2 = jaspGraphsNg::vl_field("hi"),
            y  = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis)
          )
        layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(mtk_df) |>
          jaspGraphsNg::vl_mark_tick(orient = "vertical", thickness = 1.8, size = 9, color = mean_col, clip = TRUE) |>
          jaspGraphsNg::vl_encode(
            x = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
            y = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis),
            tooltip = list(
              jaspGraphsNg::vl_tooltip("lbl:N", title = "Interval"),
              jaspGraphsNg::vl_tooltip("x:Q", title = "Value", format = ".3f")
            )
          )
      }
      m_pt_lbl <- if (!is.null(m_ci)) {
        sprintf("M = %.2f (%s CI [%.2f, %.2f])", mean_v, ci_pct_str, m_ci[1L], m_ci[2L])
      } else sprintf("M = %.2f", mean_v)
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(x = mean_v, y = y_mean_tier, lbl = m_pt_lbl, stringsAsFactors = FALSE)) |>
        jaspGraphsNg::vl_mark_point(shape = "triangle-up", filled = TRUE, size = 95, color = mean_col, strokeWidth = 1.0, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
          y = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis),
          tooltip = list(jaspGraphsNg::vl_tooltip("lbl:N", title = "Mean"))
        )
      if (!is.null(y_mean_lbl)) {
        layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(x = mean_v, y = y_mean_lbl, lbl = sprintf("M = %.2f", mean_v), stringsAsFactors = FALSE)) |>
          jaspGraphsNg::vl_mark_text(baseline = "bottom", align = "center", fontSize = 10.5, fontWeight = "bold", color = mean_col, clip = TRUE) |>
          jaspGraphsNg::vl_encode(
            x    = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
            y    = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis),
            text = jaspGraphsNg::vl_text("lbl")
          )
      }
    }
  }

  # 3. Median, Q1/Q3, and Median CI markers on dedicated magenta tier
  if (!is.null(y_med_tier)) {
    if (mark_quartiles) {
      q_df <- data.frame(x = qs, y0 = c(0.0, 0.0), y1 = c(y_med_tier, y_med_tier),
                         lbl = c("Q1 (25th)", "Q3 (75th)"), stringsAsFactors = FALSE)
      q_bar_df <- data.frame(x1 = qs[1L], x2 = qs[2L], y = y_med_tier)
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(q_df) |>
        jaspGraphsNg::vl_mark_rule(strokeWidth = 1.2, opacity = 0.65, color = med_col, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x  = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
          y  = jaspGraphsNg::vl_q("y0", scale = y_scale, axis = y_axis),
          y2 = jaspGraphsNg::vl_field("y1"),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("lbl:N", title = "Quartile"),
            jaspGraphsNg::vl_tooltip("x:Q", title = "Value", format = ".3f")
          )
        )
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(q_bar_df) |>
        jaspGraphsNg::vl_mark_rule(strokeWidth = 1.6, color = med_col, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x  = jaspGraphsNg::vl_q("x1", scale = x_scale, axis = x_axis),
          x2 = jaspGraphsNg::vl_field("x2"),
          y  = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis)
        )
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(q_df) |>
        jaspGraphsNg::vl_mark_point(shape = "diamond", filled = FALSE, stroke = med_col, strokeWidth = 2.0, size = 85, opacity = 1.0, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
          y = jaspGraphsNg::vl_q("y1", scale = y_scale, axis = y_axis),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("lbl:N", title = "Quartile"),
            jaspGraphsNg::vl_tooltip("x:Q", title = "Value", format = ".3f")
          )
        )
    }
    if (mark_median) {
      md_rule_df <- data.frame(x = med_v, y0 = 0.0, y1 = y_med_tier, lbl = sprintf("Mdn = %.2f", med_v), stringsAsFactors = FALSE)
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(md_rule_df) |>
        jaspGraphsNg::vl_mark_rule(strokeWidth = 2.0, color = med_col, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x  = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
          y  = jaspGraphsNg::vl_q("y0", scale = y_scale, axis = y_axis),
          y2 = jaspGraphsNg::vl_field("y1"),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("lbl:N", title = "Median"),
            jaspGraphsNg::vl_tooltip("x:Q", title = "Value", format = ".3f")
          )
        )
      if (!is.null(mdn_ci)) {
        mdci_df <- data.frame(lo = mdn_ci[1L], hi = mdn_ci[2L], y = y_med_tier)
        mdtk_df <- data.frame(x = mdn_ci, y = c(y_med_tier, y_med_tier),
                              lbl = c(sprintf("Mdn %s CI LL", ci_pct_str), sprintf("Mdn %s CI UL", ci_pct_str)),
                              stringsAsFactors = FALSE)
        layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(mdci_df) |>
          jaspGraphsNg::vl_mark_rule(strokeWidth = 3.6, color = med_col, opacity = 0.9, clip = TRUE) |>
          jaspGraphsNg::vl_encode(
            x  = jaspGraphsNg::vl_q("lo", scale = x_scale, axis = x_axis),
            x2 = jaspGraphsNg::vl_field("hi"),
            y  = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis)
          )
        layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(mdtk_df) |>
          jaspGraphsNg::vl_mark_tick(orient = "vertical", thickness = 1.8, size = 9, color = med_col, clip = TRUE) |>
          jaspGraphsNg::vl_encode(
            x = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
            y = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis),
            tooltip = list(
              jaspGraphsNg::vl_tooltip("lbl:N", title = "Interval"),
              jaspGraphsNg::vl_tooltip("x:Q", title = "Value", format = ".3f")
            )
          )
      }
      md_pt_lbl <- if (!is.null(mdn_ci)) {
        sprintf("Mdn = %.2f (%s CI [%.2f, %.2f])", med_v, ci_pct_str, mdn_ci[1L], mdn_ci[2L])
      } else sprintf("Mdn = %.2f", med_v)
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(x = med_v, y = y_med_tier, lbl = md_pt_lbl, stringsAsFactors = FALSE)) |>
        jaspGraphsNg::vl_mark_point(shape = "diamond", filled = TRUE, size = 95, color = med_col, strokeWidth = 1.0, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
          y = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis),
          tooltip = list(jaspGraphsNg::vl_tooltip("lbl:N", title = "Median"))
        )
      if (!is.null(y_med_lbl)) {
        layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(x = med_v, y = y_med_lbl, lbl = sprintf("Mdn = %.2f", med_v), stringsAsFactors = FALSE)) |>
          jaspGraphsNg::vl_mark_text(baseline = "bottom", align = "center", fontSize = 10.5, fontWeight = "bold", color = med_col, clip = TRUE) |>
          jaspGraphsNg::vl_encode(
            x    = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
            y    = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis),
            text = jaspGraphsNg::vl_text("lbl")
          )
      }
    }
  }

  spec <- jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(
      width  = .clamp_dim(opts$sp_plot_width, 260L, 900L, 520L),
      height = .clamp_dim(opts$sp_plot_height, 200L, 700L, 360L)
    ) |>
    .vl_shared_color(!is.null(pct_cut))
  list(spec = spec, x_dom = x_dom)
}

.plot_describe_dotplot <- function(values, row_ids, var_label, x_dom, opts) {
  arr <- as.numeric(values)
  ok <- is.finite(arr)
  vals <- arr[ok]
  if (length(vals) == 0L) return(NULL)
  rids <- if (!is.null(row_ids)) as.integer(row_ids[ok]) else NULL

  n_bins <- 30L
  edges <- seq(x_dom[1L], x_dom[2L] + 1e-12, length.out = n_bins + 1L)
  b_idx <- pmax(1L, pmin(n_bins, findInterval(vals, edges, rightmost.closed = TRUE)))
  stack_y <- stats::ave(seq_along(vals), b_idx, FUN = seq_along)

  pct_cut <- .resolve_percentile_cut(vals, opts$mark_percentile)
  df <- data.frame(x = vals, stack = as.numeric(stack_y), stringsAsFactors = FALSE)
  if (!is.null(pct_cut)) df$region <- ifelse(vals <= pct_cut, "Highlighted", "Regular")
  if (!is.null(rids)) df[["_row_id"]] <- rids

  x_axis <- .vl_axis_obj(.text_fix(opts$sp_xlab, var_label), tick_count = .numeric_fix(opts$sp_xbreaks, NULL))
  y_axis <- .vl_axis_obj("Count")
  x_scale <- jaspGraphsNg::vl_scale(domain = x_dom)
  y_scale <- jaspGraphsNg::vl_scale(domain = c(0.0, max(3.0, max(stack_y) + 1.5)))
  col_enc <- if (!is.null(pct_cut)) {
    .vl_group_color("region", "Percentile", sort = c("Highlighted", "Regular"), range = c("#E20134", "#008DF9"))
  } else NULL

  pts <- .vl_points_layer(
    df,
    x_enc = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
    y_enc = jaspGraphsNg::vl_q("stack", scale = y_scale, axis = y_axis),
    tooltip = list(jaspGraphsNg::vl_tooltip("x:Q", title = var_label, format = ".3f")),
    size = 45, op_sel = 0.9, op_unsel = 0.25, op_plain = 0.85,
    color_enc = col_enc
  )

  rx <- c(
    if (isTRUE(opts$mark_mean)) jaspStatsNg::js_safe_mean(vals),
    if (isTRUE(opts$mark_median)) stats::median(vals)
  )
  rule_layer <- if (length(rx) > 0L) {
    jaspGraphsNg::vl_chart(data.frame(x_val = rx)) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 3), strokeWidth = 1.5, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = jaspGraphsNg::vl_q("x_val", scale = x_scale, axis = x_axis))
  } else NULL

  jaspGraphsNg::vl_layer(list(pts, rule_layer)) |>
    jaspGraphsNg::vl_properties(
      width  = .clamp_dim(opts$sp_plot_width, 260L, 900L, 520L),
      height = .clamp_dim(round((opts$sp_plot_height %||% 400L) * 0.66), 160L, 500L, 240L)
    ) |>
    .vl_shared_color(!is.null(pct_cut))
}

# ── 2. Single-Group Estimation Plot (Means/Medians, Single r, Single P) ──────

.plot_single_estimation <- function(summaries, opts, raw_points = NULL,
                                    y_title = "Outcome", x_title = "",
                                    y_domain = NULL, rope = NULL, null_value = NULL,
                                    plot_possible_n = NULL,
                                    error_layout_override = NULL) {
  n_items <- length(summaries)
  if (n_items == 0L) return(NULL)
  labels <- vapply(summaries, function(s) as.character(s$label), character(1L))

  all_y <- c(
    unlist(lapply(summaries, function(s) as.numeric(c(s$est, s$ll, s$ul)))),
    if (!is.null(raw_points) && is.data.frame(raw_points) && nrow(raw_points) > 0L) as.numeric(raw_points$y),
    if (!is.null(null_value) && is.finite(null_value)) as.numeric(null_value),
    if (!is.null(rope) && length(rope) == 2L) as.numeric(rope)
  )

  ymin_ov <- .numeric_fix(opts$ymin, NULL)
  ymax_ov <- .numeric_fix(opts$ymax, NULL)
  y_dom <- if (!is.null(y_domain) && length(y_domain) == 2L) {
    c(ymin_ov %||% y_domain[1L], ymax_ov %||% y_domain[2L])
  } else {
    .vl_safe_domain(all_y, lo_override = ymin_ov, hi_override = ymax_ov)
  }

  eff_y <- .text_fix(opts$ylab, y_title)
  x_dom <- c(-0.6, max(0.6, as.numeric(n_items - 1L) + 0.7))
  x_axis <- .vl_axis_obj(
    .text_fix(opts$xlab, x_title),
    values     = seq.int(0L, n_items - 1L),
    label_expr = jaspGraphsNg::jg_build_label_expr(labels)
  )
  y_axis <- .vl_axis_obj(eff_y, tick_count = .numeric_fix(opts$ybreaks, NULL))
  x_scale <- jaspGraphsNg::vl_scale(domain = x_dom)
  y_scale <- jaspGraphsNg::vl_scale(domain = y_dom)

  data_layout <- opts$data_layout %||% "random"
  data_spread <- as.numeric(opts$data_spread %||% 0.25)
  error_layout <- error_layout_override %||% (opts$error_layout %||% "halfeye")
  error_scale <- as.numeric(opts$error_scale %||% 0.20)
  error_nudge <- as.numeric(opts$error_nudge %||% 0.30)

  layers <- list()
  if (!is.null(plot_possible_n) && is.finite(plot_possible_n) && plot_possible_n >= 1 && plot_possible_n <= 100) {
    poss_df <- data.frame(y_p = seq.int(0L, as.integer(plot_possible_n)) / as.numeric(plot_possible_n))
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(poss_df) |>
      jaspGraphsNg::vl_mark_rule(opacity = 0.18, strokeWidth = 0.7, clip = TRUE) |>
      jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("y_p", scale = y_scale, axis = y_axis))
  }
  layers <- c(layers, .vl_rope_null_layers(x_dom, x_scale, x_axis, y_scale, y_axis, rope = rope, null_value = null_value))

  has_raw <- !is.null(raw_points) && is.data.frame(raw_points) && nrow(raw_points) > 0L && !identical(data_layout, "none")
  nudge <- if (has_raw) error_nudge else 0.0

  if (has_raw) {
    has_rid <- "_row_id" %in% names(raw_points)
    r_parts <- lapply(seq_len(n_items), function(i) {
      sub <- raw_points[raw_points$group == labels[i] & is.finite(raw_points$y), , drop = FALSE]
      if (nrow(sub) == 0L) return(NULL)
      offs <- .esci_jitter(sub$y, min(0.35, data_spread), layout = data_layout)
      d <- data.frame(x = (i - 1L) - 0.5 * nudge + offs, y = as.numeric(sub$y), label = labels[i], stringsAsFactors = FALSE)
      if (has_rid) d[["_row_id"]] <- as.integer(sub[["_row_id"]])
      d
    })
    rdf <- .rbind_dfs(r_parts)
    if (!is.null(rdf) && nrow(rdf) > 0L) {
      layers[[length(layers) + 1L]] <- .vl_points_layer(
        rdf,
        x_enc = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
        y_enc = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("label:N", title = "Variable"),
          jaspGraphsNg::vl_tooltip("y:Q", title = eff_y, format = ".3f")
        ),
        size = 32, op_sel = 0.65, op_unsel = 0.15, op_plain = 0.55
      )
    }
  }

  sum_x <- seq.int(0L, n_items - 1L) + 0.5 * nudge
  for (i in seq_len(n_items)) {
    s <- summaries[[i]]
    layers[[length(layers) + 1L]] <- .plausibility_curve_layer(
      sum_x[i], as.numeric(s$est), as.numeric(s$se %||% NA_real_), s$df,
      error_layout = error_layout, error_scale = error_scale, y_dom = y_dom,
      x_scale = x_scale, x_axis = x_axis, y_scale = y_scale, y_axis = y_axis, opacity = 0.25
    )
  }

  sdf <- data.frame(
    x     = sum_x,
    est   = vapply(summaries, function(s) as.numeric(s$est), numeric(1L)),
    ll    = vapply(summaries, function(s) as.numeric(s$ll), numeric(1L)),
    ul    = vapply(summaries, function(s) as.numeric(s$ul), numeric(1L)),
    label = labels,
    stringsAsFactors = FALSE
  )
  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(sdf) |>
    jaspGraphsNg::vl_mark_rule(strokeWidth = 2.5, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x  = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
      y  = jaspGraphsNg::vl_q("ll", scale = y_scale, axis = y_axis),
      y2 = jaspGraphsNg::vl_field("ul")
    )
  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(sdf) |>
    jaspGraphsNg::vl_mark_point(filled = TRUE, size = 90, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
      y = jaspGraphsNg::vl_q("est", scale = y_scale, axis = y_axis),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("label:N", title = "Effect"),
        jaspGraphsNg::vl_tooltip("est:Q", title = "Estimate", format = ".4f"),
        jaspGraphsNg::vl_tooltip("ll:Q", title = "CI LL", format = ".4f"),
        jaspGraphsNg::vl_tooltip("ul:Q", title = "CI UL", format = ".4f")
      )
    )

  jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(
      width  = .clamp_dim(opts$width, 260L, 900L, 380L),
      height = .clamp_dim(opts$height, 220L, 700L, 360L)
    )
}

# ── 3. Two-Panel Gardner-Altman / Cumming Estimation Plot ─────────────────────

.plot_estimation_diff <- function(groups_info, diff_info, opts,
                                  raw_points = NULL, paired_lines = NULL,
                                  y_title = "Outcome", x_title = "Group",
                                  diff_title = "Difference",
                                  y_domain = NULL, rope = NULL, null_value = NULL,
                                  sd_divisor = NULL,
                                  error_layout_override = NULL) {
  n_grp <- length(groups_info)
  if (n_grp == 0L) return(NULL)
  labels <- vapply(groups_info, function(g) as.character(g$label), character(1L))
  legend_title <- if (nzchar(trimws(x_title))) x_title else "Group"

  ref_baseline <- if (!is.null(diff_info) && !is.null(diff_info$ref_est) && is.finite(diff_info$ref_est)) {
    as.numeric(diff_info$ref_est)
  } else {
    as.numeric(groups_info[[1L]]$est)
  }

  all_y <- c(
    unlist(lapply(groups_info, function(g) as.numeric(c(g$est, g$ll, g$ul)))),
    if (!is.null(raw_points) && is.data.frame(raw_points) && nrow(raw_points) > 0L) as.numeric(raw_points$y),
    if (!is.null(diff_info)) ref_baseline + as.numeric(c(diff_info$est, diff_info$ll, diff_info$ul)),
    if (!is.null(diff_info) && !is.null(null_value) && is.finite(null_value)) ref_baseline + as.numeric(null_value),
    if (!is.null(diff_info) && !is.null(rope) && length(rope) == 2L) ref_baseline + as.numeric(rope)
  )

  ymin_ov <- .numeric_fix(opts$ymin, NULL)
  ymax_ov <- .numeric_fix(opts$ymax, NULL)
  y_dom <- if (!is.null(y_domain) && length(y_domain) == 2L) {
    c(ymin_ov %||% y_domain[1L], ymax_ov %||% y_domain[2L])
  } else {
    .vl_safe_domain(all_y, lo_override = ymin_ov, hi_override = ymax_ov)
  }

  eff_y <- .text_fix(opts$ylab, y_title)
  db_cnt <- .numeric_fix(opts$difference_axis_breaks, 5)
  if (!is.null(db_cnt)) db_cnt <- max(2, min(50, db_cnt))

  x_dom <- c(-0.55, as.numeric(n_grp - 1L) + 0.65)
  x_axis <- .vl_axis_obj(
    .text_fix(opts$xlab, x_title),
    values     = seq.int(0L, n_grp - 1L),
    label_expr = jaspGraphsNg::jg_build_label_expr(labels)
  )
  y_axis <- .vl_axis_obj(eff_y, tick_count = .numeric_fix(opts$ybreaks, NULL))
  x_scale <- jaspGraphsNg::vl_scale(domain = x_dom)
  y_scale <- jaspGraphsNg::vl_scale(domain = y_dom)
  col_enc <- .vl_group_color("group", legend_title, sort = labels)

  data_layout <- opts$data_layout %||% "random"
  data_spread <- as.numeric(opts$data_spread %||% 0.25)
  error_layout <- error_layout_override %||% (opts$error_layout %||% "halfeye")
  error_scale <- as.numeric(opts$error_scale %||% 0.20)
  error_nudge <- as.numeric(opts$error_nudge %||% 0.30)

  left_layers <- list()

  if (!is.null(diff_info) && !is.null(diff_info$ref_est) && !is.null(diff_info$comp_est) &&
      is.finite(diff_info$ref_est) && is.finite(diff_info$comp_est)) {
    left_layers[[length(left_layers) + 1L]] <- jaspGraphsNg::vl_chart(
      data.frame(yg = c(as.numeric(diff_info$ref_est), as.numeric(diff_info$comp_est)))
    ) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(3, 3), strokeWidth = 1.0, opacity = 0.45, clip = TRUE) |>
      jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("yg", scale = y_scale, axis = y_axis))
  }

  has_raw <- !is.null(raw_points) && is.data.frame(raw_points) && nrow(raw_points) > 0L && !identical(data_layout, "none")
  nudge <- if (has_raw) error_nudge else 0.0

  if (!is.null(paired_lines) && is.data.frame(paired_lines) && nrow(paired_lines) > 0L && !identical(data_layout, "none")) {
    pl_df <- data.frame(
      x  = rep(0.0 - 0.5 * nudge, nrow(paired_lines)),
      x2 = rep(1.0 - 0.5 * nudge, nrow(paired_lines)),
      y  = as.numeric(paired_lines$y_ref),
      y2 = as.numeric(paired_lines$y_comp)
    )
    left_layers[[length(left_layers) + 1L]] <- jaspGraphsNg::vl_chart(pl_df) |>
      jaspGraphsNg::vl_mark_rule(opacity = 0.25, strokeWidth = 1.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x  = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
        x2 = jaspGraphsNg::vl_field("x2"),
        y  = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis),
        y2 = jaspGraphsNg::vl_field("y2")
      )
  }

  if (has_raw) {
    has_rid <- "_row_id" %in% names(raw_points)
    is_paired_pts <- !is.null(paired_lines) && is.data.frame(paired_lines) && nrow(paired_lines) > 0L
    r_parts <- lapply(seq_len(n_grp), function(i) {
      sub <- raw_points[raw_points$group == labels[i] & is.finite(raw_points$y), , drop = FALSE]
      if (nrow(sub) == 0L) return(NULL)
      offs <- if (is_paired_pts) numeric(nrow(sub)) else .esci_jitter(sub$y, min(0.32, data_spread), layout = data_layout)
      d <- data.frame(x = (i - 1L) - 0.5 * nudge + offs, y = as.numeric(sub$y), group = labels[i], stringsAsFactors = FALSE)
      if (has_rid) d[["_row_id"]] <- as.integer(sub[["_row_id"]])
      d
    })
    rdf <- .rbind_dfs(r_parts)
    if (!is.null(rdf) && nrow(rdf) > 0L) {
      left_layers[[length(left_layers) + 1L]] <- .vl_points_layer(
        rdf,
        x_enc = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
        y_enc = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("group:N", title = legend_title),
          jaspGraphsNg::vl_tooltip("y:Q", title = eff_y, format = ".3f")
        ),
        size = 30, op_sel = 0.65, op_unsel = 0.15, op_plain = 0.55,
        color_enc = col_enc
      )
    }
  }

  sx <- seq.int(0L, n_grp - 1L) + 0.5 * nudge
  for (i in seq_len(n_grp)) {
    g <- groups_info[[i]]
    left_layers[[length(left_layers) + 1L]] <- .plausibility_curve_layer(
      sx[i], as.numeric(g$est), as.numeric(g$se %||% NA_real_), g$df,
      error_layout = error_layout, error_scale = error_scale, y_dom = y_dom,
      x_scale = x_scale, x_axis = x_axis, y_scale = y_scale, y_axis = y_axis,
      opacity = 0.22, group = labels[i], col_enc = col_enc
    )
  }

  sdf <- data.frame(
    x     = sx,
    est   = vapply(groups_info, function(g) as.numeric(g$est), numeric(1L)),
    ll    = vapply(groups_info, function(g) as.numeric(g$ll), numeric(1L)),
    ul    = vapply(groups_info, function(g) as.numeric(g$ul), numeric(1L)),
    group = labels,
    stringsAsFactors = FALSE
  )
  left_layers[[length(left_layers) + 1L]] <- jaspGraphsNg::vl_chart(sdf) |>
    jaspGraphsNg::vl_mark_rule(strokeWidth = 2.4, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x     = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
      y     = jaspGraphsNg::vl_q("ll", scale = y_scale, axis = y_axis),
      y2    = jaspGraphsNg::vl_field("ul"),
      color = col_enc
    )
  left_layers[[length(left_layers) + 1L]] <- jaspGraphsNg::vl_chart(sdf) |>
    jaspGraphsNg::vl_mark_point(filled = TRUE, size = 85, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x     = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
      y     = jaspGraphsNg::vl_q("est", scale = y_scale, axis = y_axis),
      color = col_enc,
      tooltip = list(
        jaspGraphsNg::vl_tooltip("group:N", title = legend_title),
        jaspGraphsNg::vl_tooltip("est:Q", title = "Estimate", format = ".4f"),
        jaspGraphsNg::vl_tooltip("ll:Q", title = "CI LL", format = ".4f"),
        jaspGraphsNg::vl_tooltip("ul:Q", title = "CI UL", format = ".4f")
      )
    )

  total_w <- .clamp_dim(opts$width, 320L, 950L, 540L)
  total_h <- .clamp_dim(opts$height, 220L, 700L, 380L)
  left_chart <- jaspGraphsNg::vl_layer(left_layers) |> .vl_shared_color(TRUE)

  if (is.null(diff_info)) {
    return(left_chart |> jaspGraphsNg::vl_properties(width = total_w, height = total_h))
  }

  left_w <- as.integer(round(total_w * 0.68))
  right_w <- max(130L, as.integer(total_w - left_w - 20L))
  left_chart <- left_chart |> jaspGraphsNg::vl_properties(width = left_w, height = total_h)

  use_sd <- identical(opts$difference_axis_units, "sd") && !is.null(sd_divisor) && is.finite(sd_divisor) && sd_divisor > 0
  scale_f <- if (use_sd) as.numeric(sd_divisor) else 1.0
  eff_diff_title <- if (use_sd) paste0(diff_title, " (SD units)") else diff_title

  d_dom <- (y_dom - ref_baseline) / scale_f
  dx_dom <- c(-0.6, 0.7)
  diff_lbl <- as.character(diff_info$label %||% "Difference")
  dx_axis <- .vl_axis_obj("", values = 0L, label_expr = jaspGraphsNg::jg_build_label_expr(diff_lbl), label_limit = 240L)
  dy_axis <- .vl_axis_obj(eff_diff_title, tick_count = db_cnt, orient = "right")
  dx_scale <- jaspGraphsNg::vl_scale(domain = dx_dom)
  dy_scale <- jaspGraphsNg::vl_scale(domain = d_dom)

  d_est <- as.numeric(diff_info$est) / scale_f
  d_ll  <- as.numeric(diff_info$ll) / scale_f
  d_ul  <- as.numeric(diff_info$ul) / scale_f
  d_se  <- if (!is.null(diff_info$se) && is.finite(diff_info$se)) as.numeric(diff_info$se) / scale_f else NA_real_

  ddf <- data.frame(x = 0.0, est = d_est, ll = d_ll, ul = d_ul, label = diff_lbl, stringsAsFactors = FALSE)
  right_layers <- c(
    list(
      jaspGraphsNg::vl_chart(data.frame(d0 = 0.0)) |>
        jaspGraphsNg::vl_mark_rule(strokeDash = c(3, 3), strokeWidth = 1.0, opacity = 0.5, clip = TRUE) |>
        jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("d0", scale = dy_scale, axis = dy_axis))
    ),
    .vl_rope_null_layers(dx_dom, dx_scale, dx_axis, dy_scale, dy_axis, rope = rope, null_value = null_value, scale_f = scale_f, opacity = 0.16),
    list(
      .plausibility_curve_layer(
        0.0, d_est, d_se, diff_info$df,
        error_layout = error_layout, error_scale = min(0.45, error_scale * 1.4), y_dom = d_dom,
        x_scale = dx_scale, x_axis = dx_axis, y_scale = dy_scale, y_axis = dy_axis, opacity = 0.28
      ),
      jaspGraphsNg::vl_chart(ddf) |>
        jaspGraphsNg::vl_mark_rule(strokeWidth = 2.6, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x  = jaspGraphsNg::vl_q("x", scale = dx_scale, axis = dx_axis),
          y  = jaspGraphsNg::vl_q("ll", scale = dy_scale, axis = dy_axis),
          y2 = jaspGraphsNg::vl_field("ul")
        ),
      jaspGraphsNg::vl_chart(ddf) |>
        jaspGraphsNg::vl_mark_point(shape = "triangle-up", filled = TRUE, size = 105, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_q("x", scale = dx_scale, axis = dx_axis),
          y = jaspGraphsNg::vl_q("est", scale = dy_scale, axis = dy_axis),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("label:N", title = "Contrast"),
            jaspGraphsNg::vl_tooltip("est:Q", title = "Difference", format = ".4f"),
            jaspGraphsNg::vl_tooltip("ll:Q", title = "CI LL", format = ".4f"),
            jaspGraphsNg::vl_tooltip("ul:Q", title = "CI UL", format = ".4f")
          )
        )
    )
  )

  right_chart <- jaspGraphsNg::vl_layer(right_layers) |>
    jaspGraphsNg::vl_properties(width = right_w, height = total_h)

  jaspGraphsNg::vl_hconcat(left_chart, right_chart, spacing = 12L) |>
    jaspGraphsNg::vl_resolve_scale(x = "independent", y = "independent")
}

# ── 4. 2x2 Interaction Profile Plot (delegated to jaspGraphsNg) ──────────────

.plot_interaction_profile <- function(cells_df, factor_a_name, factor_b_name,
                                      y_title, a_order, b_order, opts) {
  show_ci <- isTRUE(opts$show_CI)
  spec <- jaspGraphsNg::jg_multi_series_interval(
    x              = as.character(cells_df$B),
    estimates      = as.numeric(cells_df$est),
    series         = as.character(cells_df$A),
    ci_lower       = if (show_ci) as.numeric(cells_df$ll) else NULL,
    ci_upper       = if (show_ci) as.numeric(cells_df$ul) else NULL,
    x_order        = as.character(b_order),
    series_order   = as.character(a_order),
    x_label        = .text_fix(opts$xlab, factor_b_name),
    value_label    = .text_fix(opts$ylab, y_title),
    series_label   = factor_a_name,
    interval_label = "",
    width          = .clamp_dim(opts$width, 280L, 900L, 500L),
    height         = .clamp_dim(opts$height, 220L, 700L, 360L)
  )

  ymin_ov <- .numeric_fix(opts$ymin, NULL)
  ymax_ov <- .numeric_fix(opts$ymax, NULL)
  yb_cnt  <- .numeric_fix(opts$ybreaks, NULL)
  if (!is.null(ymin_ov) || !is.null(ymax_ov) || (!is.null(yb_cnt) && yb_cnt >= 2)) {
    all_y <- c(as.numeric(cells_df$est), if (show_ci) c(as.numeric(cells_df$ll), as.numeric(cells_df$ul)))
    y_dom <- if (!is.null(ymin_ov) || !is.null(ymax_ov)) .vl_safe_domain(all_y, ymin_ov, ymax_ov) else NULL
    raw <- unclass(spec)
    raw$layer <- I(lapply(unclass(raw$layer), function(ly) {
      if (!is.null(ly$encoding$y)) {
        if (!is.null(y_dom)) ly$encoding$y$scale <- jaspGraphsNg::vl_scale(domain = y_dom)
        if (!is.null(yb_cnt) && yb_cnt >= 2) {
          ly$encoding$y$axis <- jaspGraphsNg::vl_axis(title = .text_fix(opts$ylab, y_title), tickCount = as.integer(round(yb_cnt)))
        }
      }
      ly
    }))
    spec <- structure(raw, class = "jasp_vl_spec")
  }
  spec
}

# ── 5. Correlation Scatterplot (1-Group & 2-Group + OLS Overlays) ────────────

.ols_fit_summary <- function(xv, yv, conf_level = 0.95) {
  ok <- is.finite(xv) & is.finite(yv)
  x <- as.numeric(xv[ok]); y <- as.numeric(yv[ok])
  n <- length(x)
  sx <- jaspStatsNg::js_safe_std(x)
  if (n < 3L || !is.finite(sx) || sx <= 0) return(list(valid = FALSE))
  fit <- stats::lm(y ~ x)
  co <- stats::coef(fit)
  xm <- jaspStatsNg::js_safe_mean(x)
  list(
    valid     = TRUE,
    intercept = unname(as.numeric(co[1L])),
    slope     = unname(as.numeric(co[2L])),
    x_bar     = xm,
    sxx       = sum((x - xm)^2),
    n         = n,
    sigma     = summary(fit)$sigma,
    t_crit    = stats::qt(1 - (1 - conf_level) / 2, df = fit$df.residual)
  )
}

.ols_predict_grid <- function(reg, gx) {
  y_hat <- reg$intercept + reg$slope * gx
  lev <- (1 / reg$n) + ((gx - reg$x_bar)^2 / reg$sxx)
  se_ci <- reg$sigma * sqrt(lev)
  se_pi <- reg$sigma * sqrt(1 + lev)
  list(
    y_hat = y_hat,
    ci_ll = y_hat - reg$t_crit * se_ci,
    ci_ul = y_hat + reg$t_crit * se_ci,
    pi_ll = y_hat - reg$t_crit * se_pi,
    pi_ul = y_hat + reg$t_crit * se_pi
  )
}

.plot_esci_scatterplot <- function(x, y, row_ids, x_label, y_label, opts,
                                   groups = NULL, group_order = NULL,
                                   group_title = "Group",
                                   show_line = FALSE, show_line_ci = FALSE,
                                   show_pi = FALSE, show_residuals = FALSE,
                                   predict_from_x = NULL, r_value = NULL) {
  xa <- as.numeric(x); ya <- as.numeric(y)
  ok <- is.finite(xa) & is.finite(ya) & (if (!is.null(groups)) !is.na(groups) else TRUE)
  xv <- xa[ok]; yv <- ya[ok]
  if (length(xv) == 0L) return(NULL)
  rids <- if (!is.null(row_ids)) as.integer(row_ids[ok]) else NULL
  g_vals <- if (!is.null(groups)) as.character(groups[ok]) else NULL

  plot_as_z <- isTRUE(opts$plot_as_z)
  if (plot_as_z && length(xv) > 1L) {
    mx <- jaspStatsNg::js_safe_mean_and_std(xv)
    my <- jaspStatsNg::js_safe_mean_and_std(yv)
    if (is.finite(mx$sd) && mx$sd > 0) xv <- (xv - mx$mean) / mx$sd
    if (is.finite(my$sd) && my$sd > 0) yv <- (yv - my$mean) / my$sd
    x_def <- sprintf("Z(%s)", x_label); y_def <- sprintf("Z(%s)", y_label)
  } else {
    x_def <- x_label; y_def <- y_label
  }

  eff_x <- .text_fix(opts$sp_xlab, x_def)
  eff_y <- .text_fix(opts$sp_ylab, y_def)
  pred_x <- if (!plot_as_z) .numeric_fix(predict_from_x, NULL) else NULL
  is_grouped <- !is.null(g_vals) && !is.null(group_order) && length(group_order) > 0L

  all_x <- c(xv, pred_x)
  all_y <- yv
  x_dom <- .vl_safe_domain(all_x, lo_override = .numeric_fix(opts$sp_xmin, NULL), hi_override = .numeric_fix(opts$sp_xmax, NULL), pad_frac = 0.08)

  # Pre-compute regression grid & predict-from-x intervals BEFORE finalizing y_dom so PI/CI never clip
  has_reg <- (isTRUE(show_line) || isTRUE(show_line_ci) || isTRUE(show_pi) || isTRUE(show_residuals) || !is.null(pred_x)) && !plot_as_z
  reg_all <- NULL
  bdf <- NULL
  pr0 <- NULL

  if (has_reg) {
    x_fit_rng <- range(all_x[is.finite(all_x)])
    grid_x <- seq(x_fit_rng[1L], x_fit_rng[2L], length.out = 60L)
    if (is_grouped) {
      bdf <- .rbind_dfs(lapply(as.character(group_order), function(gl) {
        reg <- .ols_fit_summary(xv[g_vals == gl], yv[g_vals == gl], conf_level = opts$conf_level)
        if (!isTRUE(reg$valid)) return(NULL)
        pr <- .ols_predict_grid(reg, grid_x)
        data.frame(x = grid_x, y_hat = pr$y_hat, ci_ll = pr$ci_ll, ci_ul = pr$ci_ul,
                   pi_ll = pr$pi_ll, pi_ul = pr$pi_ul, group = gl, stringsAsFactors = FALSE)
      }))
    } else {
      reg_all <- .ols_fit_summary(xv, yv, conf_level = opts$conf_level)
      if (isTRUE(reg_all$valid)) {
        pr <- .ols_predict_grid(reg_all, grid_x)
        bdf <- data.frame(x = grid_x, y_hat = pr$y_hat, ci_ll = pr$ci_ll, ci_ul = pr$ci_ul,
                          pi_ll = pr$pi_ll, pi_ul = pr$pi_ul, stringsAsFactors = FALSE)
        if (!is.null(pred_x) && is.finite(pred_x)) {
          pr0 <- .ols_predict_grid(reg_all, pred_x)
          all_y <- c(all_y, pr0$y_hat, pr0$ci_ll, pr0$ci_ul, pr0$pi_ll, pr0$pi_ul)
        }
      }
    }
    if (!is.null(bdf) && nrow(bdf) > 0L) {
      if (isTRUE(show_line))    all_y <- c(all_y, bdf$y_hat)
      if (isTRUE(show_line_ci)) all_y <- c(all_y, bdf$ci_ll, bdf$ci_ul)
      if (isTRUE(show_pi))      all_y <- c(all_y, bdf$pi_ll, bdf$pi_ul)
    }
  }

  y_dom <- .vl_safe_domain(all_y, lo_override = .numeric_fix(opts$sp_ymin, NULL), hi_override = .numeric_fix(opts$sp_ymax, NULL), pad_frac = 0.08)
  x_axis <- .vl_axis_obj(eff_x, tick_count = .numeric_fix(opts$sp_xbreaks, NULL))
  y_axis <- .vl_axis_obj(eff_y, tick_count = .numeric_fix(opts$sp_ybreaks, NULL))
  x_scale <- jaspGraphsNg::vl_scale(domain = x_dom)
  y_scale <- jaspGraphsNg::vl_scale(domain = y_dom)
  col_enc <- if (is_grouped) .vl_group_color("group", group_title, sort = as.character(group_order)) else NULL

  layers <- list()
  if (isTRUE(opts$show_mean_lines)) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(mx = jaspStatsNg::js_safe_mean(xv))) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 4), opacity = 0.55, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = jaspGraphsNg::vl_q("mx", scale = x_scale, axis = x_axis))
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(my = jaspStatsNg::js_safe_mean(yv))) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 4), opacity = 0.55, clip = TRUE) |>
      jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("my", scale = y_scale, axis = y_axis))
  }

  pred_caption <- NULL
  if (has_reg) {
    if (!is.null(bdf) && nrow(bdf) > 0L) {
      if (isTRUE(show_line_ci)) {
        layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(bdf) |>
          jaspGraphsNg::vl_mark_area(opacity = 0.18, clip = TRUE) |>
          jaspGraphsNg::vl_encode(
            x     = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
            y     = jaspGraphsNg::vl_q("ci_ll", scale = y_scale, axis = y_axis),
            y2    = jaspGraphsNg::vl_field("ci_ul"),
            color = col_enc
          )
      }
      if (isTRUE(show_pi)) {
        for (pcol in c("pi_ll", "pi_ul")) {
          layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(bdf) |>
            jaspGraphsNg::vl_mark_line(strokeDash = c(3, 3), strokeWidth = 1.3, clip = TRUE) |>
            jaspGraphsNg::vl_encode(
              x     = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
              y     = jaspGraphsNg::vl_q(pcol, scale = y_scale, axis = y_axis),
              color = col_enc
            )
        }
      }
      if (isTRUE(show_line)) {
        layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(bdf) |>
          jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
          jaspGraphsNg::vl_encode(
            x     = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
            y     = jaspGraphsNg::vl_q("y_hat", scale = y_scale, axis = y_axis),
            color = col_enc
          )
      }
    }

    if (isTRUE(show_residuals) && !is_grouped && !is.null(reg_all) && isTRUE(reg_all$valid)) {
      res_df <- data.frame(x = xv, y = yv, y_hat = reg_all$intercept + reg_all$slope * xv)
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(res_df) |>
        jaspGraphsNg::vl_mark_rule(strokeDash = c(2, 2), strokeWidth = 1.0, opacity = 0.65, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x  = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
          y  = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis),
          y2 = jaspGraphsNg::vl_field("y_hat")
        )
    }

    if (!is.null(pr0)) {
      px_str <- format(pred_x, trim = TRUE, scientific = FALSE)
      x_span <- x_dom[2L] - x_dom[1L]
      y_span <- y_dom[2L] - y_dom[1L]
      yhat_x <- x_dom[1L] + 0.02 * x_span
      yhat_dy <- if (pr0$y_hat > y_dom[1L] + 0.90 * y_span) 11 else -7
      xlabel_y <- y_dom[1L] + 0.025 * y_span
      xlabel_right <- pred_x > x_dom[1L] + 0.82 * x_span
      # #E20134 gives 5.0:1 crimson in Light mode and auto-remaps to #fb7185 (7.4:1 coral) in Dark mode
      pred_accent <- "#E20134"

      pdf <- data.frame(
        x = pred_x, y = pr0$y_hat, ci_ll = pr0$ci_ll, ci_ul = pr0$ci_ul,
        pi_ll = pr0$pi_ll, pi_ul = pr0$pi_ul,
        yhat_x = yhat_x, xlabel_y = xlabel_y,
        yhat_lbl = sprintf("Y\u0302 = %.2f", pr0$y_hat),
        x_lbl = sprintf("X = %s", px_str),
        stringsAsFactors = FALSE
      )
      layers <- c(layers, list(
        jaspGraphsNg::vl_chart(pdf) |> jaspGraphsNg::vl_mark_rule(strokeDash = c(3, 3), opacity = 0.6, clip = TRUE) |>
          jaspGraphsNg::vl_encode(x = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis)),
        jaspGraphsNg::vl_chart(pdf) |> jaspGraphsNg::vl_mark_rule(strokeDash = c(3, 3), opacity = 0.6, clip = TRUE) |>
          jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis)),
        jaspGraphsNg::vl_chart(pdf) |> jaspGraphsNg::vl_mark_rule(strokeWidth = 2.2, color = pred_accent, clip = TRUE) |>
          jaspGraphsNg::vl_encode(x = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
                                  y = jaspGraphsNg::vl_q("pi_ll", scale = y_scale, axis = y_axis), y2 = jaspGraphsNg::vl_field("pi_ul")),
        jaspGraphsNg::vl_chart(pdf) |> jaspGraphsNg::vl_mark_rule(strokeWidth = 4.0, color = "#008DF9", clip = TRUE) |>
          jaspGraphsNg::vl_encode(x = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
                                  y = jaspGraphsNg::vl_q("ci_ll", scale = y_scale, axis = y_axis), y2 = jaspGraphsNg::vl_field("ci_ul")),
        jaspGraphsNg::vl_chart(pdf) |>
          jaspGraphsNg::vl_mark_point(shape = "diamond", filled = FALSE, stroke = pred_accent, strokeWidth = 2.4, size = 100, opacity = 1.0, clip = TRUE) |>
          jaspGraphsNg::vl_encode(
            x = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
            y = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis),
            tooltip = list(
              jaspGraphsNg::vl_tooltip("x:Q", title = "X", format = ".3f"),
              jaspGraphsNg::vl_tooltip("y:Q", title = "Predicted Y\u0302", format = ".3f"),
              jaspGraphsNg::vl_tooltip("ci_ll:Q", title = "CI LL", format = ".3f"),
              jaspGraphsNg::vl_tooltip("ci_ul:Q", title = "CI UL", format = ".3f"),
              jaspGraphsNg::vl_tooltip("pi_ll:Q", title = "PI LL", format = ".3f"),
              jaspGraphsNg::vl_tooltip("pi_ul:Q", title = "PI UL", format = ".3f")
            )
          ),
        jaspGraphsNg::vl_chart(pdf) |>
          jaspGraphsNg::vl_mark_text(dy = yhat_dy, align = "left", fontSize = 11, fontWeight = "bold", color = pred_accent, clip = TRUE) |>
          jaspGraphsNg::vl_encode(x = jaspGraphsNg::vl_q("yhat_x", scale = x_scale, axis = x_axis),
                                  y = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis), text = jaspGraphsNg::vl_text("yhat_lbl")),
        jaspGraphsNg::vl_chart(pdf) |>
          jaspGraphsNg::vl_mark_text(
            dx = if (xlabel_right) -6 else 6,
            align = if (xlabel_right) "right" else "left",
            baseline = "bottom", fontSize = 11, fontWeight = "bold", color = pred_accent, clip = TRUE
          ) |>
          jaspGraphsNg::vl_encode(x = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
                                  y = jaspGraphsNg::vl_q("xlabel_y", scale = y_scale, axis = y_axis), text = jaspGraphsNg::vl_text("x_lbl"))
      ))
      ci_pct <- sprintf("%g", as.numeric(opts$conf_level %||% 0.95) * 100.0)
      cap_parts <- c(sprintf("At X = %s: Y\u0302 = %.2f", px_str, pr0$y_hat))
      if (isTRUE(show_line_ci)) cap_parts <- c(cap_parts, sprintf("%s%% CI [%.1f, %.1f]", ci_pct, pr0$ci_ll, pr0$ci_ul))
      if (isTRUE(show_pi))      cap_parts <- c(cap_parts, sprintf("%s%% PI [%.1f, %.1f]", ci_pct, pr0$pi_ll, pr0$pi_ul))
      pred_caption <- paste(cap_parts, collapse = "  |  ")
    }
  }

  pt_df <- data.frame(x = xv, y = yv, stringsAsFactors = FALSE)
  if (is_grouped) pt_df$group <- g_vals
  if (!is.null(rids)) pt_df[["_row_id"]] <- rids

  tips <- list(
    jaspGraphsNg::vl_tooltip("x:Q", title = eff_x, format = ".3f"),
    jaspGraphsNg::vl_tooltip("y:Q", title = eff_y, format = ".3f")
  )
  if (is_grouped) tips <- c(list(jaspGraphsNg::vl_tooltip("group:N", title = group_title)), tips)

  layers[[length(layers) + 1L]] <- .vl_points_layer(
    pt_df,
    x_enc = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
    y_enc = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis),
    tooltip = tips, size = 48, op_sel = 0.85, op_unsel = 0.20, op_plain = 0.75,
    color_enc = col_enc
  )

  if (isTRUE(opts$show_r) && !is.null(r_value) && is.finite(r_value)) {
    ann_df <- data.frame(
      xa  = x_dom[1L] + 0.04 * (x_dom[2L] - x_dom[1L]),
      ya  = y_dom[2L] - 0.06 * (y_dom[2L] - y_dom[1L]),
      lbl = sprintf("r = %.3f", as.numeric(r_value)),
      stringsAsFactors = FALSE
    )
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ann_df) |>
      jaspGraphsNg::vl_mark_text(align = "left", baseline = "top", fontSize = 12, fontWeight = "bold", clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x    = jaspGraphsNg::vl_q("xa", scale = x_scale, axis = x_axis),
        y    = jaspGraphsNg::vl_q("ya", scale = y_scale, axis = y_axis),
        text = jaspGraphsNg::vl_text("lbl")
      )
  }

  title_spec <- if (!is.null(pred_caption)) {
    list(text = pred_caption, orient = "bottom", anchor = "middle", fontSize = 11, fontWeight = "normal", offset = 8)
  } else NULL

  jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(
      width  = .clamp_dim(opts$sp_plot_width, 280L, 900L, 520L),
      height = .clamp_dim(opts$sp_plot_height, 240L, 800L, 420L),
      title  = title_spec
    ) |>
    .vl_shared_color(is_grouped)
}

# ── 6. Meta-Analysis Forest Plot (jg_forest_plot + moderated multi-diamond) ──

.meta_diamond_entry <- function(meta_df, idx, group, label) {
  list(
    kind = "diamond", group = group, label = label,
    est = meta_df$effect_size[idx], ll = meta_df$LL[idx], ul = meta_df$UL[idx],
    pi_ll = if ("PI_LL" %in% names(meta_df)) meta_df$PI_LL[idx] else NA_real_,
    pi_ul = if ("PI_UL" %in% names(meta_df)) meta_df$PI_UL[idx] else NA_real_,
    fe_est = if ("FE_effect_size" %in% names(meta_df)) meta_df$FE_effect_size[idx] else NA_real_,
    fe_w = if ("FE_CI_width" %in% names(meta_df)) meta_df$FE_CI_width[idx] else NA_real_
  )
}

.plot_meta_forest <- function(raw_df, meta_df, diff_df = NULL, effect_title = "Effect Size",
                              opts, has_moderator = FALSE) {
  if (is.null(raw_df) || nrow(raw_df) == 0L || is.null(meta_df) || nrow(meta_df) == 0L) return(NULL)

  include_pis <- isTRUE(opts$include_PIs) && identical(opts$random_effects, "random_effects")
  compare_fe_re <- identical(opts$random_effects, "compare")
  report_cis <- isTRUE(opts$report_CIs)
  mark_zero <- isTRUE(opts$mark_zero)
  xmin_ov <- .numeric_fix(opts$xmin, NULL)
  xmax_ov <- .numeric_fix(opts$xmax, NULL)
  xb_cnt  <- .numeric_fix(opts$xbreaks, NULL)
  eff_x   <- .text_fix(opts$xlab, effect_title)

  # Delegate standard unmoderated forest plots directly to `jaspGraphsNg::jg_forest_plot()`
  if (!isTRUE(has_moderator) && !compare_fe_re && is.null(xmin_ov) && is.null(xmax_ov) && is.null(xb_cnt) &&
      nrow(meta_df) == 1L && anyDuplicated(as.character(raw_df$label)) == 0L &&
      all(is.finite(c(meta_df$effect_size[1L], meta_df$LL[1L], meta_df$UL[1L])))) {
    m1 <- meta_df[1L, , drop = FALSE]
    pooled <- list(
      label      = "Overall",
      estimate   = as.numeric(m1$effect_size),
      ci_lower   = as.numeric(m1$LL),
      ci_upper   = as.numeric(m1$UL),
      pred_lower = if (include_pis && "PI_LL" %in% names(m1)) as.numeric(m1$PI_LL) else NULL,
      pred_upper = if (include_pis && "PI_UL" %in% names(m1)) as.numeric(m1$PI_UL) else NULL
    )
    n_tot <- nrow(raw_df) + 1L
    return(jaspGraphsNg::jg_forest_plot(
      labels         = as.character(raw_df$label),
      estimates      = as.numeric(raw_df$effect_size),
      ci_lower       = as.numeric(raw_df$LL),
      ci_upper       = as.numeric(raw_df$UL),
      weights        = if ("weight" %in% names(raw_df)) as.numeric(raw_df$weight) else rep(1.0, nrow(raw_df)),
      pooled         = pooled,
      zero_line      = mark_zero,
      reference_value = 0.0,
      value_label    = eff_x,
      label_title    = "",
      interval_label = "",
      annotate       = report_cis,
      width          = .clamp_dim(opts$width, 360L, 950L, 600L),
      height         = .clamp_dim(max(as.integer(opts$height %||% 480L), n_tot * 24L + 80L), 240L, 950L, 480L)
    ))
  }

  # Moderated (multi-subtotal diamonds + contrast), FE-vs-RE compare, or custom x-axis bounds
  dh <- max(0.12, min(0.42, as.numeric(opts$meta_diamond_height %||% 0.25)))
  study_entry <- function(i, grp) {
    list(
      kind = "study", group = grp, label = as.character(raw_df$label[i]),
      est = raw_df$effect_size[i], ll = raw_df$LL[i], ul = raw_df$UL[i],
      weight = if ("weight" %in% names(raw_df)) raw_df$weight[i] else 1.0
    )
  }

  entries <- list()
  if (isTRUE(has_moderator) && "moderator_variable_level" %in% names(meta_df)) {
    sub_levels <- as.character(meta_df$moderator_variable_level[meta_df$moderator_variable_level != "Overall"])
    for (lvl in sub_levels) {
      for (i in which(as.character(raw_df$moderator) == lvl)) entries[[length(entries) + 1L]] <- study_entry(i, lvl)
      mi <- which(as.character(meta_df$moderator_variable_level) == lvl)
      if (length(mi) >= 1L) entries[[length(entries) + 1L]] <- .meta_diamond_entry(meta_df, mi[1L], lvl, paste0("Subtotal: ", lvl))
    }
    oi <- which(as.character(meta_df$moderator_variable_level) == "Overall")
    if (length(oi) >= 1L) entries[[length(entries) + 1L]] <- .meta_diamond_entry(meta_df, oi[1L], "Overall", "Overall")
    if (!is.null(diff_df) && nrow(diff_df) >= 3L) {
      di <- nrow(diff_df)
      entries[[length(entries) + 1L]] <- list(
        kind = "difference", group = "Difference",
        label = paste0("Diff: ", as.character(diff_df$moderator_level[di])),
        est = diff_df$effect_size[di], ll = diff_df$LL[di], ul = diff_df$UL[di]
      )
    }
  } else {
    for (i in seq_len(nrow(raw_df))) entries[[length(entries) + 1L]] <- study_entry(i, "Study")
    for (i in seq_len(nrow(meta_df))) entries[[length(entries) + 1L]] <- .meta_diamond_entry(meta_df, i, "Overall", "Overall")
  }

  n_rows <- length(entries)
  y_pos_vec <- rev(seq.int(0L, n_rows - 1L))
  y_lbl_vec <- vapply(entries, function(e) as.character(e$label), character(1L))
  all_x <- if (mark_zero) 0.0 else numeric(0)
  st_rows <- list(); dp_rows <- list(); dt_rows <- list()
  pi_rows <- list(); ci_rows <- list(); df_rows <- list()

  for (idx in seq_len(n_rows)) {
    e <- entries[[idx]]
    yp <- as.numeric(y_pos_vec[idx])
    est <- as.numeric(e$est); ll <- as.numeric(e$ll); ul <- as.numeric(e$ul)
    all_x <- c(all_x, est, ll, ul)
    if (report_cis && is.finite(est) && is.finite(ll) && is.finite(ul)) {
      ci_rows[[length(ci_rows) + 1L]] <- data.frame(y = yp, ci_str = sprintf("%.2f [%.2f, %.2f]", est, ll, ul), stringsAsFactors = FALSE)
    }
    if (identical(e$kind, "study")) {
      wt <- as.numeric(e$weight %||% 1.0)
      if (!is.finite(wt) || wt <= 0) wt <- 1.0
      st_rows[[length(st_rows) + 1L]] <- data.frame(
        y = yp, label = e$label, group = e$group, est = est, ll = ll, ul = ul, weight = wt, stringsAsFactors = FALSE
      )
    } else if (identical(e$kind, "diamond")) {
      if (is.finite(ll) && is.finite(est) && is.finite(ul)) {
        dp_rows[[length(dp_rows) + 1L]] <- data.frame(
          id = rep(paste0("d_", idx), 3L), group = rep(e$group, 3L), x = c(ll, est, ul),
          y_mid = rep(yp, 3L), y_hi = c(yp, yp + dh, yp), y_lo = c(yp, yp - dh, yp), stringsAsFactors = FALSE
        )
        dt_rows[[length(dt_rows) + 1L]] <- data.frame(
          y = yp, label = e$label, group = e$group, est = est, ll = ll, ul = ul, stringsAsFactors = FALSE
        )
      }
      if (compare_fe_re && is.finite(e$fe_est) && is.finite(e$fe_w) && e$fe_w > 0) {
        fe_lo <- e$fe_est - 0.5 * e$fe_w; fe_hi <- e$fe_est + 0.5 * e$fe_w
        all_x <- c(all_x, fe_lo, fe_hi)
        pi_rows[[length(pi_rows) + 1L]] <- data.frame(y = yp - dh * 0.7, lo = fe_lo, hi = fe_hi, stringsAsFactors = FALSE)
      }
      if (include_pis && is.finite(e$pi_ll) && is.finite(e$pi_ul)) {
        all_x <- c(all_x, e$pi_ll, e$pi_ul)
        pi_rows[[length(pi_rows) + 1L]] <- data.frame(y = yp, lo = e$pi_ll, hi = e$pi_ul, stringsAsFactors = FALSE)
      }
    } else {
      df_rows[[length(df_rows) + 1L]] <- data.frame(
        y = yp, label = e$label, group = e$group, est = est, ll = ll, ul = ul, stringsAsFactors = FALSE
      )
    }
  }

  x_dom <- .vl_safe_domain(all_x, lo_override = xmin_ov, hi_override = xmax_ov, pad_frac = 0.10)
  x_text <- x_dom[2L]
  if (report_cis) {
    span <- x_dom[2L] - x_dom[1L]
    x_text <- x_dom[2L] + 0.03 * span
    x_dom <- c(x_dom[1L], x_dom[2L] + 0.38 * span)
  }

  x_axis <- .vl_axis_obj(eff_x, tick_count = xb_cnt)
  x_scale <- jaspGraphsNg::vl_scale(domain = x_dom)
  y_axis <- .vl_axis_obj(
    "", values = seq.int(0L, n_rows - 1L),
    label_expr = jaspGraphsNg::jg_build_label_expr(rev(y_lbl_vec)), grid = FALSE
  )
  y_scale <- jaspGraphsNg::vl_scale(domain = c(-0.8, as.numeric(n_rows) - 0.2))
  col_enc <- if (isTRUE(has_moderator)) {
    .vl_group_color("group", "Group", sort = unique(vapply(entries, function(e) as.character(e$group), character(1L))))
  } else NULL

  layers <- list()
  if (mark_zero) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(x0 = 0.0)) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 4), strokeWidth = 1.2, opacity = 0.65, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = jaspGraphsNg::vl_q("x0", scale = x_scale, axis = x_axis))
  }
  if (length(pi_rows) > 0L) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(do.call(rbind, pi_rows)) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 3), strokeWidth = 1.6, opacity = 0.75, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x  = jaspGraphsNg::vl_q("lo", scale = x_scale, axis = x_axis),
        x2 = jaspGraphsNg::vl_field("hi"),
        y  = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis)
      )
  }
  if (length(st_rows) > 0L) {
    stdf <- do.call(rbind, st_rows)
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(stdf) |>
      jaspGraphsNg::vl_mark_rule(strokeWidth = 1.4, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x  = jaspGraphsNg::vl_q("ll", scale = x_scale, axis = x_axis),
        x2 = jaspGraphsNg::vl_field("ul"),
        y  = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis)
      )
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(stdf) |>
      jaspGraphsNg::vl_mark_point(shape = "square", filled = TRUE, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x     = jaspGraphsNg::vl_q("est", scale = x_scale, axis = x_axis),
        y     = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis),
        size  = jaspGraphsNg::vl_q("weight", legend = NULL, scale = jaspGraphsNg::vl_scale(range = c(30, 170))),
        color = col_enc,
        tooltip = list(
          jaspGraphsNg::vl_tooltip("label:N", title = "Study"),
          jaspGraphsNg::vl_tooltip("est:Q", title = effect_title, format = ".4f"),
          jaspGraphsNg::vl_tooltip("ll:Q", title = "CI LL", format = ".4f"),
          jaspGraphsNg::vl_tooltip("ul:Q", title = "CI UL", format = ".4f"),
          jaspGraphsNg::vl_tooltip("weight:Q", title = "Weight", format = ".2f")
        )
      )
  }
  if (length(dp_rows) > 0L) {
    dpdf <- do.call(rbind, dp_rows)
    for (y2_col in c("y_hi", "y_lo")) {
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(dpdf) |>
        jaspGraphsNg::vl_mark_area(opacity = 0.85, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x      = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
          y      = jaspGraphsNg::vl_q("y_mid", scale = y_scale, axis = y_axis),
          y2     = jaspGraphsNg::vl_field(y2_col),
          detail = jaspGraphsNg::vl_n("id"),
          color  = col_enc
        )
    }
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(do.call(rbind, dt_rows)) |>
      jaspGraphsNg::vl_mark_point(shape = "diamond", filled = TRUE, size = 45, opacity = 0.01, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("est", scale = x_scale, axis = x_axis),
        y = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("label:N", title = "Summary"),
          jaspGraphsNg::vl_tooltip("est:Q", title = effect_title, format = ".4f"),
          jaspGraphsNg::vl_tooltip("ll:Q", title = "CI LL", format = ".4f"),
          jaspGraphsNg::vl_tooltip("ul:Q", title = "CI UL", format = ".4f")
        )
      )
  }
  if (length(df_rows) > 0L) {
    dfdf <- do.call(rbind, df_rows)
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(dfdf) |>
      jaspGraphsNg::vl_mark_rule(strokeWidth = 2.2, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x  = jaspGraphsNg::vl_q("ll", scale = x_scale, axis = x_axis),
        x2 = jaspGraphsNg::vl_field("ul"),
        y  = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis)
      )
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(dfdf) |>
      jaspGraphsNg::vl_mark_point(shape = "triangle-up", filled = TRUE, size = 95, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x     = jaspGraphsNg::vl_q("est", scale = x_scale, axis = x_axis),
        y     = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis),
        color = col_enc,
        tooltip = list(
          jaspGraphsNg::vl_tooltip("label:N", title = "Contrast"),
          jaspGraphsNg::vl_tooltip("est:Q", title = "Difference", format = ".4f"),
          jaspGraphsNg::vl_tooltip("ll:Q", title = "CI LL", format = ".4f"),
          jaspGraphsNg::vl_tooltip("ul:Q", title = "CI UL", format = ".4f")
        )
      )
  }
  if (report_cis && length(ci_rows) > 0L) {
    tdf <- do.call(rbind, ci_rows)
    tdf$xt <- x_text
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(tdf) |>
      jaspGraphsNg::vl_mark_text(align = "left", fontSize = 10, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x    = jaspGraphsNg::vl_q("xt", scale = x_scale, axis = x_axis),
        y    = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis),
        text = jaspGraphsNg::vl_text("ci_str")
      )
  }

  jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(
      width  = .clamp_dim(opts$width, 360L, 950L, 600L),
      height = .clamp_dim(max(as.integer(opts$height %||% 480L), n_rows * 24L + 80L), 240L, 950L, 480L)
    ) |>
    .vl_shared_color(!is.null(col_enc))
}
