# Native theme-free Vega-Lite v6 estimation, scatterplot, interaction, and forest plots
# built strictly via `jaspGraphsNg::vl_*` (pure Vega-Lite v6 specs).

.vl_safe_domain <- function(vals, lo_override = NULL, hi_override = NULL,
                            pad_frac = 0.08, min_span = 1e-6) {
  v <- suppressWarnings(as.numeric(vals))
  v <- v[is.finite(v)]
  if (length(v) == 0L) {
    lo <- 0.0
    hi <- 1.0
  } else {
    lo <- min(v)
    hi <- max(v)
  }
  span <- hi - lo
  if (span < min_span) {
    pad <- max(min_span, abs(lo) * 0.1 + 0.5)
    lo <- lo - pad
    hi <- hi + pad
  } else {
    lo <- lo - span * pad_frac
    hi <- hi + span * pad_frac
  }
  if (!is.null(lo_override) && is.finite(lo_override)) lo <- as.numeric(lo_override)[1L]
  if (!is.null(hi_override) && is.finite(hi_override)) hi <- as.numeric(hi_override)[1L]
  if (hi <= lo) hi <- lo + 1.0
  c(lo, hi)
}

.vl_axis_obj <- function(title, tick_count = NULL, orient = NULL,
                         values = NULL, label_expr = NULL, grid = NULL) {
  args <- list(title = title)
  if (!is.null(tick_count) && is.finite(tick_count) && tick_count >= 2) {
    args$tickCount <- as.integer(round(tick_count))
  }
  if (!is.null(orient)) args$orient <- as.character(orient)[1L]
  if (!is.null(values)) args$values <- as.list(values)
  if (!is.null(label_expr)) args$labelExpr <- as.character(label_expr)[1L]
  if (!is.null(grid)) args$grid <- isTRUE(grid)
  do.call(jaspGraphsNg::vl_axis, args)
}

.vl_label_expr_map <- function(positions, labels) {
  if (length(positions) == 0L) return("''")
  parts <- vapply(seq_along(positions), function(i) {
    lbl_json <- jaspNg::jasp_to_json(as.character(labels[i]))
    sprintf("datum.value == %s ? %s", format(positions[i], scientific = FALSE, trim = TRUE), lbl_json)
  }, character(1L))
  paste0(paste(parts, collapse = " : "), " : ''")
}

.esci_jitter <- function(values, spread, layout = "random") {
  n <- length(values)
  if (n == 0L || !is.finite(spread) || spread <= 0) return(numeric(n))
  if (identical(layout, "swarm") && n > 1L) {
    vmin <- min(values)
    vmax <- max(values)
    if (vmax <= vmin) {
      idx <- seq_len(n) - 0.5 * (n + 1)
      return(idx * (spread / max(n, 1L)))
    }
    n_bins <- max(10L, min(40L, as.integer(round(sqrt(n) * 3))))
    edges <- seq(vmin, vmax + 1e-12, length.out = n_bins + 1L)
    bins <- findInterval(values, edges, rightmost.closed = TRUE)
    offs <- numeric(n)
    for (b in unique(bins)) {
      idxs <- which(bins == b)
      m <- length(idxs)
      if (m > 1L) {
        offs[idxs] <- seq(-0.5 * spread, 0.5 * spread, length.out = m)
      }
    }
    return(offs)
  }
  # Deterministic pseudo-random jitter without mutating global RNG state
  seed_val <- as.integer((n * 1000003 + floor(abs(sum(values)) * 1000)) %% 2147483647)
  if (is.na(seed_val) || seed_val <= 0L) seed_val <- 42L
  jaspNg::jasp_with_seed(seed_val, stats::runif(n, -0.5 * spread, 0.5 * spread))
}

.plausibility_curve_df <- function(x_center, est, se, df = NULL,
                                   error_layout = "halfeye", error_scale = 0.25,
                                   n_points = 71L, y_min = NULL, y_max = NULL) {
  if (identical(error_layout, "none") || !is.finite(est) || !is.finite(se) || se <= 0) {
    return(NULL)
  }
  lo <- est - 3.5 * se
  hi <- est + 3.5 * se
  if (!is.null(y_min) && is.finite(y_min)) lo <- max(lo, y_min)
  if (!is.null(y_max) && is.finite(y_max)) hi <- min(hi, y_max)
  if (!is.finite(lo) || !is.finite(hi) || hi <= lo) return(NULL)

  ys <- seq(lo, hi, length.out = as.integer(n_points))
  dens <- if (!is.null(df) && is.finite(df) && df > 0) {
    stats::dt((ys - est) / se, df = df)
  } else {
    stats::dnorm((ys - est) / se)
  }
  dmax <- max(dens)
  if (!is.finite(dmax) || dmax <= 0) return(NULL)
  norm_d <- (dens / dmax) * max(0.05, as.numeric(error_scale))

  if (identical(error_layout, "eye")) {
    x_lo <- x_center - 0.5 * norm_d
    x_hi <- x_center + 0.5 * norm_d
  } else {
    x_lo <- rep(x_center, length(ys))
    x_hi <- x_center + norm_d
  }
  # Pre-sorted ascending by y (for clean horizontal mark_area without order/line)
  data.frame(y = ys, x_lo = x_lo, x_hi = x_hi, stringsAsFactors = FALSE)
}

.clamp_dim <- function(val, lo, hi, fallback) {
  v <- suppressWarnings(as.integer(val))
  if (length(v) != 1L || is.na(v)) v <- as.integer(fallback)
  max(as.integer(lo), min(as.integer(hi), v))
}

# ── 1. Describe: Histogram & Stacked Dotplot ──────────────────────────────────

.plot_describe_histogram <- function(values, var_label, opts) {
  arr <- as.numeric(values)
  arr <- arr[is.finite(arr)]
  if (length(arr) == 0L) return(NULL)

  n_bins <- max(2L, min(80L, as.integer(opts$histogram_bins %||% 12L)))
  edges <- tryCatch({
    eb <- jaspGraphsNg::jg_histogram_bin_edges(arr, bin_width_type = "manual", manual_bins = n_bins)
    if (is.list(eb) && !is.null(eb$edges)) as.numeric(eb$edges) else as.numeric(eb)
  }, error = function(e) seq(min(arr), max(arr), length.out = n_bins + 1L))
  if (length(edges) < 2L || edges[length(edges)] <= edges[1L]) {
    v0 <- arr[1L]
    edges <- seq(v0 - 0.5, v0 + 0.5, length.out = 3L)
  }
  h <- graphics::hist(arr, breaks = edges, plot = FALSE)
  counts <- as.integer(h$counts)
  b_start <- as.numeric(h$breaks[-length(h$breaks)])
  b_end <- as.numeric(h$breaks[-1L])
  mids <- 0.5 * (b_start + b_end)

  mean_v <- mean(arr)
  sd_v <- if (length(arr) > 1L) stats::sd(arr) else 0.0
  if (!is.finite(sd_v)) sd_v <- 0.0
  med_v <- stats::median(arr)
  qs <- unname(stats::quantile(arr, probs = c(0.25, 0.75), names = FALSE))

  pct <- as.numeric(opts$mark_percentile %||% 0)
  if (!is.finite(pct)) pct <- 0
  if (pct > 1) pct <- pct / 100
  pct_cut <- if (pct > 0) unname(stats::quantile(arr, probs = min(max(pct, 0), 1), names = FALSE)) else NULL

  hist_df <- data.frame(
    bin_start = b_start,
    bin_end   = b_end,
    count     = counts,
    region    = if (!is.null(pct_cut)) ifelse(mids <= pct_cut, "Highlighted", "Regular") else "Regular",
    stringsAsFactors = FALSE
  )

  x_title <- .text_fix(opts$sp_xlab, var_label)
  y_title <- .text_fix(opts$sp_ylab, "Frequency")
  x_dom <- .vl_safe_domain(
    c(b_start[1L], b_end[length(b_end)]),
    lo_override = .numeric_fix(opts$sp_xmin, NULL),
    hi_override = .numeric_fix(opts$sp_xmax, NULL),
    pad_frac    = 0.04
  )
  y_dom <- .vl_safe_domain(
    c(0.0, max(1.0, max(counts) * 1.15)),
    lo_override = .numeric_fix(opts$sp_ymin, 0.0),
    hi_override = .numeric_fix(opts$sp_ymax, NULL),
    pad_frac    = 0.0
  )

  xb_cnt <- .numeric_fix(opts$sp_xbreaks, NULL)
  yb_cnt <- .numeric_fix(opts$sp_ybreaks, NULL)
  x_axis <- .vl_axis_obj(x_title, tick_count = xb_cnt)
  y_axis <- .vl_axis_obj(y_title, tick_count = yb_cnt)
  x_scale <- jaspGraphsNg::vl_scale(domain = x_dom)
  y_scale <- jaspGraphsNg::vl_scale(domain = y_dom)

  bar_enc <- list(
    x  = jaspGraphsNg::vl_q("bin_start", bin = list(binned = TRUE), scale = x_scale, axis = x_axis),
    x2 = jaspGraphsNg::vl_field("bin_end"),
    y  = jaspGraphsNg::vl_q("count", scale = y_scale, axis = y_axis),
    tooltip = list(
      jaspGraphsNg::vl_tooltip("bin_start:Q", title = "Bin start", format = ".3f"),
      jaspGraphsNg::vl_tooltip("bin_end:Q", title = "Bin end", format = ".3f"),
      jaspGraphsNg::vl_tooltip("count:Q", title = "Frequency")
    )
  )
  if (!is.null(pct_cut)) {
    bar_enc$color <- jaspGraphsNg::vl_n(
      "region",
      title  = "Percentile",
      legend = jaspGraphsNg::vl_legend(title = "Percentile"),
      scale  = jaspGraphsNg::vl_scale(domain = c("Highlighted", "Regular"), range = c("#E20134", "#008DF9"))
    )
  }
  bars <- do.call(jaspGraphsNg::vl_encode, c(list(jaspGraphsNg::vl_chart(hist_df) |> jaspGraphsNg::vl_mark_bar(clip = TRUE, opacity = 0.82)), bar_enc))

  layers <- list(bars)

  mx <- numeric(0)
  mlbl <- character(0)
  if (isTRUE(opts$mark_mean)) {
    mx <- c(mx, mean_v); mlbl <- c(mlbl, sprintf("M = %.2f", mean_v))
  }
  if (isTRUE(opts$mark_median)) {
    mx <- c(mx, med_v); mlbl <- c(mlbl, sprintf("Mdn = %.2f", med_v))
  }
  if (isTRUE(opts$mark_sd) && sd_v > 0) {
    mx <- c(mx, mean_v - sd_v, mean_v + sd_v); mlbl <- c(mlbl, "-1 SD", "+1 SD")
  }
  if (isTRUE(opts$mark_quartiles)) {
    mx <- c(mx, qs[1L], qs[2L]); mlbl <- c(mlbl, "Q1", "Q3")
  }
  if (isTRUE(opts$mark_z_lines) && sd_v > 0) {
    for (kz in -3:3) {
      zv <- mean_v + kz * sd_v
      if (zv >= x_dom[1L] && zv <= x_dom[2L]) {
        mx <- c(mx, zv); mlbl <- c(mlbl, sprintf("z=%d", kz))
      }
    }
  }
  if (length(mx) > 0L) {
    mdf <- data.frame(
      x_val = mx,
      y_lbl = rep(y_dom[2L] * 0.94, length(mx)),
      lbl   = mlbl,
      stringsAsFactors = FALSE
    )
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(mdf) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 3), strokeWidth = 1.5, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("x_val", scale = x_scale, axis = x_axis),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("lbl:N", title = "Marker"),
          jaspGraphsNg::vl_tooltip("x_val:Q", title = "Value", format = ".3f")
        )
      )
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(mdf) |>
      jaspGraphsNg::vl_mark_text(dy = -4, fontSize = 10, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x    = jaspGraphsNg::vl_q("x_val", scale = x_scale, axis = x_axis),
        y    = jaspGraphsNg::vl_q("y_lbl", scale = y_scale, axis = y_axis),
        text = jaspGraphsNg::vl_text("lbl")
      )
  }

  w <- .clamp_dim(opts$sp_plot_width, 260L, 900L, 520L)
  h_px <- .clamp_dim(opts$sp_plot_height, 200L, 700L, 360L)
  spec <- jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(width = w, height = h_px)
  if (!is.null(pct_cut)) {
    spec <- spec |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
  }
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
  stack_y <- numeric(length(vals))
  seen <- integer(n_bins)
  for (i in seq_along(vals)) {
    b <- b_idx[i]
    seen[b] <- seen[b] + 1L
    stack_y[i] <- as.numeric(seen[b])
  }

  pct <- as.numeric(opts$mark_percentile %||% 0)
  if (!is.finite(pct)) pct <- 0
  if (pct > 1) pct <- pct / 100
  pct_cut <- if (pct > 0) unname(stats::quantile(vals, probs = min(max(pct, 0), 1), names = FALSE)) else NULL

  df <- data.frame(x = vals, stack = stack_y, stringsAsFactors = FALSE)
  if (!is.null(pct_cut)) {
    df$region <- ifelse(vals <= pct_cut, "Highlighted", "Regular")
  }
  if (!is.null(rids)) df[["_row_id"]] <- rids

  x_title <- .text_fix(opts$sp_xlab, var_label)
  y_title <- "Count"
  xb_cnt <- .numeric_fix(opts$sp_xbreaks, NULL)
  y_max <- max(3.0, max(stack_y) + 1.5)

  x_axis <- .vl_axis_obj(x_title, tick_count = xb_cnt)
  y_axis <- .vl_axis_obj(y_title)
  x_scale <- jaspGraphsNg::vl_scale(domain = x_dom)
  y_scale <- jaspGraphsNg::vl_scale(domain = c(0.0, y_max))

  pt_enc <- list(
    x = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
    y = jaspGraphsNg::vl_q("stack", scale = y_scale, axis = y_axis),
    tooltip = list(jaspGraphsNg::vl_tooltip("x:Q", title = var_label, format = ".3f"))
  )
  if (!is.null(pct_cut)) {
    pt_enc$color <- jaspGraphsNg::vl_n(
      "region",
      title  = "Percentile",
      legend = jaspGraphsNg::vl_legend(title = "Percentile"),
      scale  = jaspGraphsNg::vl_scale(domain = c("Highlighted", "Regular"), range = c("#E20134", "#008DF9"))
    )
  }
  pts <- jaspGraphsNg::vl_chart(df)
  if (!is.null(rids)) {
    pt_enc$opacity <- jaspGraphsNg::vl_cond("jasp_select", 0.9, 0.25)
    pts <- pts |>
      jaspGraphsNg::vl_mark_circle(size = 45, clip = TRUE) |>
      jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points())
  } else {
    pts <- pts |> jaspGraphsNg::vl_mark_circle(size = 45, opacity = 0.85, clip = TRUE)
  }
  pts <- do.call(jaspGraphsNg::vl_encode, c(list(pts), pt_enc))

  layers <- list(pts)
  rx <- numeric(0)
  if (isTRUE(opts$mark_mean)) rx <- c(rx, mean(vals))
  if (isTRUE(opts$mark_median)) rx <- c(rx, stats::median(vals))
  if (length(rx) > 0L) {
    rdf <- data.frame(x_val = rx, stringsAsFactors = FALSE)
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(rdf) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 3), strokeWidth = 1.5, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = jaspGraphsNg::vl_q("x_val", scale = x_scale, axis = x_axis))
  }

  w <- .clamp_dim(opts$sp_plot_width, 260L, 900L, 520L)
  h_px <- .clamp_dim(round((opts$sp_plot_height %||% 400L) * 0.66), 160L, 500L, 240L)
  spec <- jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(width = w, height = h_px)
  if (!is.null(pct_cut)) {
    spec <- spec |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
  }
  spec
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

  all_y <- numeric(0)
  for (s in summaries) {
    all_y <- c(all_y, as.numeric(c(s$est, s$ll, s$ul)))
  }
  if (!is.null(raw_points) && is.data.frame(raw_points) && nrow(raw_points) > 0L) {
    all_y <- c(all_y, as.numeric(raw_points$y))
  }
  if (!is.null(null_value) && is.finite(null_value)) all_y <- c(all_y, as.numeric(null_value))
  if (!is.null(rope) && length(rope) == 2L) all_y <- c(all_y, as.numeric(rope))

  ymin_ov <- .numeric_fix(opts$ymin, NULL)
  ymax_ov <- .numeric_fix(opts$ymax, NULL)
  y_dom <- if (!is.null(y_domain) && length(y_domain) == 2L) {
    c(ymin_ov %||% y_domain[1L], ymax_ov %||% y_domain[2L])
  } else {
    .vl_safe_domain(all_y, lo_override = ymin_ov, hi_override = ymax_ov)
  }

  eff_x <- .text_fix(opts$xlab, x_title)
  eff_y <- .text_fix(opts$ylab, y_title)
  yb_cnt <- .numeric_fix(opts$ybreaks, NULL)

  x_dom <- c(-0.6, max(0.6, as.numeric(n_items - 1L) + 0.7))
  ticks <- seq.int(0L, n_items - 1L)
  x_axis <- .vl_axis_obj(eff_x, values = ticks, label_expr = .vl_label_expr_map(ticks, labels))
  y_axis <- .vl_axis_obj(eff_y, tick_count = yb_cnt)
  x_scale <- jaspGraphsNg::vl_scale(domain = x_dom)
  y_scale <- jaspGraphsNg::vl_scale(domain = y_dom)

  data_layout <- opts$data_layout %||% "random"
  data_spread <- as.numeric(opts$data_spread %||% 0.25)
  error_layout <- error_layout_override %||% (opts$error_layout %||% "halfeye")
  error_scale <- as.numeric(opts$error_scale %||% 0.20)
  error_nudge <- as.numeric(opts$error_nudge %||% 0.30)

  layers <- list()

  # Optional proportion-possible guide lines
  if (!is.null(plot_possible_n) && is.finite(plot_possible_n) && plot_possible_n >= 1 && plot_possible_n <= 100) {
    poss_df <- data.frame(y_p = seq.int(0L, as.integer(plot_possible_n)) / as.numeric(plot_possible_n))
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(poss_df) |>
      jaspGraphsNg::vl_mark_rule(opacity = 0.18, strokeWidth = 0.7, clip = TRUE) |>
      jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("y_p", scale = y_scale, axis = y_axis))
  }

  # Optional ROPE band + null line
  if (!is.null(rope) && length(rope) == 2L && is.finite(rope[1L]) && is.finite(rope[2L]) && rope[2L] > rope[1L]) {
    rope_df <- data.frame(x1 = x_dom[1L], x2 = x_dom[2L], y1 = rope[1L], y2 = rope[2L])
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(rope_df) |>
      jaspGraphsNg::vl_mark_rect(opacity = 0.15, color = "#A40122", clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x  = jaspGraphsNg::vl_q("x1", scale = x_scale, axis = x_axis),
        x2 = jaspGraphsNg::vl_field("x2"),
        y  = jaspGraphsNg::vl_q("y1", scale = y_scale, axis = y_axis),
        y2 = jaspGraphsNg::vl_field("y2")
      )
  }
  if (!is.null(null_value) && is.finite(null_value)) {
    null_df <- data.frame(y0 = as.numeric(null_value)[1L])
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(null_df) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(5, 4), strokeWidth = 1.5, color = "#A40122", clip = TRUE) |>
      jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("y0", scale = y_scale, axis = y_axis))
  }

  has_raw <- !is.null(raw_points) && is.data.frame(raw_points) && nrow(raw_points) > 0L && !identical(data_layout, "none")
  nudge <- if (has_raw) error_nudge else 0.0

  if (has_raw) {
    rx <- numeric(0); ry <- numeric(0); rlbl <- character(0); rrid <- integer(0)
    has_rid <- "_row_id" %in% names(raw_points)
    for (i in seq_len(n_items)) {
      lbl <- labels[i]
      sub <- raw_points[raw_points$group == lbl & is.finite(raw_points$y), , drop = FALSE]
      if (nrow(sub) == 0L) next
      offs <- .esci_jitter(sub$y, min(0.35, data_spread), layout = data_layout)
      rx <- c(rx, (i - 1L) - 0.5 * nudge + offs)
      ry <- c(ry, as.numeric(sub$y))
      rlbl <- c(rlbl, rep(lbl, nrow(sub)))
      if (has_rid) rrid <- c(rrid, as.integer(sub[["_row_id"]]))
    }
    if (length(rx) > 0L) {
      rdf <- data.frame(x = rx, y = ry, label = rlbl, stringsAsFactors = FALSE)
      if (has_rid) rdf[["_row_id"]] <- rrid
      raw_chart <- jaspGraphsNg::vl_chart(rdf)
      if (has_rid) {
        raw_chart <- raw_chart |>
          jaspGraphsNg::vl_mark_circle(size = 32, clip = TRUE) |>
          jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points()) |>
          jaspGraphsNg::vl_encode(
            x       = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
            y       = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis),
            opacity = jaspGraphsNg::vl_cond("jasp_select", 0.65, 0.15),
            tooltip = list(
              jaspGraphsNg::vl_tooltip("label:N", title = "Variable"),
              jaspGraphsNg::vl_tooltip("y:Q", title = eff_y, format = ".3f")
            )
          )
      } else {
        raw_chart <- raw_chart |>
          jaspGraphsNg::vl_mark_circle(size = 32, opacity = 0.55, clip = TRUE) |>
          jaspGraphsNg::vl_encode(
            x = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
            y = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis),
            tooltip = list(
              jaspGraphsNg::vl_tooltip("label:N", title = "Variable"),
              jaspGraphsNg::vl_tooltip("y:Q", title = eff_y, format = ".3f")
            )
          )
      }
      layers[[length(layers) + 1L]] <- raw_chart
    }
  }

  sum_x <- numeric(n_items); sum_est <- numeric(n_items)
  sum_ll <- numeric(n_items); sum_ul <- numeric(n_items)
  for (i in seq_len(n_items)) {
    s <- summaries[[i]]
    xc <- (i - 1L) + 0.5 * nudge
    sum_x[i] <- xc
    sum_est[i] <- as.numeric(s$est)
    sum_ll[i] <- as.numeric(s$ll)
    sum_ul[i] <- as.numeric(s$ul)
    if (!is.null(s$se) && is.finite(s$se) && !identical(error_layout, "none")) {
      cdf <- .plausibility_curve_df(
        xc, sum_est[i], as.numeric(s$se), s$df,
        error_layout = error_layout, error_scale = error_scale,
        y_min = y_dom[1L], y_max = y_dom[2L]
      )
      if (!is.null(cdf)) {
        layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(cdf) |>
          jaspGraphsNg::vl_mark_area(orient = "horizontal", opacity = 0.25, clip = TRUE) |>
          jaspGraphsNg::vl_encode(
            x  = jaspGraphsNg::vl_q("x_lo", scale = x_scale, axis = x_axis),
            x2 = jaspGraphsNg::vl_field("x_hi"),
            y  = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis)
          )
      }
    }
  }

  sdf <- data.frame(x = sum_x, est = sum_est, ll = sum_ll, ul = sum_ul, label = labels, stringsAsFactors = FALSE)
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

  w <- .clamp_dim(opts$width, 260L, 900L, 380L)
  h_px <- .clamp_dim(opts$height, 220L, 700L, 360L)
  jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(width = w, height = h_px)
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

  all_y <- numeric(0)
  for (g in groups_info) {
    all_y <- c(all_y, as.numeric(c(g$est, g$ll, g$ul)))
  }
  if (!is.null(raw_points) && is.data.frame(raw_points) && nrow(raw_points) > 0L) {
    all_y <- c(all_y, as.numeric(raw_points$y))
  }
  if (!is.null(diff_info)) {
    all_y <- c(all_y, ref_baseline + as.numeric(c(diff_info$est, diff_info$ll, diff_info$ul)))
    if (!is.null(null_value) && is.finite(null_value)) all_y <- c(all_y, ref_baseline + as.numeric(null_value))
    if (!is.null(rope) && length(rope) == 2L) all_y <- c(all_y, ref_baseline + as.numeric(rope))
  }

  ymin_ov <- .numeric_fix(opts$ymin, NULL)
  ymax_ov <- .numeric_fix(opts$ymax, NULL)
  y_dom <- if (!is.null(y_domain) && length(y_domain) == 2L) {
    c(ymin_ov %||% y_domain[1L], ymax_ov %||% y_domain[2L])
  } else {
    .vl_safe_domain(all_y, lo_override = ymin_ov, hi_override = ymax_ov)
  }

  eff_x <- .text_fix(opts$xlab, x_title)
  eff_y <- .text_fix(opts$ylab, y_title)
  yb_cnt <- .numeric_fix(opts$ybreaks, NULL)
  db_cnt <- .numeric_fix(opts$difference_axis_breaks, 5)
  if (!is.null(db_cnt)) db_cnt <- max(2, min(50, db_cnt))

  x_dom <- c(-0.55, as.numeric(n_grp - 1L) + 0.65)
  ticks <- seq.int(0L, n_grp - 1L)
  x_axis <- .vl_axis_obj(eff_x, values = ticks, label_expr = .vl_label_expr_map(ticks, labels))
  y_axis <- .vl_axis_obj(eff_y, tick_count = yb_cnt)
  x_scale <- jaspGraphsNg::vl_scale(domain = x_dom)
  y_scale <- jaspGraphsNg::vl_scale(domain = y_dom)

  # Consistent shared group color encoding across every left-panel layer (legends.length >= 1)
  col_enc <- jaspGraphsNg::vl_n(
    "group",
    title  = legend_title,
    sort   = labels,
    legend = jaspGraphsNg::vl_legend(title = legend_title)
  )

  data_layout <- opts$data_layout %||% "random"
  data_spread <- as.numeric(opts$data_spread %||% 0.25)
  error_layout <- error_layout_override %||% (opts$error_layout %||% "halfeye")
  error_scale <- as.numeric(opts$error_scale %||% 0.20)
  error_nudge <- as.numeric(opts$error_nudge %||% 0.30)

  left_layers <- list()

  # Reference & comparison horizontal guide lines
  if (!is.null(diff_info) && !is.null(diff_info$ref_est) && !is.null(diff_info$comp_est) &&
      is.finite(diff_info$ref_est) && is.finite(diff_info$comp_est)) {
    gdf <- data.frame(yg = c(as.numeric(diff_info$ref_est), as.numeric(diff_info$comp_est)))
    left_layers[[length(left_layers) + 1L]] <- jaspGraphsNg::vl_chart(gdf) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(3, 3), strokeWidth = 1.0, opacity = 0.45, clip = TRUE) |>
      jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("yg", scale = y_scale, axis = y_axis))
  }

  has_raw <- !is.null(raw_points) && is.data.frame(raw_points) && nrow(raw_points) > 0L && !identical(data_layout, "none")
  nudge <- if (has_raw) error_nudge else 0.0

  # Optional paired slope connecting lines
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

  # Raw data jitter/swarm points with _row_id brushing
  if (has_raw) {
    rx <- numeric(0); ry <- numeric(0); rgrp <- character(0); rrid <- integer(0)
    has_rid <- "_row_id" %in% names(raw_points)
    is_paired_pts <- !is.null(paired_lines) && is.data.frame(paired_lines) && nrow(paired_lines) > 0L
    for (i in seq_len(n_grp)) {
      lbl <- labels[i]
      sub <- raw_points[raw_points$group == lbl & is.finite(raw_points$y), , drop = FALSE]
      if (nrow(sub) == 0L) next
      offs <- if (is_paired_pts) numeric(nrow(sub)) else .esci_jitter(sub$y, min(0.32, data_spread), layout = data_layout)
      rx <- c(rx, (i - 1L) - 0.5 * nudge + offs)
      ry <- c(ry, as.numeric(sub$y))
      rgrp <- c(rgrp, rep(lbl, nrow(sub)))
      if (has_rid) rrid <- c(rrid, as.integer(sub[["_row_id"]]))
    }
    if (length(rx) > 0L) {
      rdf <- data.frame(x = rx, y = ry, group = rgrp, stringsAsFactors = FALSE)
      if (has_rid) rdf[["_row_id"]] <- rrid
      rc <- jaspGraphsNg::vl_chart(rdf)
      if (has_rid) {
        rc <- rc |>
          jaspGraphsNg::vl_mark_circle(size = 30, clip = TRUE) |>
          jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points()) |>
          jaspGraphsNg::vl_encode(
            x       = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
            y       = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis),
            color   = col_enc,
            opacity = jaspGraphsNg::vl_cond("jasp_select", 0.65, 0.15),
            tooltip = list(
              jaspGraphsNg::vl_tooltip("group:N", title = legend_title),
              jaspGraphsNg::vl_tooltip("y:Q", title = eff_y, format = ".3f")
            )
          )
      } else {
        rc <- rc |>
          jaspGraphsNg::vl_mark_circle(size = 30, opacity = 0.55, clip = TRUE) |>
          jaspGraphsNg::vl_encode(
            x     = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
            y     = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis),
            color = col_enc,
            tooltip = list(
              jaspGraphsNg::vl_tooltip("group:N", title = legend_title),
              jaspGraphsNg::vl_tooltip("y:Q", title = eff_y, format = ".3f")
            )
          )
      }
      left_layers[[length(left_layers) + 1L]] <- rc
    }
  }

  # Group summaries + CI whiskers + optional plausibility curves
  sx <- numeric(n_grp); sest <- numeric(n_grp); sll <- numeric(n_grp); sul <- numeric(n_grp)
  for (i in seq_len(n_grp)) {
    g <- groups_info[[i]]
    xc <- (i - 1L) + 0.5 * nudge
    sx[i] <- xc
    sest[i] <- as.numeric(g$est)
    sll[i] <- as.numeric(g$ll)
    sul[i] <- as.numeric(g$ul)
    if (!is.null(g$se) && is.finite(g$se) && !identical(error_layout, "none")) {
      cdf <- .plausibility_curve_df(
        xc, sest[i], as.numeric(g$se), g$df,
        error_layout = error_layout, error_scale = error_scale,
        y_min = y_dom[1L], y_max = y_dom[2L]
      )
      if (!is.null(cdf)) {
        cdf$group <- labels[i]
        left_layers[[length(left_layers) + 1L]] <- jaspGraphsNg::vl_chart(cdf) |>
          jaspGraphsNg::vl_mark_area(orient = "horizontal", opacity = 0.22, clip = TRUE) |>
          jaspGraphsNg::vl_encode(
            x     = jaspGraphsNg::vl_q("x_lo", scale = x_scale, axis = x_axis),
            x2    = jaspGraphsNg::vl_field("x_hi"),
            y     = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis),
            color = col_enc
          )
      }
    }
  }

  sdf <- data.frame(x = sx, est = sest, ll = sll, ul = sul, group = labels, stringsAsFactors = FALSE)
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

  left_chart <- jaspGraphsNg::vl_layer(left_layers) |>
    jaspGraphsNg::vl_resolve_scale(color = "shared") |>
    jaspGraphsNg::vl_resolve_legend(color = "shared")

  if (is.null(diff_info)) {
    return(left_chart |> jaspGraphsNg::vl_properties(width = total_w, height = total_h))
  }

  left_w <- as.integer(round(total_w * 0.68))
  right_w <- max(130L, as.integer(total_w - left_w - 20L))
  left_chart <- left_chart |> jaspGraphsNg::vl_properties(width = left_w, height = total_h)

  # Right panel: floating difference axis (supports raw or SD-scaled units)
  use_sd <- identical(opts$difference_axis_units, "sd") && !is.null(sd_divisor) && is.finite(sd_divisor) && sd_divisor > 0
  scale_f <- if (use_sd) as.numeric(sd_divisor) else 1.0
  eff_diff_title <- if (use_sd) paste0(diff_title, " (SD units)") else diff_title

  d_dom <- (y_dom - ref_baseline) / scale_f
  dx_dom <- c(-0.6, 0.7)
  diff_lbl <- as.character(diff_info$label %||% "Difference")
  dx_axis <- .vl_axis_obj("", values = 0L, label_expr = .vl_label_expr_map(0L, diff_lbl))
  dy_axis <- .vl_axis_obj(eff_diff_title, tick_count = db_cnt, orient = "right")
  dx_scale <- jaspGraphsNg::vl_scale(domain = dx_dom)
  dy_scale <- jaspGraphsNg::vl_scale(domain = d_dom)

  right_layers <- list(
    jaspGraphsNg::vl_chart(data.frame(d0 = 0.0)) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(3, 3), strokeWidth = 1.0, opacity = 0.5, clip = TRUE) |>
      jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("d0", scale = dy_scale, axis = dy_axis))
  )

  if (!is.null(rope) && length(rope) == 2L && is.finite(rope[1L]) && is.finite(rope[2L]) && rope[2L] > rope[1L]) {
    rope_df <- data.frame(x1 = dx_dom[1L], x2 = dx_dom[2L], y1 = rope[1L] / scale_f, y2 = rope[2L] / scale_f)
    right_layers[[length(right_layers) + 1L]] <- jaspGraphsNg::vl_chart(rope_df) |>
      jaspGraphsNg::vl_mark_rect(opacity = 0.16, color = "#A40122", clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x  = jaspGraphsNg::vl_q("x1", scale = dx_scale, axis = dx_axis),
        x2 = jaspGraphsNg::vl_field("x2"),
        y  = jaspGraphsNg::vl_q("y1", scale = dy_scale, axis = dy_axis),
        y2 = jaspGraphsNg::vl_field("y2")
      )
  }
  if (!is.null(null_value) && is.finite(null_value)) {
    ndf <- data.frame(yn = as.numeric(null_value) / scale_f)
    right_layers[[length(right_layers) + 1L]] <- jaspGraphsNg::vl_chart(ndf) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(5, 4), strokeWidth = 1.5, color = "#A40122", clip = TRUE) |>
      jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("yn", scale = dy_scale, axis = dy_axis))
  }

  d_est <- as.numeric(diff_info$est) / scale_f
  d_ll <- as.numeric(diff_info$ll) / scale_f
  d_ul <- as.numeric(diff_info$ul) / scale_f
  d_se <- if (!is.null(diff_info$se) && is.finite(diff_info$se)) as.numeric(diff_info$se) / scale_f else NULL

  if (!is.null(d_se) && !identical(error_layout, "none")) {
    dcdf <- .plausibility_curve_df(
      0.0, d_est, d_se, diff_info$df,
      error_layout = error_layout, error_scale = min(0.45, error_scale * 1.4),
      y_min = d_dom[1L], y_max = d_dom[2L]
    )
    if (!is.null(dcdf)) {
      right_layers[[length(right_layers) + 1L]] <- jaspGraphsNg::vl_chart(dcdf) |>
        jaspGraphsNg::vl_mark_area(orient = "horizontal", opacity = 0.28, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x  = jaspGraphsNg::vl_q("x_lo", scale = dx_scale, axis = dx_axis),
          x2 = jaspGraphsNg::vl_field("x_hi"),
          y  = jaspGraphsNg::vl_q("y", scale = dy_scale, axis = dy_axis)
        )
    }
  }

  ddf <- data.frame(x = 0.0, est = d_est, ll = d_ll, ul = d_ul, label = diff_lbl, stringsAsFactors = FALSE)
  right_layers[[length(right_layers) + 1L]] <- jaspGraphsNg::vl_chart(ddf) |>
    jaspGraphsNg::vl_mark_rule(strokeWidth = 2.6, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x  = jaspGraphsNg::vl_q("x", scale = dx_scale, axis = dx_axis),
      y  = jaspGraphsNg::vl_q("ll", scale = dy_scale, axis = dy_axis),
      y2 = jaspGraphsNg::vl_field("ul")
    )
  right_layers[[length(right_layers) + 1L]] <- jaspGraphsNg::vl_chart(ddf) |>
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

  right_chart <- jaspGraphsNg::vl_layer(right_layers) |>
    jaspGraphsNg::vl_properties(width = right_w, height = total_h)

  jaspGraphsNg::vl_hconcat(left_chart, right_chart, spacing = 12L) |>
    jaspGraphsNg::vl_resolve_scale(x = "independent", y = "independent")
}

# ── 4. 2x2 Interaction Profile Plot ───────────────────────────────────────────

.plot_interaction_profile <- function(cells_df, factor_a_name, factor_b_name,
                                      y_title, a_order, b_order, opts) {
  show_ci <- isTRUE(opts$show_CI)
  all_y <- as.numeric(cells_df$est)
  if (show_ci) all_y <- c(all_y, as.numeric(cells_df$ll), as.numeric(cells_df$ul))

  y_dom <- .vl_safe_domain(
    all_y,
    lo_override = .numeric_fix(opts$ymin, NULL),
    hi_override = .numeric_fix(opts$ymax, NULL)
  )
  eff_x <- .text_fix(opts$xlab, factor_b_name)
  eff_y <- .text_fix(opts$ylab, y_title)
  yb_cnt <- .numeric_fix(opts$ybreaks, NULL)

  x_enc <- jaspGraphsNg::vl_n("B", sort = as.character(b_order), title = eff_x)
  y_axis <- .vl_axis_obj(eff_y, tick_count = yb_cnt)
  y_scale <- jaspGraphsNg::vl_scale(domain = y_dom)
  col_enc <- jaspGraphsNg::vl_n(
    "A",
    sort   = as.character(a_order),
    title  = factor_a_name,
    legend = jaspGraphsNg::vl_legend(title = factor_a_name)
  )

  layers <- list()
  if (show_ci) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(cells_df) |>
      jaspGraphsNg::vl_mark_rule(strokeWidth = 1.8, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x     = x_enc,
        y     = jaspGraphsNg::vl_q("ll", scale = y_scale, axis = y_axis),
        y2    = jaspGraphsNg::vl_field("ul"),
        color = col_enc
      )
  }
  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(cells_df) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x     = x_enc,
      y     = jaspGraphsNg::vl_q("est", scale = y_scale, axis = y_axis),
      color = col_enc
    )
  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(cells_df) |>
    jaspGraphsNg::vl_mark_point(filled = TRUE, size = 85, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x     = x_enc,
      y     = jaspGraphsNg::vl_q("est", scale = y_scale, axis = y_axis),
      color = col_enc,
      tooltip = list(
        jaspGraphsNg::vl_tooltip("A:N", title = factor_a_name),
        jaspGraphsNg::vl_tooltip("B:N", title = factor_b_name),
        jaspGraphsNg::vl_tooltip("est:Q", title = "Estimate", format = ".4f"),
        jaspGraphsNg::vl_tooltip("ll:Q", title = "CI LL", format = ".4f"),
        jaspGraphsNg::vl_tooltip("ul:Q", title = "CI UL", format = ".4f")
      )
    )

  w <- .clamp_dim(opts$width, 280L, 900L, 500L)
  h_px <- .clamp_dim(opts$height, 220L, 700L, 360L)
  jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_resolve_scale(color = "shared") |>
    jaspGraphsNg::vl_resolve_legend(color = "shared") |>
    jaspGraphsNg::vl_properties(width = w, height = h_px)
}

# ── 5. Correlation Scatterplot (1-Group & 2-Group + OLS Overlays) ────────────

.ols_fit_summary <- function(xv, yv, conf_level = 0.95) {
  ok <- is.finite(xv) & is.finite(yv)
  x <- as.numeric(xv[ok])
  y <- as.numeric(yv[ok])
  n <- length(x)
  if (n < 3L || stats::sd(x) <= 0) return(list(valid = FALSE))
  fit <- stats::lm(y ~ x)
  co <- stats::coef(fit)
  sxx <- sum((x - mean(x))^2)
  sigma <- summary(fit)$sigma
  df_res <- fit$df.residual
  t_crit <- stats::qt(1 - (1 - conf_level) / 2, df = df_res)
  list(
    valid     = TRUE,
    intercept = unname(as.numeric(co[1L])),
    slope     = unname(as.numeric(co[2L])),
    x_bar     = mean(x),
    sxx       = sxx,
    n         = n,
    sigma     = sigma,
    t_crit    = t_crit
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
  xa <- as.numeric(x)
  ya <- as.numeric(y)
  ok <- is.finite(xa) & is.finite(ya)
  if (!is.null(groups)) ok <- ok & !is.na(groups)
  xv <- xa[ok]
  yv <- ya[ok]
  if (length(xv) == 0L) return(NULL)
  rids <- if (!is.null(row_ids)) as.integer(row_ids[ok]) else NULL
  g_vals <- if (!is.null(groups)) as.character(groups[ok]) else NULL

  plot_as_z <- isTRUE(opts$plot_as_z)
  if (plot_as_z && length(xv) > 1L) {
    sx <- stats::sd(xv); sy <- stats::sd(yv)
    if (is.finite(sx) && sx > 0) xv <- (xv - mean(xv)) / sx
    if (is.finite(sy) && sy > 0) yv <- (yv - mean(yv)) / sy
    x_def <- sprintf("Z(%s)", x_label)
    y_def <- sprintf("Z(%s)", y_label)
  } else {
    x_def <- x_label
    y_def <- y_label
  }

  eff_x <- .text_fix(opts$sp_xlab, x_def)
  eff_y <- .text_fix(opts$sp_ylab, y_def)

  all_x <- xv
  all_y <- yv
  pred_x <- if (!plot_as_z) .numeric_fix(predict_from_x, NULL) else NULL
  if (!is.null(pred_x) && is.finite(pred_x)) all_x <- c(all_x, pred_x)

  x_dom <- .vl_safe_domain(all_x, lo_override = .numeric_fix(opts$sp_xmin, NULL), hi_override = .numeric_fix(opts$sp_xmax, NULL))
  y_dom <- .vl_safe_domain(all_y, lo_override = .numeric_fix(opts$sp_ymin, NULL), hi_override = .numeric_fix(opts$sp_ymax, NULL))

  x_axis <- .vl_axis_obj(eff_x, tick_count = .numeric_fix(opts$sp_xbreaks, NULL))
  y_axis <- .vl_axis_obj(eff_y, tick_count = .numeric_fix(opts$sp_ybreaks, NULL))
  x_scale <- jaspGraphsNg::vl_scale(domain = x_dom)
  y_scale <- jaspGraphsNg::vl_scale(domain = y_dom)

  is_grouped <- !is.null(g_vals) && !is.null(group_order) && length(group_order) > 0L
  col_enc <- if (is_grouped) {
    jaspGraphsNg::vl_n(
      "group",
      sort   = as.character(group_order),
      title  = group_title,
      legend = jaspGraphsNg::vl_legend(title = group_title)
    )
  } else {
    NULL
  }

  layers <- list()

  if (isTRUE(opts$show_mean_lines)) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(mx = mean(xv))) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 4), opacity = 0.55, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = jaspGraphsNg::vl_q("mx", scale = x_scale, axis = x_axis))
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(my = mean(yv))) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 4), opacity = 0.55, clip = TRUE) |>
      jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("my", scale = y_scale, axis = y_axis))
  }

  # OLS regression overlays
  if ((isTRUE(show_line) || isTRUE(show_line_ci) || isTRUE(show_pi) || isTRUE(show_residuals) || !is.null(pred_x)) && !plot_as_z) {
    grid_x <- seq(x_dom[1L], x_dom[2L], length.out = 60L)
    if (is_grouped) {
      b_list <- list()
      for (gl in as.character(group_order)) {
        idx <- g_vals == gl
        reg <- .ols_fit_summary(xv[idx], yv[idx], conf_level = opts$conf_level)
        if (!isTRUE(reg$valid)) next
        pr <- .ols_predict_grid(reg, grid_x)
        b_list[[length(b_list) + 1L]] <- data.frame(
          x = grid_x, y_hat = pr$y_hat, ci_ll = pr$ci_ll, ci_ul = pr$ci_ul,
          pi_ll = pr$pi_ll, pi_ul = pr$pi_ul, group = gl, stringsAsFactors = FALSE
        )
      }
      bdf <- if (length(b_list) > 0L) do.call(rbind, b_list) else NULL
      reg_all <- NULL
    } else {
      reg_all <- .ols_fit_summary(xv, yv, conf_level = opts$conf_level)
      bdf <- if (isTRUE(reg_all$valid)) {
        pr <- .ols_predict_grid(reg_all, grid_x)
        data.frame(
          x = grid_x, y_hat = pr$y_hat, ci_ll = pr$ci_ll, ci_ul = pr$ci_ul,
          pi_ll = pr$pi_ll, pi_ul = pr$pi_ul, stringsAsFactors = FALSE
        )
      } else {
        NULL
      }
    }

    if (!is.null(bdf) && nrow(bdf) > 0L) {
      if (isTRUE(show_line_ci)) {
        enc <- list(
          x  = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
          y  = jaspGraphsNg::vl_q("ci_ll", scale = y_scale, axis = y_axis),
          y2 = jaspGraphsNg::vl_field("ci_ul")
        )
        if (!is.null(col_enc)) enc$color <- col_enc
        layers[[length(layers) + 1L]] <- do.call(
          jaspGraphsNg::vl_encode,
          c(list(jaspGraphsNg::vl_chart(bdf) |> jaspGraphsNg::vl_mark_area(opacity = 0.18, clip = TRUE)), enc)
        )
      }
      if (isTRUE(show_pi)) {
        for (pcol in c("pi_ll", "pi_ul")) {
          enc <- list(
            x = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
            y = jaspGraphsNg::vl_q(pcol, scale = y_scale, axis = y_axis)
          )
          if (!is.null(col_enc)) enc$color <- col_enc
          layers[[length(layers) + 1L]] <- do.call(
            jaspGraphsNg::vl_encode,
            c(list(jaspGraphsNg::vl_chart(bdf) |> jaspGraphsNg::vl_mark_line(strokeDash = c(3, 3), strokeWidth = 1.3, clip = TRUE)), enc)
          )
        }
      }
      if (isTRUE(show_line)) {
        enc <- list(
          x = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
          y = jaspGraphsNg::vl_q("y_hat", scale = y_scale, axis = y_axis)
        )
        if (!is.null(col_enc)) enc$color <- col_enc
        layers[[length(layers) + 1L]] <- do.call(
          jaspGraphsNg::vl_encode,
          c(list(jaspGraphsNg::vl_chart(bdf) |> jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE)), enc)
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

    if (!is.null(pred_x) && is.finite(pred_x) && !is_grouped && !is.null(reg_all) && isTRUE(reg_all$valid)) {
      pr0 <- .ols_predict_grid(reg_all, pred_x)
      pdf <- data.frame(
        x = pred_x, y = pr0$y_hat, ci_ll = pr0$ci_ll, ci_ul = pr0$ci_ul,
        pi_ll = pr0$pi_ll, pi_ul = pr0$pi_ul,
        lbl = sprintf("Y\u0302 = %.2f", pr0$y_hat),
        stringsAsFactors = FALSE
      )
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pdf) |>
        jaspGraphsNg::vl_mark_rule(strokeDash = c(3, 3), opacity = 0.6, clip = TRUE) |>
        jaspGraphsNg::vl_encode(x = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis))
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pdf) |>
        jaspGraphsNg::vl_mark_rule(strokeDash = c(3, 3), opacity = 0.6, clip = TRUE) |>
        jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis))
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pdf) |>
        jaspGraphsNg::vl_mark_rule(strokeWidth = 2.2, color = "#E20134", clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x  = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
          y  = jaspGraphsNg::vl_q("pi_ll", scale = y_scale, axis = y_axis),
          y2 = jaspGraphsNg::vl_field("pi_ul")
        )
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pdf) |>
        jaspGraphsNg::vl_mark_rule(strokeWidth = 4.0, color = "#008DF9", clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x  = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
          y  = jaspGraphsNg::vl_q("ci_ll", scale = y_scale, axis = y_axis),
          y2 = jaspGraphsNg::vl_field("ci_ul")
        )
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pdf) |>
        jaspGraphsNg::vl_mark_text(dx = 6, dy = -8, align = "left", fontSize = 11, fontWeight = "bold", color = "#E20134", clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x    = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
          y    = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis),
          text = jaspGraphsNg::vl_text("lbl")
        )
    }
  }

  # Scatter points with _row_id brushing
  pt_df <- data.frame(x = xv, y = yv, stringsAsFactors = FALSE)
  if (is_grouped) pt_df$group <- g_vals
  if (!is.null(rids)) pt_df[["_row_id"]] <- rids

  tips <- list(
    jaspGraphsNg::vl_tooltip("x:Q", title = eff_x, format = ".3f"),
    jaspGraphsNg::vl_tooltip("y:Q", title = eff_y, format = ".3f")
  )
  pt_enc <- list(
    x = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
    y = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis)
  )
  if (is_grouped) {
    pt_enc$color <- col_enc
    tips <- c(list(jaspGraphsNg::vl_tooltip("group:N", title = group_title)), tips)
  }
  pt_enc$tooltip <- tips

  pts <- jaspGraphsNg::vl_chart(pt_df)
  if (!is.null(rids)) {
    pt_enc$opacity <- jaspGraphsNg::vl_cond("jasp_select", 0.85, 0.20)
    pts <- pts |>
      jaspGraphsNg::vl_mark_circle(size = 48, clip = TRUE) |>
      jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points())
  } else {
    pts <- pts |> jaspGraphsNg::vl_mark_circle(size = 48, opacity = 0.75, clip = TRUE)
  }
  layers[[length(layers) + 1L]] <- do.call(jaspGraphsNg::vl_encode, c(list(pts), pt_enc))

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

  w <- .clamp_dim(opts$sp_plot_width, 280L, 900L, 520L)
  h_px <- .clamp_dim(opts$sp_plot_height, 240L, 800L, 420L)
  spec <- jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(width = w, height = h_px)
  if (is_grouped) {
    spec <- spec |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
  }
  spec
}

# ── 6. Meta-Analysis Forest Plot (Study Squares, CI Whiskers, Diamond Polygons) ─

.plot_meta_forest <- function(raw_df, meta_df, diff_df = NULL, effect_title = "Effect Size",
                              opts, has_moderator = FALSE) {
  if (is.null(raw_df) || nrow(raw_df) == 0L || is.null(meta_df) || nrow(meta_df) == 0L) {
    return(NULL)
  }

  include_pis <- isTRUE(opts$include_PIs) && identical(opts$random_effects, "random_effects")
  compare_fe_re <- identical(opts$random_effects, "compare")
  report_cis <- isTRUE(opts$report_CIs)
  mark_zero <- isTRUE(opts$mark_zero)
  dh <- max(0.12, min(0.42, as.numeric(opts$meta_diamond_height %||% 0.25)))

  # Build ordered top-to-bottom entry list
  entries <- list()
  if (isTRUE(has_moderator) && "moderator_variable_level" %in% names(meta_df)) {
    sub_levels <- as.character(meta_df$moderator_variable_level[meta_df$moderator_variable_level != "Overall"])
    for (lvl in sub_levels) {
      st_idx <- which(as.character(raw_df$moderator) == lvl)
      for (i in st_idx) {
        entries[[length(entries) + 1L]] <- list(
          kind = "study", group = lvl, label = as.character(raw_df$label[i]),
          est = raw_df$effect_size[i], ll = raw_df$LL[i], ul = raw_df$UL[i],
          weight = if ("weight" %in% names(raw_df)) raw_df$weight[i] else 1.0
        )
      }
      m_idx <- which(as.character(meta_df$moderator_variable_level) == lvl)
      if (length(m_idx) >= 1L) {
        mi <- m_idx[1L]
        entries[[length(entries) + 1L]] <- list(
          kind = "diamond", group = lvl, label = paste0("Subtotal: ", lvl),
          est = meta_df$effect_size[mi], ll = meta_df$LL[mi], ul = meta_df$UL[mi],
          pi_ll = if ("PI_LL" %in% names(meta_df)) meta_df$PI_LL[mi] else NA_real_,
          pi_ul = if ("PI_UL" %in% names(meta_df)) meta_df$PI_UL[mi] else NA_real_,
          fe_est = if ("FE_effect_size" %in% names(meta_df)) meta_df$FE_effect_size[mi] else NA_real_,
          fe_w = if ("FE_CI_width" %in% names(meta_df)) meta_df$FE_CI_width[mi] else NA_real_
        )
      }
    }
    ov_idx <- which(as.character(meta_df$moderator_variable_level) == "Overall")
    if (length(ov_idx) >= 1L) {
      oi <- ov_idx[1L]
      entries[[length(entries) + 1L]] <- list(
        kind = "diamond", group = "Overall", label = "Overall",
        est = meta_df$effect_size[oi], ll = meta_df$LL[oi], ul = meta_df$UL[oi],
        pi_ll = if ("PI_LL" %in% names(meta_df)) meta_df$PI_LL[oi] else NA_real_,
        pi_ul = if ("PI_UL" %in% names(meta_df)) meta_df$PI_UL[oi] else NA_real_,
        fe_est = if ("FE_effect_size" %in% names(meta_df)) meta_df$FE_effect_size[oi] else NA_real_,
        fe_w = if ("FE_CI_width" %in% names(meta_df)) meta_df$FE_CI_width[oi] else NA_real_
      )
    }
    if (!is.null(diff_df) && nrow(diff_df) >= 3L) {
      di <- nrow(diff_df)
      entries[[length(entries) + 1L]] <- list(
        kind = "difference", group = "Difference",
        label = paste0("Diff: ", as.character(diff_df$moderator_level[di])),
        est = diff_df$effect_size[di], ll = diff_df$LL[di], ul = diff_df$UL[di]
      )
    }
  } else {
    for (i in seq_len(nrow(raw_df))) {
      entries[[length(entries) + 1L]] <- list(
        kind = "study", group = "Study", label = as.character(raw_df$label[i]),
        est = raw_df$effect_size[i], ll = raw_df$LL[i], ul = raw_df$UL[i],
        weight = if ("weight" %in% names(raw_df)) raw_df$weight[i] else 1.0
      )
    }
    for (i in seq_len(nrow(meta_df))) {
      entries[[length(entries) + 1L]] <- list(
        kind = "diamond", group = "Overall", label = "Overall",
        est = meta_df$effect_size[i], ll = meta_df$LL[i], ul = meta_df$UL[i],
        pi_ll = if ("PI_LL" %in% names(meta_df)) meta_df$PI_LL[i] else NA_real_,
        pi_ul = if ("PI_UL" %in% names(meta_df)) meta_df$PI_UL[i] else NA_real_,
        fe_est = if ("FE_effect_size" %in% names(meta_df)) meta_df$FE_effect_size[i] else NA_real_,
        fe_w = if ("FE_CI_width" %in% names(meta_df)) meta_df$FE_CI_width[i] else NA_real_
      )
    }
  }

  n_rows <- length(entries)
  y_pos_vec <- rev(seq_len(n_rows))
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
      ci_rows[[length(ci_rows) + 1L]] <- data.frame(
        y = yp, ci_str = sprintf("%.2f [%.2f, %.2f]", est, ll, ul), stringsAsFactors = FALSE
      )
    }

    if (identical(e$kind, "study")) {
      wt <- as.numeric(e$weight %||% 1.0)
      if (!is.finite(wt) || wt <= 0) wt <- 1.0
      st_rows[[length(st_rows) + 1L]] <- data.frame(
        y = yp, label = e$label, group = e$group,
        est = est, ll = ll, ul = ul, weight = wt, stringsAsFactors = FALSE
      )
    } else if (identical(e$kind, "diamond")) {
      if (is.finite(ll) && is.finite(est) && is.finite(ul)) {
        did <- paste0("d_", idx)
        dp_rows[[length(dp_rows) + 1L]] <- data.frame(
          id    = rep(did, 3L),
          group = rep(e$group, 3L),
          x     = c(ll, est, ul),
          y_mid = rep(yp, 3L),
          y_hi  = c(yp, yp + dh, yp),
          y_lo  = c(yp, yp - dh, yp),
          stringsAsFactors = FALSE
        )
        dt_rows[[length(dt_rows) + 1L]] <- data.frame(
          y = yp, label = e$label, group = e$group, est = est, ll = ll, ul = ul, stringsAsFactors = FALSE
        )
      }
      if (compare_fe_re && is.finite(e$fe_est) && is.finite(e$fe_w) && e$fe_w > 0) {
        fe_ll <- e$fe_est - 0.5 * e$fe_w
        fe_ul <- e$fe_est + 0.5 * e$fe_w
        all_x <- c(all_x, fe_ll, fe_ul)
        pi_rows[[length(pi_rows) + 1L]] <- data.frame(y = yp - dh * 0.7, lo = fe_ll, hi = fe_ul, stringsAsFactors = FALSE)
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

  x_dom <- .vl_safe_domain(
    all_x,
    lo_override = .numeric_fix(opts$xmin, NULL),
    hi_override = .numeric_fix(opts$xmax, NULL),
    pad_frac    = 0.10
  )
  x_text <- x_dom[2L]
  if (report_cis) {
    span <- x_dom[2L] - x_dom[1L]
    x_text <- x_dom[2L] + 0.03 * span
    x_dom <- c(x_dom[1L], x_dom[2L] + 0.38 * span)
  }

  eff_x <- .text_fix(opts$xlab, effect_title)
  x_axis <- .vl_axis_obj(eff_x, tick_count = .numeric_fix(opts$xbreaks, NULL))
  x_scale <- jaspGraphsNg::vl_scale(domain = x_dom)

  y_dom <- c(0.2, as.numeric(n_rows) + 0.8)
  y_ticks <- seq_len(n_rows)
  # Match y_ticks (1..n_rows) to labels (entries are top-to-bottom: idx=1 -> y=n_rows)
  y_axis <- .vl_axis_obj(
    "",
    values     = y_ticks,
    label_expr = .vl_label_expr_map(rev(y_pos_vec), rev(y_lbl_vec)),
    grid       = FALSE
  )
  y_scale <- jaspGraphsNg::vl_scale(domain = y_dom)

  col_enc <- if (isTRUE(has_moderator)) {
    grp_order <- unique(vapply(entries, function(e) as.character(e$group), character(1L)))
    jaspGraphsNg::vl_n(
      "group",
      sort   = grp_order,
      title  = "Group",
      legend = jaspGraphsNg::vl_legend(title = "Group")
    )
  } else {
    NULL
  }

  layers <- list()

  if (mark_zero) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(x0 = 0.0)) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 4), strokeWidth = 1.2, opacity = 0.65, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = jaspGraphsNg::vl_q("x0", scale = x_scale, axis = x_axis))
  }

  if (length(pi_rows) > 0L) {
    pidf <- do.call(rbind, pi_rows)
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pidf) |>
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
    sq_enc <- list(
      x    = jaspGraphsNg::vl_q("est", scale = x_scale, axis = x_axis),
      y    = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis),
      size = jaspGraphsNg::vl_q("weight", legend = NULL, scale = jaspGraphsNg::vl_scale(range = c(30, 170))),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("label:N", title = "Study"),
        jaspGraphsNg::vl_tooltip("est:Q", title = effect_title, format = ".4f"),
        jaspGraphsNg::vl_tooltip("ll:Q", title = "CI LL", format = ".4f"),
        jaspGraphsNg::vl_tooltip("ul:Q", title = "CI UL", format = ".4f"),
        jaspGraphsNg::vl_tooltip("weight:Q", title = "Weight", format = ".2f")
      )
    )
    if (!is.null(col_enc)) sq_enc$color <- col_enc
    layers[[length(layers) + 1L]] <- do.call(
      jaspGraphsNg::vl_encode,
      c(list(jaspGraphsNg::vl_chart(stdf) |> jaspGraphsNg::vl_mark_point(shape = "square", filled = TRUE, clip = TRUE)), sq_enc)
    )
  }

  if (length(dp_rows) > 0L) {
    dpdf <- do.call(rbind, dp_rows)
    for (y2_col in c("y_hi", "y_lo")) {
      d_enc <- list(
        x      = jaspGraphsNg::vl_q("x", scale = x_scale, axis = x_axis),
        y      = jaspGraphsNg::vl_q("y_mid", scale = y_scale, axis = y_axis),
        y2     = jaspGraphsNg::vl_field(y2_col),
        detail = jaspGraphsNg::vl_n("id")
      )
      if (!is.null(col_enc)) d_enc$color <- col_enc
      layers[[length(layers) + 1L]] <- do.call(
        jaspGraphsNg::vl_encode,
        c(list(jaspGraphsNg::vl_chart(dpdf) |> jaspGraphsNg::vl_mark_area(opacity = 0.85, clip = TRUE)), d_enc)
      )
    }
    dtdf <- do.call(rbind, dt_rows)
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(dtdf) |>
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
    diff_enc <- list(
      x = jaspGraphsNg::vl_q("est", scale = x_scale, axis = x_axis),
      y = jaspGraphsNg::vl_q("y", scale = y_scale, axis = y_axis),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("label:N", title = "Contrast"),
        jaspGraphsNg::vl_tooltip("est:Q", title = "Difference", format = ".4f"),
        jaspGraphsNg::vl_tooltip("ll:Q", title = "CI LL", format = ".4f"),
        jaspGraphsNg::vl_tooltip("ul:Q", title = "CI UL", format = ".4f")
      )
    )
    if (!is.null(col_enc)) diff_enc$color <- col_enc
    layers[[length(layers) + 1L]] <- do.call(
      jaspGraphsNg::vl_encode,
      c(list(jaspGraphsNg::vl_chart(dfdf) |> jaspGraphsNg::vl_mark_point(shape = "triangle-up", filled = TRUE, size = 95, clip = TRUE)), diff_enc)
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

  w <- .clamp_dim(opts$width, 360L, 950L, 600L)
  h_px <- .clamp_dim(max(as.integer(opts$height %||% 480L), n_rows * 24L + 80L), 240L, 950L, 480L)
  spec <- jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(width = w, height = h_px)
  if (!is.null(col_enc)) {
    spec <- spec |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
  }
  spec
}
