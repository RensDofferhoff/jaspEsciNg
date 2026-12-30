# Strict declarative QML option schemas (`jaspNg::jasp_options`) for all 16 ESCI analyses.
# Covers every direct QML control and every `Esci.*` subcomponent control, including
# dotted axis font names via `alias = "..."` and exact enum values verified by `jasp_check()`.

.ESCI_COLOR_CHOICES <- c(
  "black", "#00C2F9", "#008DF9", "#009F81", "#FF5AAF", "#9F0162", "#A40122",
  "#00FCCF", "#FF6E3A", "#FFB2FD", "#8400CD", "#E20134", "#FFC33B", "white", "NA",
  paste0("gray", seq(0L, 100L, by = 5L))
)

.ESCI_SHAPE_CHOICES <- c("circle filled", "square filled", "diamond filled", "triangle filled")
.ESCI_LINETYPE_CHOICES <- c("solid", "dotted", "dotdash", "dashed", "blank")

.merge_opt_fields <- function(...) {
  parts <- list(...)
  out <- list()
  for (p in parts) {
    if (is.null(p) || length(p) == 0L) next
    for (nm in names(p)) {
      if (!(nm %in% names(out))) {
        out[[nm]] <- p[[nm]]
      }
    }
  }
  do.call(jaspNg::jasp_options, out)
}

.opt_raw_or_summary <- function() {
  list(
    switch = jaspNg::opt_enum(c("from_raw", "from_summary"), default = "from_raw")
  )
}

.opt_conf_level <- function() {
  list(
    conf_level = jaspNg::opt_ci(default = 0.95)
  )
}

.opt_he_options <- function() {
  list(
    evaluate_hypotheses = jaspNg::opt_bool(default = FALSE),
    null_value          = jaspNg::opt_number(default = 0),
    null_boundary       = jaspNg::opt_number(default = 0),
    rope_units          = jaspNg::opt_enum(c("raw", "sd"), default = "raw"),
    null_color          = jaspNg::opt_string(default = "#A40122")
  )
}

.opt_figure_options <- function(default_width = 300L, default_height = 400L) {
  list(
    width                  = jaspNg::opt_int(default = as.integer(default_width)),
    height                 = jaspNg::opt_int(default = as.integer(default_height)),
    ylab                   = jaspNg::opt_string(default = "auto"),
    axis_text_y            = jaspNg::opt_int(default = 14L, alias = "axis.text.y"),
    axis_title_y           = jaspNg::opt_int(default = 15L, alias = "axis.title.y"),
    ymin                   = jaspNg::opt_string(default = "auto"),
    ymax                   = jaspNg::opt_string(default = "auto"),
    ybreaks                = jaspNg::opt_string(default = "auto"),
    xlab                   = jaspNg::opt_string(default = "auto"),
    axis_text_x            = jaspNg::opt_int(default = 14L, alias = "axis.text.x"),
    axis_title_x           = jaspNg::opt_int(default = 15L, alias = "axis.title.x"),
    simple_contrast_labels = jaspNg::opt_bool(default = TRUE),
    difference_axis_units  = jaspNg::opt_enum(c("raw", "sd"), default = "raw"),
    difference_axis_breaks = jaspNg::opt_string(default = "5"),
    error_scale            = jaspNg::opt_number(default = 0.20),
    error_layout           = jaspNg::opt_enum(c("halfeye", "eye", "none"), default = "halfeye"),
    data_layout            = jaspNg::opt_enum(c("random", "swarm", "none"), default = "random"),
    data_spread            = jaspNg::opt_number(default = 0.25),
    error_nudge            = jaspNg::opt_number(default = 0.30)
  )
}

.opt_scatterplot_options <- function() {
  list(
    sp_plot_width   = jaspNg::opt_int(default = 650L),
    sp_plot_height  = jaspNg::opt_int(default = 650L),
    histogram_bins  = jaspNg::opt_int(default = 12L),
    sp_ylab         = jaspNg::opt_string(default = "auto"),
    sp_axis_text_y  = jaspNg::opt_int(default = 14L, alias = "sp_axis.text.y"),
    sp_axis_title_y = jaspNg::opt_int(default = 15L, alias = "sp_axis.title.y"),
    sp_ymin         = jaspNg::opt_string(default = "auto"),
    sp_ymax         = jaspNg::opt_string(default = "auto"),
    sp_ybreaks      = jaspNg::opt_string(default = "auto"),
    sp_xlab         = jaspNg::opt_string(default = "auto"),
    sp_axis_text_x  = jaspNg::opt_int(default = 14L, alias = "sp_axis.text.x"),
    sp_axis_title_x = jaspNg::opt_int(default = 15L, alias = "sp_axis.title.x"),
    sp_xmin         = jaspNg::opt_string(default = "auto"),
    sp_xmax         = jaspNg::opt_string(default = "auto"),
    sp_xbreaks      = jaspNg::opt_string(default = "auto"),
    show_mean_lines = jaspNg::opt_bool(default = FALSE),
    plot_as_z       = jaspNg::opt_bool(default = FALSE),
    show_r          = jaspNg::opt_bool(default = FALSE)
  )
}

.opt_aesthetics_summary <- function() {
  list(
    shape_summary = jaspNg::opt_string(default = "circle filled"),
    size_summary  = jaspNg::opt_int(default = 4L),
    color_summary = jaspNg::opt_string(default = "#008DF9"),
    fill_summary  = jaspNg::opt_string(default = "#008DF9"),
    alpha_summary = jaspNg::opt_number(default = 0)
  )
}

.opt_aesthetics_summary_by_group <- function() {
  list(
    shape_summary_reference  = jaspNg::opt_string(default = "circle filled"),
    shape_summary_comparison = jaspNg::opt_string(default = "circle filled"),
    shape_summary_difference = jaspNg::opt_string(default = "triangle filled"),
    size_summary_reference   = jaspNg::opt_int(default = 4L),
    size_summary_comparison  = jaspNg::opt_int(default = 4L),
    size_summary_difference  = jaspNg::opt_int(default = 4L),
    color_summary_reference  = jaspNg::opt_string(default = "#008DF9"),
    color_summary_comparison = jaspNg::opt_string(default = "#009F81"),
    color_summary_difference = jaspNg::opt_string(default = "black"),
    fill_summary_reference   = jaspNg::opt_string(default = "#008DF9"),
    fill_summary_comparison  = jaspNg::opt_string(default = "#009F81"),
    fill_summary_difference  = jaspNg::opt_string(default = "black"),
    alpha_summary_reference  = jaspNg::opt_number(default = 0),
    alpha_summary_comparison = jaspNg::opt_number(default = 0),
    alpha_summary_difference = jaspNg::opt_number(default = 0)
  )
}

.opt_aesthetics_all <- function() {
  list(
    shape_summary_reference     = jaspNg::opt_string(default = "circle filled"),
    shape_summary_comparison    = jaspNg::opt_string(default = "circle filled"),
    shape_summary_difference    = jaspNg::opt_string(default = "triangle filled"),
    shape_summary_unused        = jaspNg::opt_string(default = "circle filled"),
    size_summary_reference      = jaspNg::opt_int(default = 4L),
    size_summary_comparison     = jaspNg::opt_int(default = 4L),
    size_summary_difference     = jaspNg::opt_int(default = 4L),
    size_summary_unused         = jaspNg::opt_int(default = 4L),
    color_summary_reference     = jaspNg::opt_string(default = "#008DF9"),
    color_summary_comparison    = jaspNg::opt_string(default = "#009F81"),
    color_summary_difference    = jaspNg::opt_string(default = "black"),
    color_summary_unused        = jaspNg::opt_string(default = "gray50"),
    fill_summary_reference      = jaspNg::opt_string(default = "#008DF9"),
    fill_summary_comparison     = jaspNg::opt_string(default = "#009F81"),
    fill_summary_difference     = jaspNg::opt_string(default = "black"),
    fill_summary_unused         = jaspNg::opt_string(default = "gray50"),
    alpha_summary_reference     = jaspNg::opt_number(default = 0),
    alpha_summary_comparison    = jaspNg::opt_number(default = 0),
    alpha_summary_difference    = jaspNg::opt_number(default = 0),
    alpha_summary_unused        = jaspNg::opt_number(default = 0),
    linetype_summary_reference  = jaspNg::opt_string(default = "solid"),
    linetype_summary_comparison = jaspNg::opt_string(default = "solid"),
    linetype_summary_difference = jaspNg::opt_string(default = "solid"),
    linetype_summary_unused     = jaspNg::opt_string(default = "solid"),
    size_interval_reference     = jaspNg::opt_number(default = 3),
    size_interval_comparison    = jaspNg::opt_number(default = 3),
    size_interval_difference    = jaspNg::opt_number(default = 3),
    size_interval_unused        = jaspNg::opt_number(default = 3),
    color_interval_reference    = jaspNg::opt_string(default = "black"),
    color_interval_comparison   = jaspNg::opt_string(default = "black"),
    color_interval_difference   = jaspNg::opt_string(default = "black"),
    color_interval_unused       = jaspNg::opt_string(default = "gray50"),
    alpha_interval_reference    = jaspNg::opt_number(default = 0),
    alpha_interval_comparison   = jaspNg::opt_number(default = 0),
    alpha_interval_difference   = jaspNg::opt_number(default = 0),
    alpha_interval_unused       = jaspNg::opt_number(default = 0),
    fill_error_reference        = jaspNg::opt_string(default = "#008DF9"),
    fill_error_comparison       = jaspNg::opt_string(default = "#009F81"),
    fill_error_difference       = jaspNg::opt_string(default = "black"),
    fill_error_unused           = jaspNg::opt_string(default = "gray50"),
    alpha_error_reference       = jaspNg::opt_number(default = 0),
    alpha_error_comparison      = jaspNg::opt_number(default = 0),
    alpha_error_difference      = jaspNg::opt_number(default = 0),
    alpha_error_unused          = jaspNg::opt_number(default = 0),
    shape_raw_reference         = jaspNg::opt_string(default = "circle filled"),
    shape_raw_comparison        = jaspNg::opt_string(default = "circle filled"),
    shape_raw_difference        = jaspNg::opt_string(default = "circle filled"),
    shape_raw_unused            = jaspNg::opt_string(default = "circle filled"),
    size_raw_reference          = jaspNg::opt_int(default = 2L),
    size_raw_comparison         = jaspNg::opt_int(default = 2L),
    size_raw_difference         = jaspNg::opt_int(default = 2L),
    size_raw_unused             = jaspNg::opt_int(default = 1L),
    color_raw_reference         = jaspNg::opt_string(default = "#008DF9"),
    color_raw_comparison        = jaspNg::opt_string(default = "#009F81"),
    color_raw_difference        = jaspNg::opt_string(default = "black"),
    color_raw_unused            = jaspNg::opt_string(default = "gray50"),
    fill_raw_reference          = jaspNg::opt_string(default = "#008DF9"),
    fill_raw_comparison         = jaspNg::opt_string(default = "#009F81"),
    fill_raw_difference         = jaspNg::opt_string(default = "black"),
    fill_raw_unused             = jaspNg::opt_string(default = "gray50"),
    alpha_raw_reference         = jaspNg::opt_number(default = 0),
    alpha_raw_comparison        = jaspNg::opt_number(default = 0),
    alpha_raw_difference        = jaspNg::opt_number(default = 0),
    alpha_raw_unused            = jaspNg::opt_number(default = 0)
  )
}

.opt_meta_figure_options <- function() {
  list(
    width               = jaspNg::opt_int(default = 600L),
    height              = jaspNg::opt_int(default = 750L),
    meta_diamond_height = jaspNg::opt_number(default = 0.25),
    report_CIs          = jaspNg::opt_bool(default = FALSE),
    axis_text_y         = jaspNg::opt_int(default = 14L, alias = "axis.text.y"),
    xlab                = jaspNg::opt_string(default = "auto"),
    axis_text_x         = jaspNg::opt_int(default = 14L, alias = "axis.text.x"),
    axis_title_x        = jaspNg::opt_int(default = 15L, alias = "axis.title.x"),
    xmin                = jaspNg::opt_string(default = "auto"),
    xmax                = jaspNg::opt_string(default = "auto"),
    xbreaks             = jaspNg::opt_string(default = "auto"),
    mark_zero           = jaspNg::opt_bool(default = FALSE),
    dlab                = jaspNg::opt_string(default = "auto"),
    dmin                = jaspNg::opt_string(default = "auto"),
    dmax                = jaspNg::opt_string(default = "auto"),
    dbreaks             = jaspNg::opt_string(default = "auto"),
    size_base           = jaspNg::opt_number(default = 2),
    size_multiplier     = jaspNg::opt_number(default = 3)
  )
}

.opt_meta_aesthetics <- function() {
  list(
    shape_raw_reference         = jaspNg::opt_string(default = "square filled"),
    shape_raw_comparison        = jaspNg::opt_string(default = "square filled"),
    shape_summary_difference    = jaspNg::opt_string(default = "triangle filled"),
    shape_raw_unused            = jaspNg::opt_string(default = "square filled"),
    color_raw_reference         = jaspNg::opt_string(default = "#008DF9"),
    color_raw_comparison        = jaspNg::opt_string(default = "#009F81"),
    color_summary_difference    = jaspNg::opt_string(default = "black"),
    color_raw_unused            = jaspNg::opt_string(default = "gray50"),
    fill_raw_reference          = jaspNg::opt_string(default = "#008DF9"),
    fill_raw_comparison         = jaspNg::opt_string(default = "#009F81"),
    fill_summary_difference     = jaspNg::opt_string(default = "black"),
    fill_raw_unused             = jaspNg::opt_string(default = "gray50"),
    alpha_raw_reference         = jaspNg::opt_number(default = 0),
    alpha_raw_comparison        = jaspNg::opt_number(default = 0),
    alpha_summary_difference    = jaspNg::opt_number(default = 0),
    alpha_raw_unused            = jaspNg::opt_number(default = 0),
    linetype_raw_reference      = jaspNg::opt_string(default = "solid"),
    linetype_raw_comparison     = jaspNg::opt_string(default = "solid"),
    linetype_summary_difference = jaspNg::opt_string(default = "solid"),
    linetype_raw_unused         = jaspNg::opt_string(default = "solid"),
    size_interval_reference     = jaspNg::opt_number(default = 0.50),
    size_interval_comparison    = jaspNg::opt_number(default = 0.50),
    size_interval_difference    = jaspNg::opt_number(default = 0.50),
    size_interval_unused        = jaspNg::opt_number(default = 0.50),
    color_interval_reference    = jaspNg::opt_string(default = "black"),
    color_interval_comparison   = jaspNg::opt_string(default = "black"),
    color_interval_difference   = jaspNg::opt_string(default = "black"),
    color_interval_unused       = jaspNg::opt_string(default = "gray50"),
    alpha_interval_reference    = jaspNg::opt_number(default = 0),
    alpha_interval_comparison   = jaspNg::opt_number(default = 0),
    alpha_interval_difference   = jaspNg::opt_number(default = 0),
    alpha_interval_unused       = jaspNg::opt_number(default = 0),
    color_summary_overall       = jaspNg::opt_string(default = "black"),
    fill_summary_overall        = jaspNg::opt_string(default = "black"),
    alpha_summary_overall       = jaspNg::opt_number(default = 0),
    color_summary_reference     = jaspNg::opt_string(default = "#008DF9"),
    fill_summary_reference      = jaspNg::opt_string(default = "#008DF9"),
    alpha_summary_reference     = jaspNg::opt_number(default = 0),
    color_summary_comparison    = jaspNg::opt_string(default = "#009F81"),
    fill_summary_comparison     = jaspNg::opt_string(default = "#009F81"),
    alpha_summary_comparison    = jaspNg::opt_number(default = 0),
    color_summary_unused        = jaspNg::opt_string(default = "gray50"),
    fill_summary_unused         = jaspNg::opt_string(default = "gray50"),
    alpha_summary_unused        = jaspNg::opt_number(default = 0)
  )
}

# ── 1. Describe ───────────────────────────────────────────────────────────────

DescribeOptions <- .merge_opt_fields(
  list(
    outcome_variable = jaspNg::opt_var(default = NULL),
    show_details     = jaspNg::opt_bool(default = FALSE),
    mark_mean        = jaspNg::opt_bool(default = FALSE),
    mark_median      = jaspNg::opt_bool(default = FALSE),
    mark_sd          = jaspNg::opt_bool(default = FALSE),
    mark_quartiles   = jaspNg::opt_bool(default = FALSE),
    mark_z_lines     = jaspNg::opt_bool(default = FALSE),
    mark_percentile  = jaspNg::opt_number(default = 0),
    color            = jaspNg::opt_string(default = "black"),
    fill_regular     = jaspNg::opt_string(default = "#008DF9"),
    fill_highlighted = jaspNg::opt_string(default = "#E20134")
  ),
  .opt_conf_level(),
  .opt_scatterplot_options()
)

# ── 2. Means and Medians (5 analyses) ─────────────────────────────────────────

MdiffOneOptions <- .merge_opt_fields(
  list(
    outcome_variable      = jaspNg::opt_vars(default = character(0)),
    mean                  = jaspNg::opt_number(default = 10.1),
    sd                    = jaspNg::opt_number(default = 3),
    n                     = jaspNg::opt_int(default = 20L),
    outcome_variable_name = jaspNg::opt_string(default = ""),
    summary_dirty         = jaspNg::opt_bool(default = FALSE),
    effect_size           = jaspNg::opt_enum(c("mean", "median"), default = "mean"),
    show_details          = jaspNg::opt_bool(default = FALSE),
    show_calculations     = jaspNg::opt_bool(default = FALSE),
    linetype_summary      = jaspNg::opt_string(default = "solid"),
    size_interval         = jaspNg::opt_int(default = 3L),
    color_interval        = jaspNg::opt_string(default = "black"),
    alpha_interval        = jaspNg::opt_number(default = 0),
    fill_error            = jaspNg::opt_string(default = "#008DF9"),
    alpha_error           = jaspNg::opt_number(default = 0),
    shape_raw             = jaspNg::opt_string(default = "circle filled"),
    size_raw              = jaspNg::opt_int(default = 2L),
    color_raw             = jaspNg::opt_string(default = "#008DF9"),
    fill_raw              = jaspNg::opt_string(default = "#008DF9"),
    alpha_raw             = jaspNg::opt_number(default = 0)
  ),
  .opt_raw_or_summary(),
  .opt_conf_level(),
  .opt_figure_options(),
  .opt_aesthetics_summary(),
  .opt_he_options()
)

MdiffTwoOptions <- .merge_opt_fields(
  list(
    outcome_variable        = jaspNg::opt_vars(default = character(0)),
    grouping_variable       = jaspNg::opt_var(default = NULL),
    switch_comparison_order = jaspNg::opt_bool(default = FALSE),
    reference_level_name    = jaspNg::opt_string(default = ""),
    comparison_level_name   = jaspNg::opt_string(default = ""),
    reference_mean          = jaspNg::opt_number(default = 10),
    comparison_mean         = jaspNg::opt_number(default = 12),
    reference_sd            = jaspNg::opt_number(default = 3),
    comparison_sd           = jaspNg::opt_number(default = 3),
    reference_n             = jaspNg::opt_int(default = 20L),
    comparison_n            = jaspNg::opt_int(default = 20L),
    outcome_variable_name   = jaspNg::opt_string(default = ""),
    grouping_variable_name  = jaspNg::opt_string(default = ""),
    summary_dirty           = jaspNg::opt_bool(default = FALSE),
    effect_size             = jaspNg::opt_enum(c("mean_difference", "median_difference"), default = "mean_difference"),
    assume_equal_variance   = jaspNg::opt_bool(default = TRUE),
    show_details            = jaspNg::opt_bool(default = FALSE),
    show_calculations       = jaspNg::opt_bool(default = FALSE),
    show_ratio              = jaspNg::opt_bool(default = FALSE)
  ),
  .opt_raw_or_summary(),
  .opt_conf_level(),
  .opt_figure_options(default_width = 500L, default_height = 400L),
  .opt_aesthetics_all(),
  .opt_he_options()
)

MdiffPairedOptions <- .merge_opt_fields(
  list(
    reference_measure       = jaspNg::opt_var(default = NULL),
    comparison_measure      = jaspNg::opt_var(default = NULL),
    reference_measure_name  = jaspNg::opt_string(default = ""),
    comparison_measure_name = jaspNg::opt_string(default = ""),
    reference_mean          = jaspNg::opt_number(default = 10),
    comparison_mean         = jaspNg::opt_number(default = 12),
    reference_sd            = jaspNg::opt_number(default = 2.1),
    comparison_sd           = jaspNg::opt_number(default = 2.2),
    n                       = jaspNg::opt_int(default = 20L),
    summary_dirty           = jaspNg::opt_bool(default = FALSE),
    enter_r_or_sdiff        = jaspNg::opt_enum(c("enter_r", "enter_sdiff"), default = "enter_r"),
    correlation             = jaspNg::opt_number(default = 0.7),
    sdiff                   = jaspNg::opt_number(default = 1.67),
    effect_size             = jaspNg::opt_enum(c("mean_difference", "median_difference"), default = "mean_difference"),
    show_details            = jaspNg::opt_bool(default = FALSE),
    show_calculations       = jaspNg::opt_bool(default = FALSE),
    show_ratio              = jaspNg::opt_bool(default = FALSE)
  ),
  .opt_raw_or_summary(),
  .opt_conf_level(),
  .opt_figure_options(default_width = 500L, default_height = 400L),
  .opt_aesthetics_all(),
  .opt_he_options()
)

MdiffIndContrastOptions <- .merge_opt_fields(
  list(
    outcome_variable         = jaspNg::opt_vars(default = character(0)),
    grouping_variable        = jaspNg::opt_var(default = NULL),
    grouping_variable_levels = jaspNg::opt_var(default = NULL),
    means                    = jaspNg::opt_var(default = NULL),
    sds                      = jaspNg::opt_var(default = NULL),
    ns                       = jaspNg::opt_var(default = NULL),
    outcome_variable_name    = jaspNg::opt_string(default = ""),
    grouping_variable_name   = jaspNg::opt_string(default = ""),
    summary_dirty            = jaspNg::opt_bool(default = FALSE),
    reference_labels         = jaspNg::opt_string(default = ""),
    comparison_labels        = jaspNg::opt_string(default = ""),
    effect_size              = jaspNg::opt_enum(c("mean_difference", "median_difference"), default = "mean_difference"),
    assume_equal_variance    = jaspNg::opt_bool(default = TRUE),
    show_details             = jaspNg::opt_bool(default = FALSE),
    mixed                    = jaspNg::opt_bool(default = FALSE),
    switch_comparison_order  = jaspNg::opt_bool(default = FALSE)
  ),
  .opt_raw_or_summary(),
  .opt_conf_level(),
  .opt_figure_options(default_width = 550L, default_height = 400L),
  .opt_aesthetics_all(),
  .opt_he_options()
)

Mdiff2x2Options <- .merge_opt_fields(
  list(
    design                   = jaspNg::opt_enum(c("fully_between", "mixed"), default = "fully_between"),
    outcome_variable         = jaspNg::opt_var(default = NULL),
    grouping_variable_A      = jaspNg::opt_var(default = NULL),
    grouping_variable_B      = jaspNg::opt_var(default = NULL),
    A_label                  = jaspNg::opt_string(default = ""),
    B_label                  = jaspNg::opt_string(default = ""),
    A1_label                 = jaspNg::opt_string(default = ""),
    A2_label                 = jaspNg::opt_string(default = ""),
    B1_label                 = jaspNg::opt_string(default = ""),
    B2_label                 = jaspNg::opt_string(default = ""),
    A1B1_mean                = jaspNg::opt_number(default = 10),
    A2B1_mean                = jaspNg::opt_number(default = 10),
    A1B2_mean                = jaspNg::opt_number(default = 15),
    A2B2_mean                = jaspNg::opt_number(default = 10),
    A1B1_sd                  = jaspNg::opt_number(default = 2.1),
    A2B1_sd                  = jaspNg::opt_number(default = 2.2),
    A1B2_sd                  = jaspNg::opt_number(default = 2.3),
    A2B2_sd                  = jaspNg::opt_number(default = 2.4),
    A1B1_n                   = jaspNg::opt_int(default = 20L),
    A2B1_n                   = jaspNg::opt_int(default = 20L),
    A1B2_n                   = jaspNg::opt_int(default = 20L),
    A2B2_n                   = jaspNg::opt_int(default = 20L),
    outcome_variable_name_bs = jaspNg::opt_string(default = ""),
    summary_dirty            = jaspNg::opt_bool(default = FALSE),
    outcome_variable_level1  = jaspNg::opt_var(default = NULL),
    outcome_variable_level2  = jaspNg::opt_var(default = NULL),
    grouping_variable        = jaspNg::opt_var(default = NULL),
    repeated_measures_name   = jaspNg::opt_string(default = ""),
    outcome_variable_name    = jaspNg::opt_string(default = ""),
    effect_size              = jaspNg::opt_enum(c("mean_difference", "median_difference"), default = "mean_difference"),
    assume_equal_variance    = jaspNg::opt_bool(default = TRUE),
    show_details             = jaspNg::opt_bool(default = FALSE),
    show_interaction_plot    = jaspNg::opt_bool(default = FALSE),
    show_CI                  = jaspNg::opt_bool(default = FALSE)
  ),
  .opt_raw_or_summary(),
  .opt_conf_level(),
  .opt_figure_options(default_width = 550L, default_height = 400L),
  .opt_aesthetics_all(),
  .opt_he_options()
)

# ── 3. Correlations (2 analyses) ──────────────────────────────────────────────

EstimateROptions <- .merge_opt_fields(
  list(
    x                              = jaspNg::opt_var(default = NULL),
    y                              = jaspNg::opt_var(default = NULL),
    r                              = jaspNg::opt_number(default = 0.5),
    n                              = jaspNg::opt_int(default = 20L),
    x_variable_name                = jaspNg::opt_string(default = ""),
    y_variable_name                = jaspNg::opt_string(default = ""),
    summary_dirty                  = jaspNg::opt_bool(default = FALSE),
    show_details                   = jaspNg::opt_bool(default = FALSE),
    do_regression                  = jaspNg::opt_bool(default = FALSE),
    show_line                      = jaspNg::opt_bool(default = FALSE),
    show_line_CI                   = jaspNg::opt_bool(default = FALSE),
    show_residuals                 = jaspNg::opt_bool(default = FALSE),
    show_PI                        = jaspNg::opt_bool(default = FALSE),
    predict_from_x                 = jaspNg::opt_string(default = ""),
    sp_shape_raw_reference         = jaspNg::opt_string(default = "circle filled"),
    sp_size_raw_reference          = jaspNg::opt_int(default = 3L),
    sp_color_raw_reference         = jaspNg::opt_string(default = "#008DF9"),
    sp_fill_raw_reference          = jaspNg::opt_string(default = "#008DF9"),
    sp_alpha_raw_reference         = jaspNg::opt_number(default = 75),
    sp_linetype_summary_reference  = jaspNg::opt_string(default = "solid"),
    sp_linetype_PI_reference       = jaspNg::opt_string(default = "dashed"),
    sp_linetype_residual_reference = jaspNg::opt_string(default = "dotted"),
    sp_size_summary_reference      = jaspNg::opt_int(default = 3L),
    sp_size_PI_reference           = jaspNg::opt_int(default = 2L),
    sp_size_residual_reference     = jaspNg::opt_int(default = 1L),
    sp_color_summary_reference     = jaspNg::opt_string(default = "black"),
    sp_color_PI_reference          = jaspNg::opt_string(default = "black"),
    sp_color_residual_reference    = jaspNg::opt_string(default = "gray50"),
    sp_alpha_summary_reference     = jaspNg::opt_number(default = 75),
    sp_alpha_PI_reference          = jaspNg::opt_number(default = 0),
    sp_alpha_residual_reference    = jaspNg::opt_number(default = 0),
    sp_prediction_label            = jaspNg::opt_int(default = 5L),
    sp_prediction_color            = jaspNg::opt_string(default = "#E20134"),
    sp_linetype_ref                = jaspNg::opt_string(default = "dashed"),
    sp_linetype_PI                 = jaspNg::opt_string(default = "solid"),
    sp_linetype_CI                 = jaspNg::opt_string(default = "solid"),
    sp_size_ref                    = jaspNg::opt_int(default = 1L),
    sp_size_PI                     = jaspNg::opt_int(default = 2L),
    sp_size_CI                     = jaspNg::opt_int(default = 4L),
    sp_color_ref                   = jaspNg::opt_string(default = "black"),
    sp_color_PI                    = jaspNg::opt_string(default = "#E20134"),
    sp_color_CI                    = jaspNg::opt_string(default = "#008DF9"),
    sp_alpha_ref                   = jaspNg::opt_number(default = 0),
    sp_alpha_PI                    = jaspNg::opt_number(default = 0),
    sp_alpha_CI                    = jaspNg::opt_number(default = 0),
    linetype_summary               = jaspNg::opt_string(default = "solid"),
    size_interval                  = jaspNg::opt_int(default = 3L),
    color_interval                 = jaspNg::opt_string(default = "black"),
    alpha_interval                 = jaspNg::opt_number(default = 0)
  ),
  .opt_raw_or_summary(),
  .opt_conf_level(),
  .opt_scatterplot_options(),
  .opt_figure_options(),
  .opt_aesthetics_summary(),
  .opt_he_options()
)

EstimateRdiffTwoOptions <- .merge_opt_fields(
  list(
    x                              = jaspNg::opt_var(default = NULL),
    y                              = jaspNg::opt_var(default = NULL),
    grouping_variable              = jaspNg::opt_var(default = NULL),
    reference_level_name           = jaspNg::opt_string(default = ""),
    comparison_level_name          = jaspNg::opt_string(default = ""),
    reference_r                    = jaspNg::opt_number(default = 0.5),
    comparison_r                   = jaspNg::opt_number(default = 0.75),
    reference_n                    = jaspNg::opt_int(default = 20L),
    comparison_n                   = jaspNg::opt_int(default = 20L),
    x_variable_name                = jaspNg::opt_string(default = ""),
    y_variable_name                = jaspNg::opt_string(default = ""),
    grouping_variable_name         = jaspNg::opt_string(default = ""),
    summary_dirty                  = jaspNg::opt_bool(default = FALSE),
    show_details                   = jaspNg::opt_bool(default = FALSE),
    show_line                      = jaspNg::opt_bool(default = FALSE),
    show_line_CI                   = jaspNg::opt_bool(default = FALSE),
    show_PI                        = jaspNg::opt_bool(default = FALSE),
    show_residuals                 = jaspNg::opt_bool(default = FALSE),
    predict_from_x                 = jaspNg::opt_string(default = ""),
    sp_shape_raw_reference         = jaspNg::opt_string(default = "circle filled"),
    sp_shape_raw_comparison        = jaspNg::opt_string(default = "circle filled"),
    shape_raw_unused               = jaspNg::opt_string(default = "circle filled"),
    sp_size_raw_reference          = jaspNg::opt_int(default = 3L),
    sp_size_raw_comparison         = jaspNg::opt_int(default = 3L),
    sp_size_raw_unused             = jaspNg::opt_int(default = 2L),
    sp_color_raw_reference         = jaspNg::opt_string(default = "#008DF9"),
    sp_color_raw_comparison        = jaspNg::opt_string(default = "#009F81"),
    sp_color_raw_unused            = jaspNg::opt_string(default = "gray50"),
    sp_fill_raw_reference          = jaspNg::opt_string(default = "#008DF9"),
    sp_fill_raw_comparison         = jaspNg::opt_string(default = "#009F81"),
    sp_fill_raw_unused             = jaspNg::opt_string(default = "gray50"),
    sp_alpha_raw_reference         = jaspNg::opt_number(default = 75),
    sp_alpha_raw_comparison        = jaspNg::opt_number(default = 75),
    sp_alpha_raw_unused            = jaspNg::opt_number(default = 75),
    sp_linetype_summary_reference  = jaspNg::opt_string(default = "solid"),
    sp_linetype_summary_comparison = jaspNg::opt_string(default = "solid"),
    sp_size_summary_reference      = jaspNg::opt_int(default = 2L),
    sp_size_summary_comparison     = jaspNg::opt_int(default = 2L),
    sp_color_summary_reference     = jaspNg::opt_string(default = "#008DF9"),
    sp_color_summary_comparison    = jaspNg::opt_string(default = "#009F81"),
    sp_alpha_summary_reference     = jaspNg::opt_number(default = 75),
    sp_alpha_summary_comparison    = jaspNg::opt_number(default = 75),
    linetype_summary_reference     = jaspNg::opt_string(default = "solid"),
    linetype_summary_comparison    = jaspNg::opt_string(default = "solid"),
    linetype_summary_difference    = jaspNg::opt_string(default = "solid")
  ),
  .opt_raw_or_summary(),
  .opt_conf_level(),
  .opt_scatterplot_options(),
  .opt_figure_options(default_width = 500L, default_height = 400L),
  .opt_aesthetics_summary_by_group(),
  .opt_he_options()
)

# ── 4. Proportions (3 analyses) ───────────────────────────────────────────────

PdiffOneOptions <- .merge_opt_fields(
  list(
    outcome_variable      = jaspNg::opt_vars(default = character(0)),
    outcome_variable_name = jaspNg::opt_string(default = ""),
    case_label            = jaspNg::opt_string(default = "Affected"),
    cases                 = jaspNg::opt_int(default = 20L),
    not_case_label        = jaspNg::opt_string(default = "Not Affected"),
    not_cases             = jaspNg::opt_int(default = 80L),
    summary_dirty         = jaspNg::opt_bool(default = FALSE),
    count_NA              = jaspNg::opt_bool(default = FALSE),
    show_details          = jaspNg::opt_bool(default = FALSE),
    plot_possible         = jaspNg::opt_bool(default = FALSE),
    linetype_summary      = jaspNg::opt_string(default = "solid")
  ),
  .opt_raw_or_summary(),
  .opt_conf_level(),
  .opt_figure_options(),
  .opt_aesthetics_summary(),
  .opt_he_options()
)

PdiffTwoOptions <- .merge_opt_fields(
  list(
    outcome_variable            = jaspNg::opt_vars(default = character(0)),
    grouping_variable           = jaspNg::opt_var(default = NULL),
    grouping_variable_name      = jaspNg::opt_string(default = ""),
    outcome_variable_name       = jaspNg::opt_string(default = ""),
    grouping_variable_level1    = jaspNg::opt_string(default = ""),
    grouping_variable_level2    = jaspNg::opt_string(default = ""),
    case_label                  = jaspNg::opt_string(default = "Sick"),
    reference_cases             = jaspNg::opt_int(default = 20L),
    comparison_cases            = jaspNg::opt_int(default = 40L),
    not_case_label              = jaspNg::opt_string(default = "Well"),
    reference_not_cases         = jaspNg::opt_int(default = 80L),
    comparison_not_cases        = jaspNg::opt_int(default = 60L),
    summary_dirty               = jaspNg::opt_bool(default = FALSE),
    count_NA                    = jaspNg::opt_bool(default = FALSE),
    show_details                = jaspNg::opt_bool(default = FALSE),
    show_ratio                  = jaspNg::opt_bool(default = FALSE),
    show_phi                    = jaspNg::opt_bool(default = FALSE),
    show_chi_square             = jaspNg::opt_bool(default = FALSE),
    chi_table_option            = jaspNg::opt_enum(c("observed", "expected", "both"), default = "both"),
    linetype_summary_reference  = jaspNg::opt_string(default = "solid"),
    linetype_summary_comparison = jaspNg::opt_string(default = "solid"),
    linetype_summary_difference = jaspNg::opt_string(default = "solid")
  ),
  .opt_raw_or_summary(),
  .opt_conf_level(),
  .opt_figure_options(default_width = 500L, default_height = 400L),
  .opt_aesthetics_summary_by_group(),
  .opt_he_options()
)

PdiffPairedOptions <- .merge_opt_fields(
  list(
    reference_measure           = jaspNg::opt_var(default = NULL),
    comparison_measure          = jaspNg::opt_var(default = NULL),
    comparison_measure_name     = jaspNg::opt_string(default = ""),
    reference_measure_name      = jaspNg::opt_string(default = ""),
    case_label                  = jaspNg::opt_string(default = "Sick"),
    not_case_label              = jaspNg::opt_string(default = "Well"),
    cases_consistent            = jaspNg::opt_int(default = 18L),
    cases_inconsistent          = jaspNg::opt_int(default = 4L),
    not_cases_inconsistent      = jaspNg::opt_int(default = 12L),
    not_cases_consistent        = jaspNg::opt_int(default = 5L),
    summary_dirty               = jaspNg::opt_bool(default = FALSE),
    show_details                = jaspNg::opt_bool(default = FALSE),
    linetype_summary_reference  = jaspNg::opt_string(default = "solid"),
    linetype_summary_comparison = jaspNg::opt_string(default = "solid"),
    linetype_summary_difference = jaspNg::opt_string(default = "solid")
  ),
  .opt_raw_or_summary(),
  .opt_conf_level(),
  .opt_figure_options(default_width = 500L, default_height = 400L),
  .opt_aesthetics_summary_by_group(),
  .opt_he_options()
)

# ── 5. Meta-Analysis (5 analyses) ─────────────────────────────────────────────

MetaMeanOptions <- .merge_opt_fields(
  list(
    switch               = jaspNg::opt_enum(c("from_raw", "from_d"), default = "from_raw"),
    means                = jaspNg::opt_var(default = NULL),
    sds                  = jaspNg::opt_var(default = NULL),
    ns                   = jaspNg::opt_var(default = NULL),
    labels               = jaspNg::opt_var(default = NULL),
    moderator            = jaspNg::opt_var(default = NULL),
    effect_label         = jaspNg::opt_string(default = "My effect"),
    reference_mean       = jaspNg::opt_string(default = ""),
    reported_effect_size = jaspNg::opt_enum(c("mean_difference", "smd_unbiased"), default = "mean_difference"),
    random_effects       = jaspNg::opt_enum(c("random_effects", "fixed_effects", "compare"), default = "random_effects"),
    show_details         = jaspNg::opt_bool(default = FALSE),
    include_PIs          = jaspNg::opt_bool(default = FALSE)
  ),
  .opt_conf_level(),
  .opt_meta_figure_options(),
  .opt_meta_aesthetics()
)

MetaMdiffTwoOptions <- .merge_opt_fields(
  list(
    switch                = jaspNg::opt_enum(c("from_raw", "from_d"), default = "from_raw"),
    reference_means       = jaspNg::opt_var(default = NULL),
    reference_sds         = jaspNg::opt_var(default = NULL),
    reference_ns          = jaspNg::opt_var(default = NULL),
    comparison_means      = jaspNg::opt_var(default = NULL),
    comparison_sds        = jaspNg::opt_var(default = NULL),
    comparison_ns         = jaspNg::opt_var(default = NULL),
    r                     = jaspNg::opt_var(default = NULL),
    labels                = jaspNg::opt_var(default = NULL),
    moderator             = jaspNg::opt_var(default = NULL),
    effect_label          = jaspNg::opt_string(default = "My effect"),
    reported_effect_size  = jaspNg::opt_enum(c("mean_difference", "smd_unbiased"), default = "mean_difference"),
    assume_equal_variance = jaspNg::opt_bool(default = TRUE),
    random_effects        = jaspNg::opt_enum(c("random_effects", "fixed_effects", "compare"), default = "random_effects"),
    show_details          = jaspNg::opt_bool(default = FALSE),
    include_PIs           = jaspNg::opt_bool(default = FALSE)
  ),
  .opt_conf_level(),
  .opt_meta_figure_options(),
  .opt_meta_aesthetics()
)

MetaROptions <- .merge_opt_fields(
  list(
    rs             = jaspNg::opt_var(default = NULL),
    ns             = jaspNg::opt_var(default = NULL),
    labels         = jaspNg::opt_var(default = NULL),
    moderator      = jaspNg::opt_var(default = NULL),
    effect_label   = jaspNg::opt_string(default = "My effect"),
    random_effects = jaspNg::opt_enum(c("random_effects", "fixed_effects"), default = "random_effects"),
    show_details   = jaspNg::opt_bool(default = FALSE),
    include_PIs    = jaspNg::opt_bool(default = FALSE)
  ),
  .opt_conf_level(),
  .opt_meta_figure_options(),
  .opt_meta_aesthetics()
)

MetaProportionOptions <- .merge_opt_fields(
  list(
    cases          = jaspNg::opt_var(default = NULL),
    ns             = jaspNg::opt_var(default = NULL),
    labels         = jaspNg::opt_var(default = NULL),
    moderator      = jaspNg::opt_var(default = NULL),
    effect_label   = jaspNg::opt_string(default = "My effect"),
    random_effects = jaspNg::opt_enum(c("random_effects", "fixed_effects"), default = "random_effects"),
    show_details   = jaspNg::opt_bool(default = FALSE),
    include_PIs    = jaspNg::opt_bool(default = FALSE)
  ),
  .opt_conf_level(),
  .opt_meta_figure_options(),
  .opt_meta_aesthetics()
)

MetaPdiffTwoOptions <- .merge_opt_fields(
  list(
    reference_cases      = jaspNg::opt_var(default = NULL),
    reference_ns         = jaspNg::opt_var(default = NULL),
    comparison_cases     = jaspNg::opt_var(default = NULL),
    comparison_ns        = jaspNg::opt_var(default = NULL),
    labels               = jaspNg::opt_var(default = NULL),
    moderator            = jaspNg::opt_var(default = NULL),
    effect_label         = jaspNg::opt_string(default = "My effect"),
    reported_effect_size = jaspNg::opt_enum(c("RD", "RR", "OR", "AS", "PETO"), default = "RD"),
    random_effects       = jaspNg::opt_enum(c("random_effects", "fixed_effects"), default = "random_effects"),
    show_details         = jaspNg::opt_bool(default = FALSE),
    include_PIs          = jaspNg::opt_bool(default = FALSE)
  ),
  .opt_conf_level(),
  .opt_meta_figure_options(),
  .opt_meta_aesthetics()
)
