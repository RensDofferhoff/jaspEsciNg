# Comprehensive 4-layer test suite for jaspEsciNg (Layers 0–3 + strict Node VL6 compile gate).

.esci_make_raw_df <- function() {
  set.seed(202604)
  n <- 48L
  grp2 <- factor(rep(c("Control", "Treated"), each = 24L), levels = c("Control", "Treated"))
  grpB <- factor(rep(rep(c("Low", "High"), each = 12L), times = 2L), levels = c("Low", "High"))
  grp4 <- factor(rep(c("G1", "G2", "G3", "G4"), each = 12L), levels = c("G1", "G2", "G3", "G4"))
  grp_num <- factor(rep(c("0", "1"), each = 24L), levels = c("0", "1"))
  y1 <- 10 + ifelse(grp2 == "Treated", 2.2, 0) + ifelse(grpB == "High", 1.5, 0) +
    ifelse(grp2 == "Treated" & grpB == "High", 1.8, 0) + stats::rnorm(n, 0, 1.8)
  y2 <- y1 * 0.8 + 4.0 + stats::rnorm(n, 0, 1.2)
  x1 <- 5 + 0.6 * y1 + stats::rnorm(n, 0, 2.0)
  b1 <- factor(
    ifelse(stats::runif(n) < ifelse(grp2 == "Treated", 0.72, 0.32), "Improved", "Unchanged"),
    levels = c("Improved", "Unchanged")
  )
  b2 <- factor(
    ifelse(stats::runif(n) < 0.55, "Improved", "Unchanged"),
    levels = c("Improved", "Unchanged")
  )
  b3 <- factor(rep(c("Low", "Mid", "High"), length.out = n), levels = c("Low", "Mid", "High"))

  data.frame(
    `Score (pre)`   = round(y1, 3),
    `Score [post]`  = round(y2, 3),
    `Predictor X`   = round(x1, 3),
    `Group A`       = grp2,
    `Factor B`      = grpB,
    `Condition 4`   = grp4,
    `Bin01`         = grp_num,
    `Outcome Bin`   = b1,
    `Followup Bin`  = b2,
    `Outcome 3Lvl`  = b3,
    check.names     = FALSE,
    stringsAsFactors = FALSE
  )
}

.esci_make_meta_df <- function() {
  data.frame(
    `Study Name` = paste0("Study ", 1:6),
    `Setting`    = factor(c("Lab", "Lab", "Lab", "Field", "Field", "Field"), levels = c("Lab", "Field")),
    `M ref`      = c(10.2, 11.1, 9.8, 12.5, 13.0, 11.9),
    `SD ref`     = c(2.1, 2.3, 1.9, 2.5, 2.2, 2.4),
    `N ref`      = c(20L, 25L, 18L, 30L, 22L, 28L),
    `M comp`     = c(12.0, 12.5, 11.4, 15.0, 14.8, 14.2),
    `SD comp`    = c(2.2, 2.0, 2.1, 2.4, 2.3, 2.5),
    `N comp`     = c(20L, 25L, 18L, 30L, 22L, 28L),
    `Cohen d`    = c(0.45, 0.55, 0.35, 0.85, 0.72, 0.68),
    `Corr r`     = c(0.25, 0.32, 0.28, 0.51, 0.48, 0.44),
    `Paired r`   = c(0.50, 0.55, 0.48, 0.60, 0.58, 0.52),
    `Cases ref`  = c(6L, 8L, 5L, 12L, 9L, 10L),
    `Cases comp` = c(10L, 14L, 9L, 18L, 14L, 16L),
    check.names  = FALSE,
    stringsAsFactors = FALSE
  )
}

.esci_make_ind_summary_df <- function() {
  data.frame(
    `Cond Label` = factor(c("Ctrl", "DrugA", "DrugB", "Combo"), levels = c("Ctrl", "DrugA", "DrugB", "Combo")),
    `Group Mean` = c(10.0, 12.5, 13.0, 16.2),
    `Group SD`   = c(2.1, 2.4, 2.2, 2.5),
    `Group N`    = c(20L, 22L, 21L, 24L),
    check.names  = FALSE,
    stringsAsFactors = FALSE
  )
}

.collect_doc_plots <- function(doc, tag, expect_legend = FALSE) {
  out <- list()
  walk <- function(nodes) {
    for (n in unclass(nodes)) {
      if (identical(n$type, "plot") && is.list(n$spec)) {
        out[[length(out) + 1L]] <<- list(
          tag           = tag,
          id            = n$id,
          title         = n$title,
          spec          = n$spec,
          expect_legend = isTRUE(expect_legend)
        )
      } else if (identical(n$type, "section") && is.list(n$children)) {
        walk(n$children)
      }
    }
  }
  walk(doc$nodes)
  out
}

.find_vl6_node_modules <- function() {
  roots <- c(
    normalizePath(file.path(getwd(), "..", "..", ".."), mustWork = FALSE),
    normalizePath(file.path(getwd(), "..", ".."), mustWork = FALSE),
    normalizePath(getwd(), mustWork = FALSE),
    "/home/sp42/jasp-desktop"
  )
  for (r in unique(roots)) {
    pnpm_dir <- file.path(r, "web", "node_modules", ".pnpm")
    if (dir.exists(pnpm_dir)) {
      cands <- list.dirs(pnpm_dir, full.names = TRUE, recursive = FALSE)
      vl6 <- cands[grepl("^vega-lite@6\\.", basename(cands))]
      if (length(vl6) > 0L) {
        nm <- file.path(vl6[1L], "node_modules")
        if (dir.exists(file.path(nm, "vega-lite")) && dir.exists(file.path(nm, "vega"))) {
          return(nm)
        }
      }
    }
  }
  NULL
}

# Accumulator across Layer 1/3 tests for end-of-suite strict Node VL6 compilation
.PLOT_ACCUM <- new.env(parent = emptyenv())
.PLOT_ACCUM$items <- list()

.record_plots <- function(res, tag, expect_legend = FALSE) {
  jaspNg::expect_valid_document(res$document)
  jaspNg::expect_no_leaked_tokens(res$document, check_ids = TRUE)
  ps <- .collect_doc_plots(res$document, tag, expect_legend = expect_legend)
  if (length(ps) > 0L) {
    .PLOT_ACCUM$items <- c(.PLOT_ACCUM$items, ps)
  }
  invisible(ps)
}

# ==============================================================================
# LAYER 0 — Static Manifest, QML Options (Top-Level + Subcomponents), Hygiene
# ==============================================================================

testthat::test_that("Layer 0: jasp_check passes with 0 warnings, all subcomponents covered, zero forbidden deps/calls", {
  warns <- jaspNg::jasp_check(jaspEsciNg::MODULE, check_qml_options = TRUE)
  testthat::expect_identical(warns, character(0))
  testthat::expect_equal(length(jaspEsciNg::MODULE$analyses), 16L)

  # Verify input_mode assignment: 7 strict single, 9 hybrid multi
  strict_single <- c(
    "jasp_describe", "jasp_estimate_mdiff_ind_contrast",
    "jasp_meta_mean", "jasp_meta_mdiff_two", "jasp_meta_r",
    "jasp_meta_proportion", "jasp_meta_pdiff_two"
  )
  hybrid_multi <- setdiff(names(jaspEsciNg::MODULE$analyses), strict_single)
  testthat::expect_equal(length(hybrid_multi), 9L)
  for (nm in strict_single) {
    spec <- attr(jaspEsciNg::MODULE$analyses[[nm]], "jasp_analysis")
    testthat::expect_identical(spec$input_mode, "single", info = nm)
  }
  for (nm in hybrid_multi) {
    spec <- attr(jaspEsciNg::MODULE$analyses[[nm]], "jasp_analysis")
    testthat::expect_identical(spec$input_mode, "multi", info = nm)
  }

  # Verify every control in included Esci.* QML subcomponents is accepted by its analysis schema
  ui_dir <- jaspEsciNg::MODULE$ui_dir
  qml_dir <- file.path(ui_dir, "qml")
  sub_dir <- file.path(qml_dir, "esci")
  extract_names <- function(txt) {
    clean <- gsub("\\bAvailableVariablesList\\s*\\{[^}]*\\}", "", txt, perl = TRUE)
    m <- gregexpr('\\bname\\s*:\\s*"([^"]+)"', clean, perl = TRUE)
    hits <- regmatches(clean, m)[[1L]]
    if (length(hits) == 0L) return(character(0))
    setdiff(unique(sub('^.*name\\s*:\\s*"([^"]+)".*$', "\\1", hits, perl = TRUE)), "allVariablesList")
  }
  sub_names <- list()
  for (sf in list.files(sub_dir, pattern = "\\.qml$", full.names = TRUE)) {
    sub_names[[sub("\\.qml$", "", basename(sf))]] <- extract_names(paste(readLines(sf, warn = FALSE), collapse = "\n"))
  }
  for (aname in names(jaspEsciNg::MODULE$analyses)) {
    txt <- paste(readLines(file.path(qml_dir, paste0(aname, ".qml")), warn = FALSE), collapse = "\n")
    comps <- unique(regmatches(txt, gregexpr("Esci\\.([A-Za-z0-9_]+)", txt, perl = TRUE))[[1L]])
    comps <- sub("^Esci\\.", "", comps)
    all_sub_ctrls <- unique(unlist(sub_names[comps], use.names = FALSE))
    spec <- attr(jaspEsciNg::MODULE$analyses[[aname]], "jasp_analysis")
    acc <- jaspNg::options_accepted_names(spec$options)
    missing_sub <- setdiff(all_sub_ctrls, acc)
    testthat::expect_equal(length(missing_sub), 0L, info = paste(aname, "missing subcomponent controls:", paste(missing_sub, collapse = ", ")))
  }

  # Verify zero forbidden dependencies or calls in DESCRIPTION and R/*.R
  pkg_root <- dirname(ui_dir)
  if (!file.exists(file.path(pkg_root, "DESCRIPTION"))) {
    pkg_root <- normalizePath(file.path(getwd(), "..", ".."), mustWork = FALSE)
  }
  desc_txt <- paste(readLines(file.path(pkg_root, "DESCRIPTION"), warn = FALSE), collapse = "\n")
  forbidden_deps <- c("jaspBase", "jaspGraphs\\b", "ggplot2", "legendry", "svglite", "gridExtra", "jaspResults", "jaspbayes")
  for (pat in forbidden_deps) {
    testthat::expect_false(grepl(pat, desc_txt, perl = TRUE), info = paste("DESCRIPTION mentions forbidden:", pat))
  }
  r_files <- list.files(file.path(pkg_root, "R"), pattern = "\\.R$", full.names = TRUE)
  r_code <- paste(vapply(r_files, function(f) paste(readLines(f, warn = FALSE), collapse = "\n"), character(1L)), collapse = "\n")
  testthat::expect_false(grepl("esci::plot_", r_code, fixed = TRUE))
  testthat::expect_false(grepl("ggplot2::", r_code, fixed = TRUE))
  testthat::expect_false(grepl("legendry::", r_code, fixed = TRUE))
  testthat::expect_false(grepl("jasp_zoom", r_code, fixed = TRUE))
  testthat::expect_false(grepl("vl_t\\(", r_code, perl = TRUE))
  testthat::expect_false(grepl("\\bJMP\\b", r_code, perl = TRUE))
})

# ==============================================================================
# LAYER 1 & LAYER 3 — Parity, D11 Encoded Raw, Empty Summary Mode, QML Envelopes
# ==============================================================================

testthat::test_that("Layer 1/3: jasp_describe parity vs esci::estimate_magnitude + D11 + QML envelope", {
  df <- .esci_make_raw_df()
  ref <- esci::estimate_magnitude(data = df, outcome_variable = "Score (pre)", conf_level = 0.95)

  res <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_describe,
    data    = df,
    encoded = TRUE,
    options = list(
      outcome_variable = list(types = list("scale"), value = "Score (pre)"),
      show_details     = TRUE,
      mark_mean        = TRUE,
      mark_median      = TRUE,
      mark_sd          = TRUE,
      mark_quartiles   = TRUE,
      mark_z_lines     = TRUE,
      mark_percentile  = 25,
      histogram_bins   = 10L,
      conf_level       = 95
    )
  )
  .record_plots(res, "jasp_describe_pct", expect_legend = TRUE)

  row1 <- res$table("overviewTable")$rows[[1L]]
  testthat::expect_equal(row1$outcome_variable_name, "Score (pre)")
  testthat::expect_equal(row1$mean, ref$overview$mean[1L], tolerance = 1e-10)
  testthat::expect_equal(row1$mean_LL, ref$overview$mean_LL[1L], tolerance = 1e-10)
  testthat::expect_equal(row1$mean_UL, ref$overview$mean_UL[1L], tolerance = 1e-10)
  testthat::expect_equal(row1$median, ref$overview$median[1L], tolerance = 1e-10)
  testthat::expect_equal(row1$sd, ref$overview$sd[1L], tolerance = 1e-10)
  testthat::expect_equal(row1$n, as.integer(ref$overview$n[1L]))

  # Also test default describe without percentile highlight
  res2 <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_describe,
    data    = df,
    encoded = TRUE,
    options = list(outcome_variable = "Score (pre)")
  )
  .record_plots(res2, "jasp_describe_plain", expect_legend = FALSE)
})

testthat::test_that("Layer 1/3: jasp_estimate_mdiff_one raw (D11) & empty-dataset summary mode parity", {
  df <- .esci_make_raw_df()
  ref_raw <- esci::estimate_mdiff_one(data = df, outcome_variable = c("Score (pre)", "Score [post]"), reference_mean = 10, conf_level = 0.95)
  res_raw <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_estimate_mdiff_one,
    data    = list(ds = df),
    encoded = TRUE,
    options = list(
      switch              = "from_raw",
      outcome_variable    = list(types = list("scale", "scale"), value = list("Score (pre)", "Score [post]")),
      effect_size         = "mean",
      show_details        = TRUE,
      show_calculations   = TRUE,
      evaluate_hypotheses = TRUE,
      null_value          = 10,
      null_boundary       = 0.5
    )
  )
  .record_plots(res_raw, "mdiff_one_raw", expect_legend = FALSE)

  ov <- res_raw$table("overviewTable")$rows
  testthat::expect_equal(length(ov), 2L)
  testthat::expect_equal(ov[[1L]]$mean, ref_raw$overview$mean[1L], tolerance = 1e-10)
  testthat::expect_equal(ov[[2L]]$mean, ref_raw$overview$mean[2L], tolerance = 1e-10)
  smd <- res_raw$table("smdTable")$rows
  testthat::expect_equal(smd[[1L]]$effect_size, ref_raw$es_smd$effect_size[1L], tolerance = 1e-10)
  testthat::expect_equal(length(res_raw$table("heTable")$rows), 2L)

  # Empty-dataset summary mode (`data = list()`)
  ref_sum <- esci::estimate_mdiff_one(comparison_mean = 12.5, comparison_sd = 3.2, comparison_n = 25L, reference_mean = 10, conf_level = 0.95)
  res_sum <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_estimate_mdiff_one,
    data    = list(),
    options = list(
      switch              = "from_summary",
      mean                = 12.5,
      sd                  = 3.2,
      n                   = 25L,
      summary_dirty       = TRUE,
      evaluate_hypotheses = TRUE,
      null_value          = 10,
      null_boundary       = 0
    )
  )
  .record_plots(res_sum, "mdiff_one_sum", expect_legend = FALSE)
  testthat::expect_equal(res_sum$table("overviewTable")$rows[[1L]]$mean_LL, ref_sum$overview$mean_LL[1L], tolerance = 1e-10)
  testthat::expect_equal(res_sum$table("smdTable")$rows[[1L]]$effect_size, ref_sum$es_smd$effect_size[1L], tolerance = 1e-10)
})

testthat::test_that("Layer 1/3: jasp_estimate_mdiff_two raw (D11 + 0/1 factor + Welch + ratio + median) & empty-dataset summary parity", {
  df <- .esci_make_raw_df()
  ref_raw <- esci::estimate_mdiff_two(
    data = df, outcome_variable = c("Score (pre)", "Score [post]"),
    grouping_variable = "Bin01", conf_level = 0.95, assume_equal_variance = FALSE
  )
  res_raw <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_estimate_mdiff_two,
    data    = list(ds = df),
    encoded = TRUE,
    options = list(
      switch                = "from_raw",
      outcome_variable      = list(types = list("scale", "scale"), value = list("Score (pre)", "Score [post]")),
      grouping_variable     = list(types = list("nominal"), value = "Bin01"),
      assume_equal_variance = FALSE,
      show_details          = TRUE,
      show_ratio            = TRUE,
      evaluate_hypotheses   = TRUE,
      null_value            = 0,
      null_boundary         = 0,
      data_layout           = "swarm",
      error_layout          = "eye"
    )
  )
  .record_plots(res_raw, "mdiff_two_raw", expect_legend = TRUE)

  md <- res_raw$table("es_m_differenceTable")$rows
  testthat::expect_equal(length(md), 6L)
  testthat::expect_equal(md[[3L]]$effect_size, ref_raw$es_mean_difference$effect_size[3L], tolerance = 1e-10)
  testthat::expect_equal(md[[3L]]$LL, ref_raw$es_mean_difference$LL[3L], tolerance = 1e-10)
  testthat::expect_equal(res_raw$table("smdTable")$rows[[1L]]$effect_size, ref_raw$es_smd$effect_size[1L], tolerance = 1e-10)
  testthat::expect_equal(res_raw$table("es_m_ratioTable")$rows[[1L]]$effect_size, ref_raw$es_mean_ratio$effect_size[1L], tolerance = 1e-10)

  # Median mode + >2 levels warning
  res_med <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_estimate_mdiff_two,
    data    = list(ds = df),
    encoded = TRUE,
    options = list(
      switch            = "from_raw",
      outcome_variable  = list("Score (pre)"),
      grouping_variable = "Condition 4",
      effect_size       = "median_difference"
    )
  )
  .record_plots(res_med, "mdiff_two_med", expect_legend = TRUE)
  testthat::expect_true("level_errors" %in% res_med$node_ids)

  # Empty-dataset summary mode (`data = list()`)
  ref_sum <- esci::estimate_mdiff_two(
    reference_mean = 10, reference_sd = 3, reference_n = 20,
    comparison_mean = 12, comparison_sd = 3, comparison_n = 20,
    grouping_variable_levels = c("Control", "Treated"),
    conf_level = 0.95, assume_equal_variance = TRUE
  )
  res_sum <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_estimate_mdiff_two,
    data    = list(),
    options = list(
      switch                 = "from_summary",
      reference_mean         = 10,
      reference_sd           = 3,
      reference_n            = 20L,
      comparison_mean        = 12,
      comparison_sd          = 3,
      comparison_n           = 20L,
      reference_level_name   = "Control",
      comparison_level_name  = "Treated",
      show_details           = TRUE,
      show_calculations      = TRUE,
      evaluate_hypotheses    = TRUE,
      null_boundary          = 0.5,
      rope_units             = "sd",
      difference_axis_units  = "sd"
    )
  )
  .record_plots(res_sum, "mdiff_two_sum", expect_legend = TRUE)
  testthat::expect_true("summary_replace" %in% res_sum$node_ids)
  testthat::expect_equal(res_sum$table("es_m_differenceTable")$rows[[3L]]$effect_size, ref_sum$es_mean_difference$effect_size[3L], tolerance = 1e-10)
  testthat::expect_equal(res_sum$table("smdTable")$rows[[1L]]$effect_size, ref_sum$es_smd$effect_size[1L], tolerance = 1e-10)
})

testthat::test_that("Layer 1/3: jasp_estimate_mdiff_paired raw (D11) & summary parity", {
  df <- .esci_make_raw_df()
  ref_raw <- esci::estimate_mdiff_paired(data = df, reference_measure = "Score (pre)", comparison_measure = "Score [post]")
  res_raw <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_estimate_mdiff_paired,
    data    = list(ds = df),
    encoded = TRUE,
    options = list(
      switch              = "from_raw",
      reference_measure   = list(types = list("scale"), value = "Score (pre)"),
      comparison_measure  = list(types = list("scale"), value = "Score [post]"),
      show_details        = TRUE,
      show_calculations   = TRUE,
      show_ratio          = TRUE,
      evaluate_hypotheses = TRUE
    )
  )
  .record_plots(res_raw, "mdiff_paired_raw", expect_legend = TRUE)
  testthat::expect_equal(res_raw$table("es_r")$rows[[1L]]$effect_size, ref_raw$es_r$effect_size[1L], tolerance = 1e-10)
  testthat::expect_equal(res_raw$table("es_m_differenceTable")$rows[[3L]]$effect_size, ref_raw$es_mean_difference$effect_size[3L], tolerance = 1e-10)
  testthat::expect_equal(res_raw$table("smdTable")$rows[[1L]]$effect_size, ref_raw$es_smd$effect_size[1L], tolerance = 1e-10)

  # Summary mode (empty dataset)
  ref_sum <- esci::estimate_mdiff_paired(
    reference_mean = 10, reference_sd = 2.1, comparison_mean = 12, comparison_sd = 2.2,
    n = 20, correlation = 0.7
  )
  res_sum <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_estimate_mdiff_paired,
    data    = list(),
    options = list(
      switch          = "from_summary",
      reference_mean  = 10,
      reference_sd    = 2.1,
      comparison_mean = 12,
      comparison_sd   = 2.2,
      n               = 20L,
      correlation     = 0.7,
      summary_dirty   = TRUE
    )
  )
  .record_plots(res_sum, "mdiff_paired_sum", expect_legend = TRUE)
  testthat::expect_equal(res_sum$table("es_m_differenceTable")$rows[[3L]]$LL, ref_sum$es_mean_difference$LL[3L], tolerance = 1e-10)
})

testthat::test_that("Layer 1/3: jasp_estimate_mdiff_ind_contrast raw & summary-columns parity", {
  df <- .esci_make_raw_df()
  contrast <- c(G1 = -0.5, G2 = -0.5, G3 = 0.5, G4 = 0.5)
  ref_raw <- esci::estimate_mdiff_ind_contrast(data = df, outcome_variable = "Score (pre)", grouping_variable = "Condition 4", contrast = contrast, assume_equal_variance = TRUE)

  res_raw <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_estimate_mdiff_ind_contrast,
    data    = df,
    encoded = TRUE,
    options = list(
      switch              = "from_raw",
      outcome_variable    = list("Score (pre)"),
      grouping_variable   = "Condition 4",
      reference_labels    = "G1, G2",
      comparison_labels   = "G3, G4",
      show_details        = TRUE,
      evaluate_hypotheses = TRUE
    )
  )
  .record_plots(res_raw, "mdiff_ind_contrast_raw", expect_legend = TRUE)
  testthat::expect_equal(res_raw$table("es_m_differenceTable")$rows[[3L]]$effect_size, ref_raw$es_mean_difference$effect_size[3L], tolerance = 1e-10)
  testthat::expect_equal(res_raw$table("smdTable")$rows[[1L]]$effect_size, ref_raw$es_smd$effect_size[1L], tolerance = 1e-10)

  # Without contrast labels yet (single left panel)
  res_nc <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_estimate_mdiff_ind_contrast,
    data    = df,
    encoded = TRUE,
    options = list(switch = "from_raw", outcome_variable = list("Score (pre)"), grouping_variable = "Condition 4")
  )
  .record_plots(res_nc, "mdiff_ind_contrast_nocontrast", expect_legend = TRUE)

  # Summary-columns mode
  sdf <- .esci_make_ind_summary_df()
  ref_sum <- esci::estimate_mdiff_ind_contrast(
    means = sdf$`Group Mean`, sds = sdf$`Group SD`, ns = sdf$`Group N`,
    grouping_variable_levels = as.character(sdf$`Cond Label`),
    contrast = c(Ctrl = -1, DrugA = 0.5, DrugB = 0.5),
    assume_equal_variance = TRUE
  )
  res_sum <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_estimate_mdiff_ind_contrast,
    data    = sdf,
    encoded = TRUE,
    options = list(
      switch                   = "from_summary",
      grouping_variable_levels = "Cond Label",
      means                    = "Group Mean",
      sds                      = "Group SD",
      ns                       = "Group N",
      reference_labels         = "Ctrl",
      comparison_labels        = "DrugA, DrugB",
      evaluate_hypotheses      = TRUE
    )
  )
  .record_plots(res_sum, "mdiff_ind_contrast_sum", expect_legend = TRUE)
  testthat::expect_equal(res_sum$table("es_m_differenceTable")$rows[[3L]]$effect_size, ref_sum$es_mean_difference$effect_size[3L], tolerance = 1e-10)
})

testthat::test_that("Layer 1/3: jasp_estimate_mdiff_2x2 between (raw & summary) and mixed parity", {
  df <- .esci_make_raw_df()
  ref_bt <- esci::estimate_mdiff_2x2_between(data = df, outcome_variable = "Score (pre)", grouping_variable_A = "Group A", grouping_variable_B = "Factor B", assume_equal_variance = TRUE)
  res_bt <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_estimate_mdiff_2x2,
    data    = list(ds = df),
    encoded = TRUE,
    options = list(
      design                = "fully_between",
      switch                = "from_raw",
      outcome_variable      = "Score (pre)",
      grouping_variable_A   = "Group A",
      grouping_variable_B   = "Factor B",
      show_details          = TRUE,
      show_interaction_plot = TRUE,
      show_CI               = TRUE,
      evaluate_hypotheses   = TRUE
    )
  )
  .record_plots(res_bt, "mdiff_2x2_between_raw", expect_legend = TRUE)
  testthat::expect_equal(length(res_bt$table("overviewTable")$rows), 4L)
  testthat::expect_equal(res_bt$table("es_m_differenceTable")$rows[[15L]]$effect_size, ref_bt$es_mean_difference$effect_size[15L], tolerance = 1e-10)
  testthat::expect_equal(res_bt$table("smdTable")$rows[[5L]]$effect_size, ref_bt$es_smd$effect_size[5L], tolerance = 1e-10)
  testthat::expect_equal(length(res_bt$table("heTable")$rows), 5L)

  # Summary between (empty dataset)
  ref_sum <- esci::estimate_mdiff_2x2_between(
    means = c(10, 15, 10, 10), sds = c(2.1, 2.3, 2.2, 2.4), ns = c(20, 20, 20, 20),
    grouping_variable_A_levels = c("A1", "A2"), grouping_variable_B_levels = c("B1", "B2"),
    assume_equal_variance = TRUE
  )
  res_sum <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_estimate_mdiff_2x2,
    data    = list(),
    options = list(
      design                = "fully_between",
      switch                = "from_summary",
      A1_label              = "A1", A2_label = "A2", B1_label = "B1", B2_label = "B2",
      show_interaction_plot = TRUE,
      summary_dirty         = TRUE
    )
  )
  .record_plots(res_sum, "mdiff_2x2_between_sum", expect_legend = TRUE)
  testthat::expect_equal(res_sum$table("es_m_differenceTable")$rows[[15L]]$effect_size, ref_sum$es_mean_difference$effect_size[15L], tolerance = 1e-10)

  # Mixed 2x2 raw
  ref_mx <- esci::estimate_mdiff_2x2_mixed(
    data = df, outcome_variable_level1 = "Score (pre)", outcome_variable_level2 = "Score [post]",
    grouping_variable = "Group A"
  )
  res_mx <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_estimate_mdiff_2x2,
    data    = list(ds = df),
    encoded = TRUE,
    options = list(
      design                  = "mixed",
      outcome_variable_level1 = "Score (pre)",
      outcome_variable_level2 = "Score [post]",
      grouping_variable       = "Group A",
      show_interaction_plot   = TRUE,
      evaluate_hypotheses     = TRUE
    )
  )
  .record_plots(res_mx, "mdiff_2x2_mixed", expect_legend = TRUE)
  testthat::expect_equal(res_mx$table("es_m_differenceTable")$rows[[15L]]$effect_size, ref_mx$es_mean_difference$effect_size[15L], tolerance = 1e-10)
})

testthat::test_that("Layer 1/3: jasp_estimate_r & jasp_estimate_rdiff_two raw (D11) & summary parity", {
  df <- .esci_make_raw_df()
  ref_r <- esci::estimate_r(data = df, x = "Predictor X", y = "Score (pre)")
  res_r <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_estimate_r,
    data    = list(ds = df),
    encoded = TRUE,
    options = list(
      switch              = "from_raw",
      x                   = list(types = list("scale"), value = "Predictor X"),
      y                   = list(types = list("scale"), value = "Score (pre)"),
      show_details        = TRUE,
      do_regression       = TRUE,
      show_line           = TRUE,
      show_line_CI        = TRUE,
      show_PI             = TRUE,
      show_residuals      = TRUE,
      show_mean_lines     = TRUE,
      show_r              = TRUE,
      predict_from_x      = "12",
      evaluate_hypotheses = TRUE
    )
  )
  .record_plots(res_r, "estimate_r_raw", expect_legend = FALSE)
  testthat::expect_equal(res_r$table("es_r")$rows[[1L]]$effect_size, ref_r$es_r$effect_size[1L], tolerance = 1e-10)
  testthat::expect_equal(res_r$table("regression")$rows[[2L]]$values, ref_r$regression$values[2L], tolerance = 1e-10)

  # Summary r (empty dataset)
  ref_rs <- esci::estimate_r(r = 0.5, n = 20)
  res_rs <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_estimate_r,
    data    = list(),
    options = list(switch = "from_summary", r = 0.5, n = 20L, summary_dirty = TRUE, evaluate_hypotheses = TRUE, null_boundary = 0.1)
  )
  .record_plots(res_rs, "estimate_r_sum", expect_legend = FALSE)
  testthat::expect_equal(res_rs$table("es_r")$rows[[1L]]$LL, ref_rs$es_r$LL[1L], tolerance = 1e-10)

  # rdiff_two raw (grouped scatter + estimation diff plot)
  ref_rd <- esci::estimate_rdiff_two(data = df, x = "Predictor X", y = "Score (pre)", grouping_variable = "Group A")
  res_rd <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_estimate_rdiff_two,
    data    = list(ds = df),
    encoded = TRUE,
    options = list(
      switch              = "from_raw",
      x                   = "Predictor X",
      y                   = "Score (pre)",
      grouping_variable   = "Group A",
      show_details        = TRUE,
      show_line           = TRUE,
      show_line_CI        = TRUE,
      evaluate_hypotheses = TRUE
    )
  )
  .record_plots(res_rd, "rdiff_two_raw", expect_legend = TRUE)
  testthat::expect_equal(res_rd$table("es_r_difference")$rows[[3L]]$effect_size, ref_rd$es_r_difference$effect_size[3L], tolerance = 1e-10)

  # rdiff_two summary (empty dataset)
  ref_rds <- esci::estimate_rdiff_two(reference_r = 0.5, reference_n = 20, comparison_r = 0.75, comparison_n = 20, grouping_variable_levels = c("Reference level", "Comparison level"))
  res_rds <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_estimate_rdiff_two,
    data    = list(),
    options = list(switch = "from_summary", reference_r = 0.5, comparison_r = 0.75, reference_n = 20L, comparison_n = 20L, summary_dirty = TRUE)
  )
  .record_plots(res_rds, "rdiff_two_sum", expect_legend = TRUE)
  testthat::expect_equal(res_rds$table("es_r_difference")$rows[[3L]]$LL, ref_rds$es_r_difference$LL[3L], tolerance = 1e-10)
})

testthat::test_that("Layer 1/3: jasp_estimate_pdiff_one, pdiff_two & pdiff_paired raw (D11) & summary parity", {
  df <- .esci_make_raw_df()

  # 1. pdiff_one raw & summary
  ref_p1 <- esci::estimate_pdiff_one(data = df, outcome_variable = "Outcome Bin", reference_p = 0.5)
  res_p1 <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_estimate_pdiff_one,
    data    = list(ds = df),
    encoded = TRUE,
    options = list(
      switch              = "from_raw",
      outcome_variable    = list("Outcome Bin"),
      show_details        = TRUE,
      plot_possible       = TRUE,
      evaluate_hypotheses = TRUE,
      null_value          = 0.5
    )
  )
  .record_plots(res_p1, "pdiff_one_raw", expect_legend = FALSE)
  testthat::expect_equal(res_p1$table("overviewTable")$rows[[1L]]$P, ref_p1$overview$P[1L], tolerance = 1e-10)

  ref_p1s <- esci::estimate_pdiff_one(comparison_cases = 20, comparison_n = 100, reference_p = 0.5)
  res_p1s <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_estimate_pdiff_one,
    data    = list(),
    options = list(switch = "from_summary", cases = 20L, not_cases = 80L, summary_dirty = TRUE, evaluate_hypotheses = TRUE, null_value = 0.5, null_boundary = 0.05)
  )
  .record_plots(res_p1s, "pdiff_one_sum", expect_legend = FALSE)
  testthat::expect_equal(res_p1s$table("overviewTable")$rows[[1L]]$P_LL, ref_p1s$overview$P_LL[1L], tolerance = 1e-10)

  # 2. pdiff_two raw & summary (+ OR + phi + chi_square)
  ref_p2 <- esci::estimate_pdiff_two(data = df, outcome_variable = "Outcome Bin", grouping_variable = "Group A")
  res_p2 <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_estimate_pdiff_two,
    data    = list(ds = df),
    encoded = TRUE,
    options = list(
      switch              = "from_raw",
      outcome_variable    = list("Outcome Bin"),
      grouping_variable   = "Group A",
      show_details        = TRUE,
      show_ratio          = TRUE,
      show_phi            = TRUE,
      show_chi_square     = TRUE,
      chi_table_option    = "both",
      evaluate_hypotheses = TRUE
    )
  )
  .record_plots(res_p2, "pdiff_two_raw", expect_legend = TRUE)
  testthat::expect_equal(res_p2$table("es_proportion_difference")$rows[[3L]]$effect_size, ref_p2$es_proportion_difference$effect_size[3L], tolerance = 1e-10)
  # True Haldane-Anscombe Odds Ratio via statpsych::ci.oddsratio(cases, ns - cases),
  # bypassing CRAN esci 1.0.10 bug that passed total ns instead of ns - cases.
  c_ref_p2  <- sum(df[["Group A"]] == "Control" & df[["Outcome Bin"]] == "Improved")
  nc_ref_p2 <- sum(df[["Group A"]] == "Control" & df[["Outcome Bin"]] != "Improved")
  c_cmp_p2  <- sum(df[["Group A"]] == "Treated" & df[["Outcome Bin"]] == "Improved")
  nc_cmp_p2 <- sum(df[["Group A"]] == "Treated" & df[["Outcome Bin"]] != "Improved")
  exp_or_p2 <- as.data.frame(statpsych::ci.oddsratio(0.05, f00 = c_cmp_p2, f01 = c_ref_p2, f10 = nc_cmp_p2, f11 = nc_ref_p2))
  or_row_p2 <- res_p2$table("es_odds_ratio")$rows[[1L]]
  testthat::expect_equal(or_row_p2$effect_size, exp_or_p2$Estimate[1L], tolerance = 1e-12)
  testthat::expect_equal(or_row_p2$LL, exp_or_p2$LL[1L], tolerance = 1e-12)
  testthat::expect_equal(or_row_p2$UL, exp_or_p2$UL[1L], tolerance = 1e-12)
  testthat::expect_equal(res_p2$table("es_phi")$rows[[1L]]$effect_size, ref_p2$es_phi$effect_size[1L], tolerance = 1e-10)
  testthat::expect_true("chi_square" %in% res_p2$node_ids)

  ref_p2s <- esci::estimate_pdiff_two(reference_cases = 20, reference_n = 100, comparison_cases = 40, comparison_n = 100, grouping_variable_levels = c("Control", "Treated"))
  res_p2s <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_estimate_pdiff_two,
    data    = list(),
    options = list(switch = "from_summary", reference_cases = 20L, reference_not_cases = 80L, comparison_cases = 40L, comparison_not_cases = 60L, show_ratio = TRUE, show_phi = TRUE, show_chi_square = TRUE, summary_dirty = TRUE)
  )
  .record_plots(res_p2s, "pdiff_two_sum", expect_legend = TRUE)
  testthat::expect_equal(res_p2s$table("es_proportion_difference")$rows[[3L]]$LL, ref_p2s$es_proportion_difference$LL[3L], tolerance = 1e-10)
  exp_or_p2s <- as.data.frame(statpsych::ci.oddsratio(0.05, f00 = 40, f01 = 20, f10 = 60, f11 = 80))
  testthat::expect_equal(res_p2s$table("es_odds_ratio")$rows[[1L]]$effect_size, exp_or_p2s$Estimate[1L], tolerance = 1e-12)
  testthat::expect_equal(res_p2s$table("es_odds_ratio")$rows[[1L]]$LL, exp_or_p2s$LL[1L], tolerance = 1e-12)
  testthat::expect_equal(res_p2s$table("es_odds_ratio")$rows[[1L]]$UL, exp_or_p2s$UL[1L], tolerance = 1e-12)

  # 3. pdiff_paired raw & summary (+ level mismatch callout)
  ref_pp <- esci::estimate_pdiff_paired(data = df, reference_measure = "Outcome Bin", comparison_measure = "Followup Bin")
  res_pp <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_estimate_pdiff_paired,
    data    = list(ds = df),
    encoded = TRUE,
    options = list(
      switch              = "from_raw",
      reference_measure   = "Outcome Bin",
      comparison_measure  = "Followup Bin",
      show_details        = TRUE,
      evaluate_hypotheses = TRUE
    )
  )
  .record_plots(res_pp, "pdiff_paired_raw", expect_legend = TRUE)
  testthat::expect_equal(res_pp$table("es_proportion_difference")$rows[[3L]]$effect_size, ref_pp$es_proportion_difference$effect_size[3L], tolerance = 1e-10)

  res_mm <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_estimate_pdiff_paired,
    data    = list(ds = df),
    encoded = TRUE,
    options = list(switch = "from_raw", reference_measure = "Outcome Bin", comparison_measure = "Outcome 3Lvl")
  )
  testthat::expect_true("level_errors" %in% res_mm$node_ids)

  ref_pps <- esci::estimate_pdiff_paired(cases_consistent = 18, cases_inconsistent = 4, not_cases_consistent = 5, not_cases_inconsistent = 12)
  res_pps <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_estimate_pdiff_paired,
    data    = list(),
    options = list(switch = "from_summary", cases_consistent = 18L, cases_inconsistent = 4L, not_cases_consistent = 5L, not_cases_inconsistent = 12L, summary_dirty = TRUE)
  )
  .record_plots(res_pps, "pdiff_paired_sum", expect_legend = TRUE)
  testthat::expect_equal(res_pps$table("es_proportion_difference")$rows[[3L]]$LL, ref_pps$es_proportion_difference$LL[3L], tolerance = 1e-10)
})

testthat::test_that("Regression: jasp_estimate_pdiff_two bypasses CRAN esci 1.0.10 Odds Ratio = Risk Ratio bug", {
  # 1. 3-way scenario `pdiff_two_summary` (18/80 vs 36/80, Standard vs Enhanced)
  # CRAN esci 1.0.10 passed ns=c(80,80) instead of ns-cases=c(62,44), yielding RR=1.9730 instead of OR=2.7710.
  res_sum <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_estimate_pdiff_two,
    data    = list(),
    options = list(
      switch                   = "from_summary",
      reference_cases          = 18L,
      reference_not_cases      = 62L,
      comparison_cases         = 36L,
      comparison_not_cases     = 44L,
      grouping_variable_name   = "Arm",
      outcome_variable_name    = "Recovery",
      grouping_variable_level1 = "Standard",
      grouping_variable_level2 = "Enhanced",
      case_label               = "Recovered",
      not_case_label           = "Unchanged",
      summary_dirty            = TRUE,
      conf_level               = 0.95,
      show_details             = TRUE,
      show_ratio               = TRUE
    )
  )
  .record_plots(res_sum, "pdiff_two_or_reg_sum", expect_legend = TRUE)
  or_sum <- res_sum$table("es_odds_ratio")$rows[[1L]]
  exp_sum <- as.data.frame(statpsych::ci.oddsratio(0.05, f00 = 36, f01 = 18, f10 = 44, f11 = 62))
  exp_sum_2a <- as.data.frame(statpsych::ci.oddsratio(0.10, f00 = 36, f01 = 18, f10 = 44, f11 = 62))
  testthat::expect_equal(or_sum$effect_size, 2.771029456422715, tolerance = 1e-12)
  testthat::expect_equal(or_sum$LL, 1.405628713621813, tolerance = 1e-12)
  testthat::expect_equal(or_sum$UL, 5.462754263590198, tolerance = 1e-12)
  testthat::expect_equal(or_sum$effect_size, exp_sum$Estimate[1L], tolerance = 1e-12)

  # Verify exact SE, ta_LL, ta_UL on internal estimate object returned by cached step
  step_sum <- jaspEsciNg:::step_pdiff_two_summary(
    18L, 80L, 36L, 80L, "Recovery", "Arm", c("Standard", "Enhanced"), "Recovered", "Unchanged", 0.95
  )$estimate$es_odds_ratio
  testthat::expect_equal(step_sum$effect_size[1L], exp_sum$Estimate[1L], tolerance = 1e-12)
  testthat::expect_equal(step_sum$SE[1L], exp_sum$SE[1L], tolerance = 1e-12)
  testthat::expect_equal(step_sum$LL[1L], exp_sum$LL[1L], tolerance = 1e-12)
  testthat::expect_equal(step_sum$UL[1L], exp_sum$UL[1L], tolerance = 1e-12)
  testthat::expect_equal(step_sum$ta_LL[1L], exp_sum_2a$LL[1L], tolerance = 1e-12)
  testthat::expect_equal(step_sum$ta_UL[1L], exp_sum_2a$UL[1L], tolerance = 1e-12)

  # 2. 3-way scenario `pdiff_two_raw_full_d11`: 9/24 Zebra vs 17/24 Alpha on D11 tricky columns
  # CRAN esci 1.0.10 reported RR=1.8421 instead of OR=3.8070.
  df_d11_or <- data.frame(
    `Group (Arm #1)` = factor(c(rep("Zebra", 24L), rep("Alpha", 24L)), levels = c("Zebra", "Alpha")),
    `Pass? (Y/N)`    = factor(
      c(rep("Yes", 9L), rep("No", 15L), rep("Yes", 17L), rep("No", 7L)),
      levels = c("Yes", "No")
    ),
    check.names      = FALSE,
    stringsAsFactors = FALSE
  )
  res_raw_d11 <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_estimate_pdiff_two,
    data    = list(ds = df_d11_or),
    encoded = TRUE,
    options = list(
      switch            = "from_raw",
      outcome_variable  = list("Pass? (Y/N)"),
      grouping_variable = "Group (Arm #1)",
      conf_level        = 0.95,
      show_details      = TRUE,
      show_ratio        = TRUE
    )
  )
  .record_plots(res_raw_d11, "pdiff_two_or_reg_d11", expect_legend = TRUE)
  or_d11 <- res_raw_d11$table("es_odds_ratio")$rows[[1L]]
  exp_d11 <- as.data.frame(statpsych::ci.oddsratio(0.05, f00 = 17, f01 = 9, f10 = 7, f11 = 15))
  testthat::expect_equal(or_d11$effect_size, 3.807017543859649, tolerance = 1e-12)
  testthat::expect_equal(or_d11$LL, 1.174039653093809, tolerance = 1e-12)
  testthat::expect_equal(or_d11$UL, 12.344883361530805, tolerance = 1e-12)
  testthat::expect_equal(or_d11$effect_size, exp_d11$Estimate[1L], tolerance = 1e-12)

  # 3. Unequal group sample sizes (10/50 vs 30/100) at 90% CI
  res_uneq <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_estimate_pdiff_two,
    data    = list(),
    options = list(
      switch               = "from_summary",
      reference_cases      = 10L,
      reference_not_cases  = 40L,
      comparison_cases     = 30L,
      comparison_not_cases = 70L,
      conf_level           = 0.90,
      show_ratio           = TRUE,
      summary_dirty        = TRUE
    )
  )
  .record_plots(res_uneq, "pdiff_two_or_reg_uneq", expect_legend = TRUE)
  or_uneq <- res_uneq$table("es_odds_ratio")$rows[[1L]]
  exp_uneq <- as.data.frame(statpsych::ci.oddsratio(0.10, f00 = 30, f01 = 10, f10 = 70, f11 = 40))
  testthat::expect_equal(or_uneq$effect_size, exp_uneq$Estimate[1L], tolerance = 1e-12)
  testthat::expect_equal(or_uneq$LL, exp_uneq$LL[1L], tolerance = 1e-12)
  testthat::expect_equal(or_uneq$UL, exp_uneq$UL[1L], tolerance = 1e-12)

  # 4. Raw data edge case: 3-level non-alphabetical grouping, 3-level outcome, NAs, count_NA = FALSE vs TRUE
  df_edge <- data.frame(
    grp = factor(c(rep("Zebra", 10L), rep("Alpha", 12L), rep("Mid", 8L), NA, NA), levels = c("Zebra", "Alpha", "Mid")),
    out = factor(
      c(
        "Yes", "Yes", "Yes", "No", "No", "Maybe", "No", "No", NA, NA,
        "Yes", "Yes", "Yes", "Yes", "Yes", "Yes", "Yes", "No", "No", "Maybe", NA, "No",
        "Yes", "No", "No", "No", "No", "Maybe", "Maybe", "No",
        "Yes", "No"
      ),
      levels = c("Yes", "No", "Maybe")
    )
  )
  # count_NA = FALSE -> Zebra: 3/8 (not=5), Alpha: 7/11 (not=4)
  res_e_f <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_estimate_pdiff_two,
    data    = list(ds = df_edge),
    encoded = TRUE,
    options = list(switch = "from_raw", outcome_variable = list("out"), grouping_variable = "grp", count_NA = FALSE, show_ratio = TRUE)
  )
  exp_e_f <- as.data.frame(statpsych::ci.oddsratio(0.05, f00 = 7, f01 = 3, f10 = 4, f11 = 5))
  testthat::expect_equal(res_e_f$table("es_odds_ratio")$rows[[1L]]$effect_size, exp_e_f$Estimate[1L], tolerance = 1e-12)
  testthat::expect_equal(res_e_f$table("es_odds_ratio")$rows[[1L]]$LL, exp_e_f$LL[1L], tolerance = 1e-12)
  testthat::expect_equal(res_e_f$table("es_odds_ratio")$rows[[1L]]$UL, exp_e_f$UL[1L], tolerance = 1e-12)

  # count_NA = TRUE -> Zebra: 3/10 (not=7), Alpha: 7/12 (not=5)
  res_e_t <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_estimate_pdiff_two,
    data    = list(ds = df_edge),
    encoded = TRUE,
    options = list(switch = "from_raw", outcome_variable = list("out"), grouping_variable = "grp", count_NA = TRUE, show_ratio = TRUE)
  )
  exp_e_t <- as.data.frame(statpsych::ci.oddsratio(0.05, f00 = 7, f01 = 3, f10 = 5, f11 = 7))
  testthat::expect_equal(res_e_t$table("es_odds_ratio")$rows[[1L]]$effect_size, exp_e_t$Estimate[1L], tolerance = 1e-12)
  testthat::expect_equal(res_e_t$table("es_odds_ratio")$rows[[1L]]$LL, exp_e_t$LL[1L], tolerance = 1e-12)
  testthat::expect_equal(res_e_t$table("es_odds_ratio")$rows[[1L]]$UL, exp_e_t$UL[1L], tolerance = 1e-12)
})

testthat::test_that("Layer 1/3: All 5 Meta-Analysis analyses parity vs esci::meta_* + D11 + moderator + forest plots", {
  mdf <- .esci_make_meta_df()

  # 1. jasp_meta_mean (from_raw + moderator + PIs + report_CIs; and from_d -> meta_d1)
  ref_mm <- esci::meta_mean(data = mdf, means = "M ref", sds = "SD ref", ns = "N ref", labels = "Study Name", moderator = "Setting")
  res_mm <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_meta_mean,
    data    = mdf,
    encoded = TRUE,
    options = list(
      switch         = "from_raw",
      means          = "M ref",
      sds            = "SD ref",
      ns             = "N ref",
      labels         = "Study Name",
      moderator      = "Setting",
      show_details   = TRUE,
      include_PIs    = TRUE,
      report_CIs     = TRUE,
      mark_zero      = TRUE
    )
  )
  .record_plots(res_mm, "meta_mean_mod", expect_legend = TRUE)
  testthat::expect_equal(res_mm$table("es_metaTable")$rows[[1L]]$effect_size, ref_mm$es_meta$effect_size[1L], tolerance = 1e-10)
  testthat::expect_equal(res_mm$table("es_meta_differenceTable")$rows[[3L]]$effect_size, ref_mm$es_meta_difference$effect_size[3L], tolerance = 1e-10)

  ref_md1 <- esci::meta_d1(data = mdf, ds = "Cohen d", ns = "N ref", labels = "Study Name")
  res_md1 <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_meta_mean,
    data    = mdf,
    encoded = TRUE,
    options = list(switch = "from_d", means = "Cohen d", ns = "N ref", labels = "Study Name", random_effects = "compare")
  )
  .record_plots(res_md1, "meta_mean_d1", expect_legend = FALSE)
  testthat::expect_equal(res_md1$table("es_metaTable")$rows[[1L]]$effect_size, ref_md1$es_meta$effect_size[1L], tolerance = 1e-10)

  # 2. jasp_meta_mdiff_two (from_raw + moderator + paired r; and from_d -> meta_d2)
  ref_m2 <- esci::meta_mdiff_two(
    data = mdf, comparison_means = "M comp", comparison_sds = "SD comp", comparison_ns = "N comp",
    reference_means = "M ref", reference_sds = "SD ref", reference_ns = "N ref",
    r = "Paired r", labels = "Study Name", moderator = "Setting", reported_effect_size = "smd_unbiased"
  )
  res_m2 <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_meta_mdiff_two,
    data    = mdf,
    encoded = TRUE,
    options = list(
      switch               = "from_raw",
      reference_means      = "M ref", reference_sds = "SD ref", reference_ns = "N ref",
      comparison_means     = "M comp", comparison_sds = "SD comp", comparison_ns = "N comp",
      r                    = "Paired r",
      labels               = "Study Name",
      moderator            = "Setting",
      reported_effect_size = "smd_unbiased",
      show_details         = TRUE,
      include_PIs          = TRUE
    )
  )
  .record_plots(res_m2, "meta_mdiff_two_mod", expect_legend = TRUE)
  testthat::expect_equal(res_m2$table("es_metaTable")$rows[[1L]]$effect_size, ref_m2$es_meta$effect_size[1L], tolerance = 1e-10)

  ref_md2 <- esci::meta_d2(data = mdf, ds = "Cohen d", comparison_ns = "N comp", reference_ns = "N ref", labels = "Study Name", assume_equal_variance = TRUE)
  res_md2 <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_meta_mdiff_two,
    data    = mdf,
    encoded = TRUE,
    options = list(switch = "from_d", reference_means = "Cohen d", reference_ns = "N ref", comparison_ns = "N comp", labels = "Study Name")
  )
  .record_plots(res_md2, "meta_mdiff_two_d2", expect_legend = FALSE)
  testthat::expect_equal(res_md2$table("es_metaTable")$rows[[1L]]$effect_size, ref_md2$es_meta$effect_size[1L], tolerance = 1e-10)

  # 3. jasp_meta_r
  ref_mr <- esci::meta_r(data = mdf, rs = "Corr r", ns = "N ref", labels = "Study Name", moderator = "Setting")
  res_mr <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_meta_r,
    data    = mdf,
    encoded = TRUE,
    options = list(rs = "Corr r", ns = "N ref", labels = "Study Name", moderator = "Setting", show_details = TRUE, mark_zero = TRUE)
  )
  .record_plots(res_mr, "meta_r_mod", expect_legend = TRUE)
  testthat::expect_equal(res_mr$table("es_metaTable")$rows[[1L]]$effect_size, ref_mr$es_meta$effect_size[1L], tolerance = 1e-10)

  # 4. jasp_meta_proportion
  ref_mp1 <- esci::meta_proportion(data = mdf, cases = "Cases ref", ns = "N ref", labels = "Study Name", moderator = "Setting")
  res_mp1 <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_meta_proportion,
    data    = mdf,
    encoded = TRUE,
    options = list(cases = "Cases ref", ns = "N ref", labels = "Study Name", moderator = "Setting", show_details = TRUE)
  )
  .record_plots(res_mp1, "meta_proportion_mod", expect_legend = TRUE)
  testthat::expect_equal(res_mp1$table("es_metaTable")$rows[[1L]]$effect_size, ref_mp1$es_meta$effect_size[1L], tolerance = 1e-10)

  # 5. jasp_meta_pdiff_two (RD + OR)
  ref_mp2 <- esci::meta_pdiff_two(
    data = mdf, reference_cases = "Cases ref", reference_ns = "N ref",
    comparison_cases = "Cases comp", comparison_ns = "N comp",
    labels = "Study Name", moderator = "Setting", reported_effect_size = "RD"
  )
  res_mp2 <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_meta_pdiff_two,
    data    = mdf,
    encoded = TRUE,
    options = list(
      reference_cases = "Cases ref", reference_ns = "N ref",
      comparison_cases = "Cases comp", comparison_ns = "N comp",
      labels = "Study Name", moderator = "Setting",
      reported_effect_size = "RD", show_details = TRUE, report_CIs = TRUE
    )
  )
  .record_plots(res_mp2, "meta_pdiff_two_mod", expect_legend = TRUE)
  testthat::expect_equal(res_mp2$table("es_metaTable")$rows[[1L]]$effect_size, ref_mp2$es_meta$effect_size[1L], tolerance = 1e-10)

  ref_mp2_or <- esci::meta_pdiff_two(
    data = mdf, reference_cases = "Cases ref", reference_ns = "N ref",
    comparison_cases = "Cases comp", comparison_ns = "N comp",
    reported_effect_size = "OR"
  )
  res_mp2_or <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_meta_pdiff_two,
    data    = mdf,
    encoded = TRUE,
    options = list(
      reference_cases = "Cases ref", reference_ns = "N ref",
      comparison_cases = "Cases comp", comparison_ns = "N comp",
      reported_effect_size = "OR"
    )
  )
  .record_plots(res_mp2_or, "meta_pdiff_two_or", expect_legend = FALSE)
  testthat::expect_equal(res_mp2_or$table("es_metaTable")$rows[[1L]]$effect_size, ref_mp2_or$es_meta$effect_size[1L], tolerance = 1e-10)

  # Additional edge cases: meta_pdiff_two (RR, AS, PETO), meta_mean reference_mean,
  # mdiff_two negative values with show_ratio, mdiff_paired enter_sdiff, estimate_r plot_as_z,
  # and empty-options safety across all 16 analyses.
  for (es_code in c("RR", "AS", "PETO")) {
    r_es <- jaspNg::jasp_test_run(
      jaspEsciNg::jasp_meta_pdiff_two,
      data    = mdf,
      encoded = TRUE,
      options = list(
        reference_cases = "Cases ref", reference_ns = "N ref",
        comparison_cases = "Cases comp", comparison_ns = "N comp",
        reported_effect_size = es_code
      )
    )
    .record_plots(r_es, paste0("meta_pdiff_", es_code), expect_legend = FALSE)
  }

  r_mm_ref <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_meta_mean,
    data    = mdf,
    encoded = TRUE,
    options = list(
      switch = "from_raw", means = "M ref", sds = "SD ref", ns = "N ref",
      reference_mean = "10", reported_effect_size = "smd_unbiased", show_details = TRUE
    )
  )
  .record_plots(r_mm_ref, "meta_mean_ref_smd", expect_legend = FALSE)

  df_neg <- .esci_make_raw_df()
  df_neg[["Score (pre)"]] <- df_neg[["Score (pre)"]] - 15
  r_neg <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_estimate_mdiff_two,
    data    = list(ds = df_neg),
    encoded = TRUE,
    options = list(switch = "from_raw", outcome_variable = list("Score (pre)"), grouping_variable = "Group A", show_ratio = TRUE, switch_comparison_order = TRUE)
  )
  .record_plots(r_neg, "mdiff_two_neg", expect_legend = TRUE)
  testthat::expect_true("neg_errors" %in% r_neg$node_ids)
  testthat::expect_false("es_m_ratioTable" %in% r_neg$node_ids)

  r_sdiff <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_estimate_mdiff_paired,
    data    = list(),
    options = list(
      switch = "from_summary", reference_mean = 10, comparison_mean = 12,
      reference_sd = 2.1, comparison_sd = 2.2, n = 20L,
      enter_r_or_sdiff = "enter_sdiff", sdiff = 1.67, summary_dirty = TRUE
    )
  )
  .record_plots(r_sdiff, "mdiff_paired_sdiff", expect_legend = TRUE)

  r_z <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_estimate_r,
    data    = list(ds = .esci_make_raw_df()),
    encoded = TRUE,
    options = list(switch = "from_raw", x = "Predictor X", y = "Score (pre)", plot_as_z = TRUE, show_mean_lines = TRUE)
  )
  .record_plots(r_z, "estimate_r_z", expect_legend = FALSE)

  # Empty-options safety for all 16 analyses (0 errors, valid empty neo-v2 document)
  for (aname in names(jaspEsciNg::MODULE$analyses)) {
    fn <- jaspEsciNg::MODULE$analyses[[aname]]
    spec <- attr(fn, "jasp_analysis")
    r_emp <- jaspNg::jasp_test_run(
      fn,
      data    = if (identical(spec$input_mode, "multi")) list() else data.frame(a = 1:5),
      options = list()
    )
    jaspNg::expect_valid_document(r_emp$document)
  }
})

# ==============================================================================
# LAYER 2 — Local Disk CAS Warm Hits on Display / Plot / Reorder Toggles
# ==============================================================================

testthat::test_that("Layer 2: jasp_local_disk_cas warm hits when toggling display/plot/HE options and reordering variables", {
  cas_dir <- tempfile("esci-cas-")
  on.exit(unlink(cas_dir, recursive = TRUE, force = TRUE), add = TRUE)
  cas <- jaspNg::jasp_local_disk_cas(cas_dir)
  df <- .esci_make_raw_df()
  mdf <- .esci_make_meta_df()

  # 1. jasp_describe: toggle mark_mean, mark_sd, histogram_bins, show_details -> CAS hit
  r1 <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_describe, data = df, cache = cas, cas_threshold_ms = 0,
    options = list(outcome_variable = "Score (pre)", show_details = FALSE, mark_mean = FALSE)
  )
  r2 <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_describe, data = df, cache = cas, cas_threshold_ms = 0,
    options = list(outcome_variable = "Score (pre)", show_details = TRUE, mark_mean = TRUE, histogram_bins = 18L)
  )
  testthat::expect_gte(r2$stats$hits, 1L)

  # 2. jasp_estimate_mdiff_two: toggle effect_size (mean <-> median), show_ratio, evaluate_hypotheses, reorder outcome vars -> CAS hit!
  m1 <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_estimate_mdiff_two, data = list(ds = df), cache = cas, cas_threshold_ms = 0,
    options = list(switch = "from_raw", outcome_variable = list("Score (pre)", "Score [post]"), grouping_variable = "Group A", effect_size = "mean_difference")
  )
  m2 <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_estimate_mdiff_two, data = list(ds = df), cache = cas, cas_threshold_ms = 0,
    options = list(switch = "from_raw", outcome_variable = list("Score [post]", "Score (pre)"), grouping_variable = "Group A", effect_size = "median_difference", show_details = TRUE, evaluate_hypotheses = TRUE, data_layout = "swarm")
  )
  testthat::expect_gte(m2$stats$hits, 2L)

  # 3. jasp_estimate_mdiff_two summary mode: toggle plot/HE options -> CAS hit
  s1 <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_estimate_mdiff_two, data = list(), cache = cas, cas_threshold_ms = 0,
    options = list(switch = "from_summary", reference_mean = 10, comparison_mean = 12, reference_sd = 3, comparison_sd = 3, reference_n = 20L, comparison_n = 20L)
  )
  s2 <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_estimate_mdiff_two, data = list(), cache = cas, cas_threshold_ms = 0,
    options = list(switch = "from_summary", reference_mean = 10, comparison_mean = 12, reference_sd = 3, comparison_sd = 3, reference_n = 20L, comparison_n = 20L, evaluate_hypotheses = TRUE, show_calculations = TRUE)
  )
  testthat::expect_gte(s2$stats$hits, 1L)

  # 4. jasp_meta_mean: toggle show_details, include_PIs, report_CIs, mark_zero -> CAS hit
  mt1 <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_meta_mean, data = mdf, cache = cas, cas_threshold_ms = 0,
    options = list(switch = "from_raw", means = "M ref", sds = "SD ref", ns = "N ref", show_details = FALSE, mark_zero = FALSE)
  )
  mt2 <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_meta_mean, data = mdf, cache = cas, cas_threshold_ms = 0,
    options = list(switch = "from_raw", means = "M ref", sds = "SD ref", ns = "N ref", show_details = TRUE, include_PIs = TRUE, report_CIs = TRUE, mark_zero = TRUE)
  )
  testthat::expect_gte(mt2$stats$hits, 1L)
})

testthat::test_that("Regression: 2x2 interaction plot renders simple effects + tightly-scaled Difference of Differences (D11 mixed & between)", {
  set.seed(603)
  n_g <- 24L
  pre_z  <- stats::rnorm(n_g, 24.0, 3.5)
  post_z <- pre_z + stats::rnorm(n_g, 1.2, 2.0)
  pre_a  <- stats::rnorm(n_g, 36.0, 4.0)
  post_a <- pre_a + stats::rnorm(n_g, 6.3, 2.5)
  df_d11 <- data.frame(
    `Group (Arm #1)` = factor(c(rep("Zebra", n_g), rep("Alpha", n_g)), levels = c("Zebra", "Alpha")),
    `Score μ (Pre)`  = c(pre_z, pre_a),
    `Score μ [Post]` = c(post_z, post_a),
    check.names      = FALSE,
    stringsAsFactors = FALSE
  )

  res <- jaspNg::jasp_test_run(
    jaspEsciNg::jasp_estimate_mdiff_2x2,
    data    = list(ds = df_d11),
    encoded = TRUE,
    options = list(
      design                  = "mixed",
      outcome_variable_level1 = "Score μ (Pre)",
      outcome_variable_level2 = "Score μ [Post]",
      grouping_variable       = "Group (Arm #1)",
      repeated_measures_name  = "Session",
      outcome_variable_name   = "Performance",
      conf_level              = 0.95,
      evaluate_hypotheses     = TRUE,
      null_boundary           = 0.0
    )
  )
  .record_plots(res, "mdiff_2x2_mixed_d11_reg", expect_legend = TRUE)

  int_spec <- res$node("interaction")$spec
  left_layers  <- unclass(int_spec$hconcat[[1L]]$layer)
  right_layers <- unclass(int_spec$hconcat[[2L]]$layer)

  # Left panel must plot the 2 simple-effect estimates (not the 4 raw cells / raw dots)
  left_marks <- vapply(left_layers, function(ly) ly$mark$type, character(1L))
  testthat::expect_false("circle" %in% left_marks)
  pt_lyr <- Filter(function(ly) identical(ly$mark$type, "point"), left_layers)[[1L]]
  pt_df <- as.data.frame(pt_lyr$data$values, stringsAsFactors = FALSE)
  testthat::expect_equal(nrow(pt_df), 2L)
  testthat::expect_identical(as.character(pt_df$group), c("Zebra", "Alpha"))
  # Left y-domain tightly frames the simple effects (~0..10), not raw 15..55 Performance scale
  y_dom_left <- as.numeric(pt_lyr$encoding$y$scale$domain)
  testthat::expect_lt(y_dom_left[2L], 15.0)
  testthat::expect_identical(pt_lyr$encoding$y$axis$title, "Simple Effect (Score \u03bc [Post] \u2012 Score \u03bc (Pre))")
  testthat::expect_identical(pt_lyr$encoding$x$axis$title, "Group (Arm #1)")

  # Reference horizontal guidelines match the two plotted simple-effect estimates exactly
  guide_lyr <- left_layers[[1L]]
  guide_ys <- sort(as.numeric(guide_lyr$data$values$yg))
  pt_ys    <- sort(as.numeric(pt_df$est))
  testthat::expect_equal(guide_ys, pt_ys, tolerance = 1e-10)

  # Right panel Difference of Differences axis is tightly scaled (span < 20, not squashed 0..50)
  rpt_lyr <- Filter(function(ly) identical(ly$mark$type, "point"), right_layers)[[1L]]
  y_dom_right <- as.numeric(rpt_lyr$encoding$y$scale$domain)
  testthat::expect_lt(diff(y_dom_right), 20.0)
  testthat::expect_identical(rpt_lyr$encoding$y$axis$title, "Difference of Differences")
  testthat::expect_gte(as.numeric(rpt_lyr$encoding$x$axis$labelLimit), 240)
})

# ==============================================================================
# LAYER 3 (FINAL GATE) — Strict Node vega-lite@6.5.0 + vega.parse() + Zero Rplots.pdf
# ==============================================================================

testthat::test_that("Layer 3: ALL emitted VL6 plots compile cleanly via Node vega-lite@6.5.0 + vega.parse() with 0 warnings/errors and zero Rplots.pdf leaks", {
  testthat::expect_false(file.exists("Rplots.pdf"))
  items <- .PLOT_ACCUM$items
  testthat::expect_gte(length(items), 25L)

  node_mods <- .find_vl6_node_modules()
  testthat::skip_if(is.null(node_mods), "Node vega-lite@6.x not found")

  tmp_jsonl <- tempfile("esci-vl6-", fileext = ".jsonl")
  on.exit(unlink(tmp_jsonl, force = TRUE), add = TRUE)
  lines <- vapply(items, function(it) {
    jaspNg::jasp_to_json(list(
      tag           = it$tag,
      id            = it$id,
      expect_legend = it$expect_legend,
      spec          = it$spec
    ))
  }, character(1L))
  writeLines(lines, tmp_jsonl, useBytes = TRUE)

  vl_entry <- file.path(node_mods, "vega-lite", "build", "index.js")
  vega_entry <- file.path(node_mods, "vega", "index.js")
  js_script <- sprintf('
import fs from "node:fs";
import * as vl from %s;
import * as vega from %s;
const raw = fs.readFileSync(process.argv[2], "utf8").trim();
const lines = raw.split(/\\r?\\n/);
let errs = 0, warns = 0, legendErrs = 0, zoomErrs = 0;
for (const line of lines) {
  const it = JSON.parse(line);
  const rawStr = JSON.stringify(it.spec);
  if (rawStr.includes("jasp_zoom")) {
    zoomErrs++;
    console.error("FORBIDDEN jasp_zoom in", it.tag, it.id);
  }
  const logger = {
    level: () => 4,
    warn: (...a) => { warns++; console.error("VL WARN", it.tag, it.id, ...a); },
    error: (...a) => { errs++; console.error("VL ERR ", it.tag, it.id, ...a); },
    info: () => {}, debug: () => {}
  };
  try {
    const compiled = vl.compile(it.spec, { logger });
    vega.parse(compiled.spec);
    if (it.expect_legend) {
      const hasLegend = Array.isArray(compiled.spec.legends) && compiled.spec.legends.length >= 1;
      if (!hasLegend) {
        legendErrs++;
        console.error("MISSING LEGEND", it.tag, it.id);
      }
    }
  } catch (e) {
    errs++;
    console.error("COMPILE EXCEPTION", it.tag, it.id, e.message);
  }
}
console.log(`VL6_RESULT version=${vl.version} total=${lines.length} errs=${errs} warns=${warns} legendErrs=${legendErrs} zoomErrs=${zoomErrs}`);
if (errs > 0 || warns > 0 || legendErrs > 0 || zoomErrs > 0) process.exit(1);
', jaspNg::jasp_to_json(vl_entry), jaspNg::jasp_to_json(vega_entry))

  tmp_js <- tempfile("esci-vl6-", fileext = ".mjs")
  on.exit(unlink(tmp_js, force = TRUE), add = TRUE)
  writeLines(js_script, tmp_js, useBytes = TRUE)

  out <- system2(
    "node",
    args = c(tmp_js, tmp_jsonl),
    stdout = TRUE,
    stderr = TRUE
  )
  status <- attr(out, "status")
  if (is.null(status)) status <- 0L
  testthat::expect_equal(status, 0L, info = paste(out, collapse = "\n"))
  testthat::expect_true(any(grepl("version=6\\.5\\.", out)), info = paste(out, collapse = "\n"))
  cat(paste0("\n", paste(out, collapse = "\n"), "\n"))
})
