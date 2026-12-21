# The direct plotly figures of the Plot cards and the Trajectory scatter (R/plot_figures.R, Plan A Level 2,
# 2026-10-26): traces, object keys, pinned and ghost points, axes, legends, the jitter of the ggplot layers they
# replaced and the LOESS trends, on synthetic rows.

.plot_figures_env <- function() {
  env <- new.env(parent = globalenv())
  env$PHENOTYPE_RETIRED <- c("Endocrine", "T cell", "Immune")
  env$phenotype_is_kept <- function(x) !(as.character(x) %in% env$PHENOTYPE_RETIRED)
  env$ISLET_FONT_SIZES <- list(base = 18, title = 18, subtitle = 15, axis_title = 16, axis_text = 16,
                               legend_title = 16, legend_text = 16, strip = 16, dense_min = 14, hover = 15,
                               annotation = 15)
  env$plotly_islet_fonts <- function() list(global = list(size = 18), title = list(size = 18),
                                            axis_title = list(size = 16), axis_tick = list(size = 16),
                                            legend_title = list(size = 16), legend_text = list(size = 16),
                                            colorbar_title = list(size = 16), hover = list(size = 15),
                                            annotation = list(size = 15))
  env$plotly_islet_config <- function(p, ...) p
  env$plotly_title_with_sub <- function(title, subtitle = NULL)
    if (is.null(subtitle) || !nzchar(trimws(subtitle))) title else paste0(title, "<br><sup>", subtitle, "</sup>")
  env$plotly_islet_empty <- function(msg) plotly::layout(plotly::plotly_empty(type = "scatter", mode = "markers"),
                                                        title = list(text = msg))
  env$islet_umap_order <- function(n) order((seq_len(n) * 0.6180339887498949) %% 1)
  env$`%||%` <- function(a, b) if (is.null(a)) b else a
  sys.source(.find_source("R/trajectory_links.R"), envir = env)
  sys.source(.find_source("R/plot_types.R"), envir = env)
  sys.source(.find_source("R/balanced_trajectory.R"), envir = env)
  sys.source(.find_source("R/plot_figures.R"), envir = env)
  env
}

.status_cols <- c("ND" = "#3366CC", "Aab+" = "#FF6600", "T1D" = "#109618")

# 120 objects of three donors; row 1 an extreme flagged outlier, row 2 an unflagged object above the fitted axis.
.figure_rows <- function(n_per = 40) {
  set.seed(1)
  status <- rep(c("ND", "Aab+", "T1D"), each = n_per)
  diam <- stats::runif(3 * n_per, 20, 300)
  value <- abs(stats::rnorm(3 * n_per, 10, 4))
  value[1] <- 500
  value[2] <- 150
  rows <- data.frame(`Case ID` = rep(c(6001, 6002, 6003), each = n_per), islet_key = paste0("Islet_", seq_len(3 * n_per)),
                     donor_status = status, value = value, islet_diam_um = diam,
                     diam_mid = 12.5 + 25 * floor(diam / 25), is_outlier = c(TRUE, rep(FALSE, 3 * n_per - 1)),
                     check.names = FALSE, stringsAsFactors = FALSE)
  rows$link_key <- paste0(rows$`Case ID`, "|", rows$islet_key)
  rows
}
.figure_summary <- function(rows) {
  rows <- rows[!rows$is_outlier, ]
  out <- do.call(rbind, lapply(split(rows, list(rows$donor_status, rows$diam_mid), drop = TRUE), function(d) {
    m <- mean(d$value); se <- stats::sd(d$value) / sqrt(nrow(d)); if (!is.finite(se)) se <- 0
    data.frame(donor_status = d$donor_status[1], diam_mid = d$diam_mid[1], y = m, ymin = m - se, ymax = m + se,
               n = nrow(d), stringsAsFactors = FALSE)
  }))
  rownames(out) <- NULL
  out
}
.hover <- function(rows) stats::setNames(paste0("hover ", rows$islet_key), rows$link_key)
.diameter_opts <- function(...) utils::modifyList(
  list(color_by = "donor_status", status_cols = .status_cols, donor_pal = NULL, show_points = TRUE, pt_size = 3,
       pt_alpha = 0.4, log_x = FALSE, log_y = FALSE, binwidth = 25, counts = FALSE, smooth = FALSE,
       stat_label = "Mean ± SE", ylab = "Value", title = "Value vs Islet Size", clip = TRUE), list(...))
.status_opts <- function(...) utils::modifyList(
  list(color_by = "donor_status", status_cols = .status_cols, donor_pal = NULL, show_points = TRUE, pt_size = 3,
       pt_alpha = 0.4, log_y = FALSE, box = FALSE, ylab = "Value", title = "Distribution", clip = TRUE), list(...))
.traces <- function(fig) plotly::plotly_build(fig)$x$data
.keyed <- function(traces) Filter(function(t) !is.null(t$key) && identical(t$mode, "markers"), traces)
.keys <- function(trace) as.character(unlist(trace$key))
# plotly_build() gives every trace an error_y color; the summary points are those with an error array.
.with_error <- function(traces) Filter(function(t) !is.null(t$error_y$array), traces)

test_that("the diameter figure draws the objects with their keys, pins the object above the axis and ghosts the outlier", {
  skip_if_not_installed("plotly")
  env <- .plot_figures_env()
  rows <- .figure_rows()
  fig <- env$plot_diameter_figure(rows, .figure_summary(rows), .hover(rows), .diameter_opts())
  b <- plotly::plotly_build(fig)
  keyed <- .keyed(b$x$data)
  expect_length(keyed, 3)
  normal <- keyed[[1]]
  expect_equal(sort(.keys(normal)), sort(rows$link_key[-(1:2)]))
  expect_equal(unlist(normal$text)[1], paste0("hover ", rows$islet_key[3]))
  triangle <- keyed[[2]]
  expect_equal(.keys(triangle), rows$link_key[2])
  expect_equal(triangle$marker$symbol, "triangle-up-open")
  ghost <- keyed[[3]]
  expect_equal(.keys(ghost), rows$link_key[1])
  expect_equal(ghost$marker$symbol, "x-thin-open")
  # Both sit at the top edge of the fitted axis, below the true values.
  expect_lt(max(unlist(triangle$y)), 150)
  expect_equal(unlist(triangle$y), unlist(ghost$y))
  expect_false(isTRUE(b$x$layout$yaxis$autorange))
  expect_match(b$x$layout$title$text, "1 off scale")
  # One summary line and one summary point trace (with error bars and the legend) per donor status.
  summary <- .with_error(b$x$data)
  expect_equal(vapply(summary, `[[`, "", "name"), c("ND", "Aab+", "T1D"))
  expect_true(all(vapply(summary, function(t) isTRUE(t$showlegend), logical(1))))
  lines <- Filter(function(t) identical(t$mode, "lines"), b$x$data)
  expect_length(lines, 3)
})

test_that("the diameter figure follows its View options", {
  skip_if_not_installed("plotly")
  env <- .plot_figures_env()
  rows <- .figure_rows()
  sm <- .figure_summary(rows)
  hover <- .hover(rows)
  # Log axes: a log x-axis with power-of-ten ticks (object areas) and a pseudo-log y-axis with its own ticks; the log y-axis is
  # never clipped, so nothing is pinned.
  b <- plotly::plotly_build(env$plot_diameter_figure(rows, sm, hover, .diameter_opts(log_x = TRUE, log_y = TRUE)))
  expect_equal(b$x$layout$xaxis$type, "log")
  expect_equal(b$x$layout$xaxis$tickvals[1:3], c(10, 100, 1000))
  expect_true(length(b$x$layout$yaxis$tickvals) >= 2)
  expect_length(.keyed(b$x$data), 2)
  expect_false(grepl("off scale", b$x$layout$title$text))
  # LOESS: a smooth curve per status replaces the straight summary line.
  b <- plotly::plotly_build(env$plot_diameter_figure(rows, sm, hover, .diameter_opts(smooth = TRUE)))
  lines <- Filter(function(t) identical(t$mode, "lines"), b$x$data)
  expect_length(lines, 3)
  expect_true(all(vapply(lines, function(t) length(t$x) == 80, logical(1))))
  # Color by donor: the points carry the donor colors, the legend lists the donors, not the statuses.
  pal <- c("6001" = "#111111", "6002" = "#222222", "6003" = "#333333")
  b <- plotly::plotly_build(env$plot_diameter_figure(rows, sm, hover, .diameter_opts(color_by = "donor_id", donor_pal = pal)))
  normal <- .keyed(b$x$data)[[1]]
  expect_true(all(unlist(normal$marker$color) %in% pal))
  legend <- Filter(function(t) isTRUE(t$showlegend), b$x$data)
  expect_equal(vapply(legend, `[[`, "", "name"), names(pal))
  expect_equal(b$x$layout$legend$title$text, "Subject ID")
  # No points: only the summaries.
  b <- plotly::plotly_build(env$plot_diameter_figure(rows, sm, hover, .diameter_opts(show_points = FALSE)))
  expect_length(.keyed(b$x$data), 0)
  expect_false(grepl("off scale", b$x$layout$title$text))
})

test_that("the status figure draws a violin or box per status present, the points with keys, and the ghosts on top", {
  skip_if_not_installed("plotly")
  env <- .plot_figures_env()
  rows <- .figure_rows()
  b <- plotly::plotly_build(env$plot_status_figure(rows, .hover(rows), .status_opts()))
  violins <- Filter(function(t) identical(t$type, "violin"), b$x$data)
  expect_equal(vapply(violins, `[[`, "", "name"), c("ND", "Aab+", "T1D"))
  expect_equal(vapply(violins, `[[`, 1, "x0"), c(1, 2, 3))
  # Every kept value is in its violin, the flagged outlier in none.
  expect_equal(sum(vapply(violins, function(t) length(t$y), 1L)), nrow(rows) - 1L)
  keyed <- .keyed(b$x$data)
  expect_length(keyed, 3)
  expect_equal(length(.keys(keyed[[1]])), nrow(rows) - 2L)
  expect_equal(.keys(keyed[[2]]), rows$link_key[2])
  expect_equal(.keys(keyed[[3]]), rows$link_key[1])
  expect_equal(b$x$layout$xaxis$ticktext, c("ND", "Aab+", "T1D"))
  expect_false(isTRUE(b$x$layout$showlegend))
  expect_match(b$x$layout$title$text, "1 off scale")
  # Boxes instead of violins; a status without rows has no slot.
  b <- plotly::plotly_build(env$plot_status_figure(rows[rows$donor_status != "Aab+", ], .hover(rows), .status_opts(box = TRUE)))
  boxes <- Filter(function(t) identical(t$type, "box"), b$x$data)
  expect_equal(vapply(boxes, `[[`, "", "name"), c("ND", "T1D"))
  expect_equal(b$x$layout$xaxis$ticktext, c("ND", "T1D"))
  # Log y: ticks on the pseudo-log scale, every point shown.
  b <- plotly::plotly_build(env$plot_status_figure(rows, .hover(rows), .status_opts(log_y = TRUE)))
  expect_true(length(b$x$layout$yaxis$tickvals) >= 2)
  expect_length(.keyed(b$x$data), 2)
})

test_that("the jitter matches ggplot2::position_jitter() with the same seed, and leaves the RNG stream alone", {
  skip_if_not_installed("ggplot2")
  env <- .plot_figures_env()
  d <- data.frame(x = rep(1:3, each = 5), y = rep(c(1, 2, 3, 5, 8), 3))
  layer <- ggplot2::layer_data(ggplot2::ggplot(d, ggplot2::aes(x, y)) +
                                 ggplot2::geom_point(position = ggplot2::position_jitter(width = 0.18, height = 0.4, seed = 17)))
  j <- env$plot_jitter(d$x, d$y, 0.18, 0.4, 17)
  expect_equal(j$x, layer$x)
  expect_equal(j$y, layer$y)
  expect_equal(env$plot_jitter_default_height(d$y), 0.4 * ggplot2::resolution(d$y, zero = FALSE))
  set.seed(99); before <- stats::runif(3)
  set.seed(99); invisible(env$plot_jitter(d$x, d$y, 1, 1, 17)); after <- stats::runif(3)
  expect_equal(before, after)
})

test_that("the LOESS curve is the weighted loess fit with ggplot2's 95 % band", {
  env <- .plot_figures_env()
  set.seed(3)
  x <- stats::runif(200); y <- sin(3 * x) + stats::rnorm(200, 0, 0.2); w <- log1p(stats::rpois(200, 20))
  curve <- env$plot_loess_curve(x, y, w, span = 0.75, se = TRUE)
  fit <- stats::loess(y ~ x, data = data.frame(x = x, y = y, w = w), weights = w, span = 0.75)
  pred <- stats::predict(fit, data.frame(x = curve$x), se = TRUE)
  expect_equal(curve$y, as.numeric(pred$fit))
  expect_equal(curve$ci, as.numeric(pred$se.fit) * stats::qt(0.975, pred$df))
  expect_equal(nrow(curve), 80)
  expect_null(env$plot_loess_curve(1:2, c(1, 2), span = 0.75))
})

.traj_df <- function(n = 300) {
  set.seed(5)
  status <- sample(c("ND", "Aab+", "T1D"), n, replace = TRUE)
  data.frame(case_id = as.character(6000 + match(status, c("ND", "Aab+", "T1D"))), islet_key = paste0("Islet_", seq_len(n)),
             pt = stats::runif(n), value = stats::rnorm(n), donor_status = status, donor_id = status,
             total_cells = stats::rpois(n, 30) + 10L, islet_diam_um = stats::runif(n, 20, 200),
             link_key = paste0(6000 + match(status, c("ND", "Aab+", "T1D")), "|Islet_", seq_len(n)),
             stringsAsFactors = FALSE)
}
.traj_opts <- function(df, ...) utils::modifyList(
  list(color_by = "donor_status", colours = .status_cols, colour_label = "Subject Status", size_by = "uniform",
       point_size = 3, alpha = 0.6, trend = "by_donor", show_ci = TRUE, status_cols = .status_cols, ink = "#000000",
       x_label = "Pseudotime", y_label = "Value", pt_ext = list(dom = c(0, 1), jitter = 0.012, lim = c(-0.012, 1.012))),
  list(...))

test_that("the trajectory scatter is one keyed trace with the trends and bands of the chosen kind", {
  skip_if_not_installed("plotly")
  env <- .plot_figures_env()
  df <- .traj_df()
  b <- plotly::plotly_build(env$trajectory_scatter_figure(df, .traj_opts(df)))
  keyed <- .keyed(b$x$data)
  expect_length(keyed, 1)
  expect_equal(sort(.keys(keyed[[1]])), sort(df$link_key))
  expect_equal(length(unlist(keyed[[1]]$marker$color)), nrow(df))
  bands <- Filter(function(t) identical(t$fill, "toself"), b$x$data)
  lines <- Filter(function(t) identical(t$mode, "lines") && is.null(t$fill), b$x$data)
  expect_length(bands, 3)
  expect_length(lines, 3)
  expect_equal(b$x$layout$xaxis$range, c(-0.012, 1.012))
  expect_false(isTRUE(b$x$layout$showlegend))
  # The overall trend: one band and one line in the ink color; no trend at all when asked.
  b <- plotly::plotly_build(env$trajectory_scatter_figure(df, .traj_opts(df, trend = "overall")))
  lines <- Filter(function(t) identical(t$mode, "lines") && is.null(t$fill), b$x$data)
  expect_length(lines, 1)
  expect_equal(lines[[1]]$line$color, "#000000")
  expect_length(Filter(function(t) identical(t$fill, "toself"), b$x$data), 1)
  b <- plotly::plotly_build(env$trajectory_scatter_figure(df, .traj_opts(df, trend = "none", show_ci = FALSE)))
  expect_length(Filter(function(t) identical(t$mode, "lines"), b$x$data), 0)
})

test_that("exact position mode preserves each measured coordinate, including true zeros", {
  skip_if_not_installed("plotly")
  env <- .plot_figures_env()
  df <- .traj_df()
  df$value <- rep_len(log1p(c(0, 1 / 517, 11 / 517)), nrow(df))
  opts <- .traj_opts(df, trend = "none", spread_ties = FALSE)
  built <- plotly::plotly_build(env$trajectory_scatter_figure(df, opts))
  points <- .keyed(built$x$data)[[1]]
  expect_identical(as.numeric(points$y), df$value[match(.keys(points), df$link_key)])
  expect_identical(as.numeric(points$x), df$pt[match(.keys(points), df$link_key)])
  for (constant in c(0, log1p(1))) {
    df$value <- constant
    built <- plotly::plotly_build(env$trajectory_scatter_figure(df, opts))
    expect_true(all(.keyed(built$x$data)[[1]]$y == constant))
    expect_lt(built$x$layout$yaxis$range[1], constant)
    expect_gt(built$x$layout$yaxis$range[2], constant)
  }
})

test_that("tie spreading separates endpoints within bounds, without changing hover or trend", {
  skip_if_not_installed("plotly")
  env <- .plot_figures_env()
  df <- .traj_df()
  df$pt <- rep_len(c(0, 0.5, 1), nrow(df))
  df$value <- rep_len(c(0, log1p(.5), log1p(1)), nrow(df))
  df$value[17] <- 0.1234
  build <- function(d, spread, size_by) {
    opts <- .traj_opts(d, trend = "none", spread_ties = spread, size_by = size_by)
    plotly::plotly_build(env$trajectory_scatter_figure(d, opts))$x
  }
  for (size in c("total_cells", "uniform", "islet_diam_um")) {
    built <- build(df, TRUE, size)
    points <- .keyed(built$data)[[1]]
    idx <- match(.keys(points), df$link_key)
    y <- as.numeric(points$y); x <- as.numeric(points$x)
    expect_true(all(x > 0 & x < 1))
    expect_true(all(y > 0 & y < log1p(1)))
    expect_identical(y[idx == 17], df$value[17])
    for (v in c(0, log1p(1))) {
      heights <- y[df$value[idx] == v]
      expect_length(unique(heights), length(heights))
      expect_gt(diff(range(heights)), .02 * log1p(1))
    }
    expect_true(all(grepl("Value: 0<br>", points$text[df$value[idx] == 0], fixed = TRUE)))
    expect_true(all(y > built$layout$yaxis$range[1] & y < built$layout$yaxis$range[2]))
    reordered <- .keyed(build(df[rev(seq_len(nrow(df))), ], TRUE, size)$data)[[1]]
    expect_identical(y, as.numeric(reordered$y)[match(.keys(points), .keys(reordered))])
  }
  df$value <- 0
  points <- .keyed(build(df, TRUE, "uniform")$data)[[1]]
  expect_true(all(points$y == 0))
  expect_length(unique(points$x), nrow(df))
  df <- .traj_df()
  df$value[1:20] <- 0
  curves <- function(spread) {
    opts <- .traj_opts(df, spread_ties = spread)
    Filter(function(t) identical(t$mode, "lines"), plotly::plotly_build(env$trajectory_scatter_figure(df, opts))$x$data)
  }
  expect_equal(lapply(curves(TRUE), "[[", "y"), lapply(curves(FALSE), "[[", "y"))
})

test_that("the trajectory scatter sizes points by cell count on ggplot2's area scale and is deterministic", {
  skip_if_not_installed("plotly")
  env <- .plot_figures_env()
  df <- .traj_df()
  b <- plotly::plotly_build(env$trajectory_scatter_figure(df, .traj_opts(df, size_by = "total_cells", point_size = 2)))
  size <- unlist(.keyed(b$x$data)[[1]]$marker$size)
  expect_length(size, nrow(df))
  expect_equal(min(size), 0.3 * 2 * 96 / 25.4)
  expect_equal(max(size), 3.0 * 2 * 96 / 25.4)
  first <- plotly::plotly_build(env$trajectory_scatter_figure(df, .traj_opts(df)))$x$data[[1]]
  second <- plotly::plotly_build(env$trajectory_scatter_figure(df, .traj_opts(df)))$x$data[[1]]
  expect_equal(unlist(first$x), unlist(second$x))
  expect_equal(unlist(first$y), unlist(second$y))
  # Jittered, within the padded domain, and never piled on the endpoints.
  expect_true(all(unlist(first$x) >= -0.012 & unlist(first$x) <= 1.012))
  expect_false(any(unlist(first$x) %in% c(0, 1)))
})

# One donor status, two donors on a common axis. Donor 6001 has 180 objects of 400 cells on a rising line, donor
# 6002 has 20 objects of 3 cells on a falling line, each at the middle of a twentieth of the axis. An object's
# donor weight is 1 / (2 x its donor's objects), so each donor is half of the weight.
.traj_two_donor_df <- function() {
  set.seed(11)
  n <- c(180L, 20L)
  pt <- c(seq(0, 1, length.out = n[1]), (seq_len(n[2]) - 0.5) / n[2])
  donor <- rep(c("6001", "6002"), n)
  value <- ifelse(donor == "6001", pt, 1 - pt) + stats::rnorm(sum(n), 0, 0.02)
  data.frame(case_id = donor, islet_key = paste0("Islet_", seq_len(sum(n))), pt = pt, value = value,
             donor_status = "ND", donor_id = donor, total_cells = rep(c(400L, 3L), n), islet_diam_um = 100,
             donor_weight = rep(1 / (2 * n), n), link_key = paste0(donor, "|Islet_", seq_len(sum(n))),
             stringsAsFactors = FALSE)
}

test_that("the trajectory trend is the LOESS weighted by the subject weight, not by cell count", {
  skip_if_not_installed("plotly")
  env <- .plot_figures_env()
  df <- .traj_two_donor_df()
  traces <- function(d, ...) plotly::plotly_build(env$trajectory_scatter_figure(d, .traj_opts(d, ...)))$x$data
  lines <- function(d, ...) Filter(function(t) identical(t$mode, "lines") && is.null(t$fill), traces(d, ...))
  expected <- env$plot_loess_curve(df$pt, df$value, df$donor_weight, span = 0.75, se = TRUE)
  by_cells <- env$plot_loess_curve(df$pt, df$value, log1p(df$total_cells), span = 0.75, se = TRUE)
  for (trend in c("overall", "by_donor")) {
    drawn <- lines(df, trend = trend)
    expect_length(drawn, 1)
    expect_equal(as.numeric(drawn[[1]]$x), signif(expected$x, 5))
    expect_equal(as.numeric(drawn[[1]]$y), signif(expected$y, 5))
    band <- Filter(function(t) identical(t$fill, "toself"), traces(df, trend = trend))
    expect_length(band, 1)
    expect_equal(as.numeric(band[[1]]$y), signif(c(expected$y + expected$ci, rev(expected$y - expected$ci)), 5))
    # The drawn trend is not the one weighted by cell count.
    expect_gt(max(abs(as.numeric(drawn[[1]]$y) - by_cells$y)), 0.3)
  }
  # Each donor is half of the weight, so the trend lies between the two donors' opposite lines. A trend weighted
  # by cell count follows the donor with nine times the objects and the larger objects.
  expect_lt(max(abs(expected$y - 0.5)), 0.05)
  expect_gt(max(abs(by_cells$y - 0.5)), 0.3)
  expect_gt(max(abs(expected$y - by_cells$y)), 0.3)
  # With two statuses, each status trend uses the weights of its own objects. The second status holds the same
  # objects in reverse order, so its weights do not start with those of the first.
  second <- df[rev(seq_len(nrow(df))), ]
  second$case_id <- second$donor_id <- ifelse(second$case_id == "6001", "6003", "6004")
  second$donor_status <- "T1D"
  second$link_key <- paste0(second$case_id, "|", second$islet_key)
  both <- rbind(df, second)
  drawn <- lines(both, trend = "by_donor", show_ci = FALSE)
  expect_length(drawn, 2)
  for (s in c("ND", "T1D")) {
    i <- which(both$donor_status == s)
    own <- env$plot_loess_curve(both$pt[i], both$value[i], both$donor_weight[i], span = 0.75)
    line <- Filter(function(t) identical(t$line$color, unname(.status_cols[s])), drawn)
    expect_length(line, 1)
    expect_equal(as.numeric(line[[1]]$y), signif(own$y, 5))
    expect_lt(max(abs(own$y - 0.5)), 0.05)
  }
  # Without a donor weight for every object, every object counts the same.
  equal <- env$plot_loess_curve(df$pt, df$value, rep(1, nrow(df)), span = 0.75)
  expect_equal(equal$y, env$plot_loess_curve(df$pt, df$value, span = 0.75)$y)
  no_weight <- df[setdiff(names(df), "donor_weight")]
  expect_equal(as.numeric(lines(no_weight, trend = "overall", show_ci = FALSE)[[1]]$y), signif(equal$y, 5))
  incomplete <- df
  incomplete$donor_weight[3] <- NA
  expect_equal(as.numeric(lines(incomplete, trend = "overall", show_ci = FALSE)[[1]]$y), signif(equal$y, 5))
})

test_that("without a root the trajectory scatter marks none, keeps its draw order and ends each hover with the registered flags", {
  skip_if_not_installed("plotly")
  env <- .plot_figures_env()
  df <- .traj_df()
  n <- nrow(df)
  df$pt[1:3] <- 0
  df$value[1:3] <- 0
  df$object_uuid <- paste0("object-", seq_len(n))
  df$few_endocrine_cells <- seq_len(n) %in% 1:2
  df$outside_nd_size_range <- seq_len(n) %in% 2:3
  df$one_cell_shift <- c(0.2189, 0.031, NA, rep(0.1, n - 3L))
  opts <- .traj_opts(df, trend = "none", spread_ties = TRUE, x_hover = "Subject-balanced percentile")
  keyed <- .keyed(plotly::plotly_build(env$trajectory_scatter_figure(df, opts))$x$data)
  expect_length(keyed, 1)
  points <- keyed[[1]]
  expect_identical(.keys(points), df$link_key[env$islet_umap_order(n)])
  expect_false(any(unlist(points$marker$symbol) %in% "star"))
  expect_length(unique(unlist(points$marker$size)), 1L)
  at <- match(df$link_key, .keys(points))
  # The three tied objects are all spread: none keeps the measured position.
  expect_false(any(as.numeric(points$x)[at[1:3]] == 0))
  expect_length(unique(as.numeric(points$x)[at[1:3]]), 3L)
  text <- unlist(points$text)[at]
  expect_false(any(grepl("DPT root|UUID", text)))
  expect_true(startsWith(text[1], paste0("Subject Status: ", df$donor_status[1], "<br>Subject: ", df$case_id[1],
                                         "<br>Islet: Islet_1<br>Subject-balanced percentile: 0<br>Value: 0<br>Cells: ",
                                         df$total_cells[1])))
  cells <- paste0("<br>Cells: ", df$total_cells)
  expect_true(endsWith(text[1], paste0(cells[1], "<br>Largest one-cell shift: 0.22<br>1–2 intra endocrine cells")))
  expect_true(endsWith(text[2], paste0(cells[2], "<br>Largest one-cell shift: 0.03<br>1–2 intra endocrine cells",
                                       "<br>Outside the ND size range")))
  expect_true(endsWith(text[3], paste0(cells[3], "<br>Outside the ND size range")))
  expect_true(endsWith(text[4], paste0(cells[4], "<br>Largest one-cell shift: 0.10")))
  # The flag lines need all three columns.
  two_columns <- df[setdiff(names(df), "outside_nd_size_range")]
  points <- .keyed(plotly::plotly_build(env$trajectory_scatter_figure(two_columns, opts))$x$data)[[1]]
  expect_true(all(grepl("<br>Cells: [0-9]+$", unlist(points$text))))
  # Without the three flag columns the hover ends with the cell count, and the pseudotime line has its default name.
  plain <- .traj_df()
  points <- .keyed(plotly::plotly_build(env$trajectory_scatter_figure(plain, .traj_opts(plain, trend = "none")))$x$data)[[1]]
  text <- unlist(points$text)
  expect_true(all(grepl("<br>Pseudotime: ", text, fixed = TRUE)))
  expect_true(all(grepl("<br>Cells: [0-9]+$", text)))
  expect_identical(.keys(points), plain$link_key[env$islet_umap_order(nrow(plain))])
})

test_that("the root of the fit is a star at its measured position, painted last, and trend_weight sets the LOESS weights", {
  skip_if_not_installed("plotly")
  env <- .plot_figures_env()
  df <- .traj_df()
  n <- nrow(df)
  df$pt[1:3] <- 0
  df$value[1:3] <- 0
  df$is_dpt_root <- seq_len(n) == 2L
  points <- .keyed(plotly::plotly_build(env$trajectory_scatter_figure(df, .traj_opts(df, trend = "none", spread_ties = TRUE)))$x$data)[[1]]
  symbols <- unlist(points$marker$symbol)
  expect_identical(which(symbols == "star"), n)
  expect_identical(.keys(points)[n], df$link_key[2])
  expect_equal(c(as.numeric(points$x)[n], as.numeric(points$y)[n]), c(0, 0))
  expect_gte(unlist(points$marker$size)[n], 13)
  expect_identical(which(grepl("<br>DPT root", unlist(points$text), fixed = TRUE)), n)
  expect_setequal(.keys(points), df$link_key)

  two <- .traj_two_donor_df()
  opts <- .traj_opts(two, trend = "overall", show_ci = FALSE)
  opts$trend_weight <- log1p(two$total_cells)
  drawn <- Filter(function(t) identical(t$mode, "lines"), plotly::plotly_build(env$trajectory_scatter_figure(two, opts))$x$data)
  by_cells <- env$plot_loess_curve(two$pt, two$value, log1p(two$total_cells), span = 0.75)
  expect_equal(as.numeric(drawn[[1]]$y), signif(by_cells$y, 5))
})
