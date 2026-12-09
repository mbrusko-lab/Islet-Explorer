source(.find_source("R/trajectory_links.R"))
source(.find_source("R/trajectory_donor_metadata.R"))

# The destiny fallback with only the app definitions its graph inputs use.
trajectory_input_env <- function() {
  env <- new.env(parent = globalenv())
  need <- c("TRAJ_MIN_CELLS", "object_class_key", "object_class_arg", "PHENOTYPE_RETIRED", "phenotype_is_conflict", "UNCLASSIFIED_KEYS", "UNCLASSIFIED_RAW_TO_KEY",
            "MACROPHAGE_LABELS", "MACROPHAGE_LABEL_PATTERN", "MACROPHAGE_KEY_PATTERN", "is_macrophage_label",
            "macrophage_profile", "unclassified_collapse", "phenotype_is_unclassified", "UNCLASSIFIED_PARENT", "PHENOTYPE_DISPLAY_NAMES", "phenotype_text")
  for (expr in parse(.find_source("R/00_globals.R"))) {
    if (is.call(expr) && identical(expr[[1]], as.name("<-")) && as.character(expr[[2]])[1] %in% need) {
      eval(expr, envir = env)
    }
  }
  sys.source(.find_source("R/barlow_pseudotime.R"), envir = env)
  env
}

# The Trajectory module's helpers over a stand-in for the registered table. The helpers of other files are
# stand-ins too, and a call to a live engine stops the test.
trajectory_module_env <- function(registered = NULL) {
  env <- trajectory_input_env()
  env$trajectory_registered <- function(layout = FALSE) registered
  env$balanced_flag_lines <- function(few_endocrine_cells, outside_nd_size_range, one_cell_shift) {
    paste0("<br>flags ", few_endocrine_cells, " ", outside_nd_size_range, " ", one_cell_shift)
  }
  for (engine in c("compute_scanpy_pseudotime", "compute_barlow_pseudotime", "compute_paga_layout")) {
    assign(engine, function(...) stop("a live engine was called"), envir = env)
  }
  sys.source(.find_source("R/mod_trajectory_server.R"), envir = env)
  env
}

# Three registered objects of two donors, as trajectory_registered() returns them. Two objects share a
# percentile and a score.
.trajectory_registered_rows <- function() {
  d <- data.frame(islet_id = c("112_Cluster_2", "112_Islet_3", "6533_Islet_4"), object_uuid = c("u2", "u3", "u4"),
                  case_id = c("112", "112", "6533"), donor_status = c("ND", "ND", "T1D"),
                  pseudotime = c(0.25, 0.25, 1), score = c(-0.4, -0.4, 1.3), score_endocrine = c(-0.5, -0.2, 2),
                  score_immune = c(-0.3, -0.6, 0.6), donor_weight = c(0.25, 0.25, 0.5),
                  one_cell_shift = c(0.31, 0.02, 0), few_endocrine_cells = c(TRUE, FALSE, FALSE),
                  outside_nd_size_range = c(FALSE, FALSE, TRUE), stringsAsFactors = FALSE)
  attr(d, "method") <- "nd_reference_balanced_percentile"
  attr(d, "engine") <- "registered ND-referenced balanced score"
  attr(d, "n_donors") <- 2L
  d
}

# trajectory_ui() built with the app's own panel helpers. The pieces of other tabs and files are plain stand-ins.
# `ready` is the provenance record of the registered analysis; NULL means none is served.
trajectory_page <- function(ready = list(n_donors = 20L)) {
  env <- trajectory_module_env()
  panels <- c("card_help", "card_heading_text", "card_title_help", "control_panel", "control_grid", "control_group",
              "tab_controls", "clear_selection_button")
  for (expr in parse(.find_source("R/00_globals.R"))) {
    if (is.call(expr) && identical(expr[[1]], as.name("<-")) && as.character(expr[[2]])[1] %in% panels) {
      eval(expr, envir = env)
    }
  }
  for (name in c("NS", "tagList", "singleton", "tags", "HTML", "selectInput", "conditionalPanel", "uiOutput",
                 "checkboxInput", "sliderInput", "fluidRow", "column", "div", "textOutput", "downloadButton", "h5",
                 "hr", "plotOutput", "tagAppendAttributes")) {
    assign(name, getExportedValue("shiny", name), envir = env)
  }
  env$plotlyOutput <- plotly::plotlyOutput
  env$workbook_analysis <- function(...) if (is.null(ready)) NULL else list(ready = ready)
  env$BALANCED_PT_SCALES <- c("Subject-balanced percentile" = "percentile", "Score" = "score")
  env$balanced_feature_choices <- function(ready) {
    if (is.null(ready)) return(list())
    list("Inputs of the score" = c("Endocrine Beta" = "Beta cell [input]", "T Cell CD8a⁺" = "CD8a Tcell [input]"),
         "Peri (0–20 µm)" = c("Stromal" = "Stromal [peri]"))
  }
  env$balanced_feature_default <- function(ready) if (is.null(ready)) NULL else "Beta cell [input]"
  env$phenotype_rules_button <- function(input_id, ...) shiny::tags$button(id = input_id)
  env$cell_typing_help <- function() NULL
  env$unclassified_help_ui <- function(...) NULL
  env$islet_asset <- function(path) path
  env$workbook_view_ui <- function(id, section) NULL
  env$DONOR_PALETTES <- list(Bright = NULL)
  env$SPATIAL_UMAP_COLOR_CHOICES <- list("Disease group" = "donor_status", "β-cell fraction" = "frac_beta")
  sys.source(.find_source("R/mod_trajectory_ui.R"), envir = env)
  env$trajectory_ui("traj")
}

test_that("the pseudotime column holds the registered values of each object and no engine runs", {
  registered <- .trajectory_registered_rows()
  env <- trajectory_module_env(registered)
  # The loaded objects in another order, with one object that is not on the registered axis.
  obs <- data.frame(combined_islet_id = c("6533_Islet_4", "112_Cluster_1", "112_Islet_3", "112_Cluster_2"),
                    qupath_object_id = c("u4", "u1", "u3", "u2"), stringsAsFactors = FALSE)
  pt <- env$traj_pseudotime_column(obs)
  expect_identical(as.numeric(pt), c(1, NA, 0.25, 0.25))
  expect_identical(attr(pt, "engine"), "registered ND-referenced balanced score")
  expect_identical(attr(pt, "method"), "nd_reference_balanced_percentile")
  expect_identical(attr(pt, "n_islets"), 3L)
  expect_identical(attr(pt, "n_registered"), 3L)
  expect_identical(attr(pt, "n_donors"), 2L)
  # The other registered columns follow each object, and the object off the axis has none.
  values <- attr(pt, "registered")
  expect_identical(names(values), env$TRAJ_REGISTERED_COLUMNS)
  expect_identical(env$TRAJ_REGISTERED_COLUMNS, c("score", "score_endocrine", "score_immune", "donor_weight",
                                                  "one_cell_shift", "few_endocrine_cells", "outside_nd_size_range"))
  row <- match(obs$combined_islet_id, registered$islet_id)
  for (column in env$TRAJ_REGISTERED_COLUMNS) expect_identical(values[[column]], registered[[column]][row])
  expect_identical(values$score, c(1.3, NA, -0.4, -0.4))
  expect_identical(values$few_endocrine_cells, c(FALSE, NA, FALSE, TRUE))

  # An H5AD without the combined name is matched by donor and object name.
  named <- data.frame(imageid = c("112", "6533"), base_islet_id = c("Islet_Islet_3", "Islet_4"),
                      stringsAsFactors = FALSE)
  expect_identical(as.numeric(env$traj_pseudotime_column(named)), c(0.25, 1))

  # One name stands for one object.
  obs$qupath_object_id[3] <- "another object"
  expect_error(env$traj_pseudotime_column(obs), "differs from its registered object")
})

test_that("without a registered table the pseudotime is unavailable and nothing is fitted in its place", {
  obs <- data.frame(combined_islet_id = c("112_Islet_3", "112_Cluster_2"), stringsAsFactors = FALSE)
  for (registered in list(NULL, .trajectory_registered_rows()[0, ])) {
    env <- trajectory_module_env(registered)
    pt <- env$traj_pseudotime_column(obs)
    expect_identical(as.numeric(pt), c(NA_real_, NA_real_))
    expect_identical(attr(pt, "engine"), "unavailable")
    expect_identical(attr(pt, "n_islets"), 0L)
    expect_null(attr(pt, "registered"))
  }
})

test_that("the Trajectory module and the warm-up name no live engine and no root", {
  retired <- c("compute_scanpy_pseudotime", "compute_barlow_pseudotime", "compute_paga_layout", "paga_available",
               "trajectory_root_mask", "trajectory_reference_provenance", "is_dpt_root", "TRAJ_MIN_CELLS")
  for (file in c("R/mod_trajectory_server.R", "R/mod_trajectory_ui.R", "app.R")) {
    used <- all.names(parse(.find_source(file), keep.source = FALSE))
    expect_identical(intersect(retired, used), character(0), info = file)
  }
  for (file in c("R/mod_trajectory_server.R", "R/mod_trajectory_ui.R")) {
    text <- paste(readLines(.find_source(file), warn = FALSE, encoding = "UTF-8"), collapse = "\n")
    for (word in c("DPT", "ank-normalized", "diffusion", "root_uuid", "root_policy")) {
      expect_false(grepl(word, text, fixed = TRUE), info = paste(file, word))
    }
  }
  # The process warm-up reads the registered tables.
  app <- readLines(.find_source("app.R"), warn = FALSE, encoding = "UTF-8")
  expect_true(any(grepl("!is.null(trajectory_registered()) && !is.null(paga_result())", app, fixed = TRUE)))
})

test_that("trajectory ratios offer and compute endocrine subtypes only for core", {
  env <- trajectory_input_env()
  subtypes <- env$TRAJECTORY_ENDOCRINE_CLASSES
  retained <- c("All T cells", "Exocrine", "Stromal")
  labels <- c("All endocrine cells", subtypes, retained)
  expect_identical(env$barlow_ratio_choices(labels, "core"), c(subtypes, retained))
  for (region in c("both", "peri"))
    expect_identical(env$barlow_ratio_choices(labels, region), retained)
  expect_length(env$barlow_ratio_choices(labels, "invalid"), 0)

  d <- data.frame(islet_id = c("one", "two"), n_endocrine_core = c(4, 2),
                  "n_core_Beta cell" = c(2, 1), "n_peri_Beta cell" = c(1, 0),
                  n_core_Stromal = c(1, 2), n_peri_Stromal = c(3, 1), check.names = FALSE)
  env$barlow_features <- function() d
  env$phenotype_members <- identity
  for (region in env$BARLOW_RATIO_REGIONS)
    expect_null(env$barlow_ratio_values("All endocrine cells", region))
  for (region in c("peri", "both"))
    expect_null(env$barlow_ratio_values("Beta cell", region))
  expect_equal(env$barlow_ratio_values("Beta cell", "core")$value, rep(log1p(0.5), 2))
  expect_equal(env$barlow_ratio_values("Stromal", "peri")$value, log1p(c(3/4, 1/2)))
  expect_equal(env$barlow_ratio_values("Stromal", "both")$value, log1p(c(1, 3/2)))
})

test_that("destiny graph inputs follow the current typing format", {
  env <- trajectory_input_env()
  qc <- c(names(env$UNCLASSIFIED_RAW_TO_KEY), "Unresolved identity", "Conflict B/T", "Conflict_Endocrine/Exocrine")
  expect_setequal(names(env$UNCLASSIFIED_RAW_TO_KEY),
                  c("Tissue", "Unclassified", "Doublet suspected", "Hematopoietic CD45+",
                    "Hematopoietic CD45-", "T cell"))
  columns <- c("core_area_um2", "core_complete", "n_endocrine_core", "n_core_Beta cell", "core_Beta cell", "peri_Beta cell",
               "core_CHGA+ hormone-negative", "peri_CHGA+ hormone-negative",
               "core_Exocrine", "peri_Exocrine", "core_Acinar cell", "peri_Acinar cell",
               "core_Ductal cell", "peri_Ductal cell", "core_Stromal", "peri_Stromal",
               paste0("core_", env$PHENOTYPE_RETIRED), paste0("peri_", env$PHENOTYPE_RETIRED),
               paste0("core_", qc), paste0("peri_", qc))
  expect_identical(env$barlow_trajectory_features(columns),
                   c("core_Beta cell", "core_CHGA+ hormone-negative", "peri_Exocrine", "peri_Acinar cell",
                     "peri_Ductal cell", "core_Stromal", "peri_Stromal"))
  expect_false(any(env$trajectory_feature_allowed("core", qc)))
  expect_false(any(env$trajectory_feature_allowed("peri", qc)))
  expect_identical(env$trajectory_feature_allowed(c("core", "peri"), "Alpha cell"), c(TRUE, FALSE))
  expect_identical(env$trajectory_feature_allowed(c("core", "peri"), "Exocrine"), c(FALSE, TRUE))
})

test_that("destiny sums the older macrophage labels by Gal3 before the log", {
  env <- trajectory_input_env()
  legacy <- c("CD68+CD163+Macrophage_LGALS3+CD4+", "CD68+CD163-Macrophage_LGALS3+CD4-",
              "CD68-CD163+Macrophage_LGALS3-CD4+", "CD68+CD163+Macrophage_LGALS3-CD4-")
  d <- data.frame(n_endocrine_core = c(10, 0, 4), check.names = FALSE)
  counts <- list(c(1, 0, 2), c(3, 1, 0), c(0, 5, 1), c(2, 2, 2))
  for (region in c("core", "peri")) {
    d[[paste0("n_", region, "_Beta cell")]] <- c(9, 0, 3)
    d[[paste0(region, "_Beta cell")]] <- log1p(c(9, 0, 3) / pmax(d$n_endocrine_core, 1))
    for (i in seq_along(legacy)) {
      d[[paste0("n_", region, "_", legacy[i])]] <- counts[[i]]
      d[[paste0(region, "_", legacy[i])]] <- log1p(counts[[i]] / pmax(d$n_endocrine_core, 1))
    }
  }
  expect_error(env$barlow_trajectory_inputs(d), "Missing phenotype-specific")
  m <- env$barlow_phenotype_inputs(d)
  expect_identical(colnames(m), c("core_Beta cell", "combined_Macrophage_LGALS3+", "combined_Macrophage_LGALS3-"))
  expect_equal(m[, "combined_Macrophage_LGALS3+"], log1p(2*c(4, 1, 2) / c(10, 1, 4)), tolerance = 1e-15)
  expect_equal(m[, "combined_Macrophage_LGALS3-"], log1p(2*c(2, 7, 3) / c(10, 1, 4)), tolerance = 1e-15)
  expect_identical(unname(m[, "core_Beta cell"]), d[["core_Beta cell"]])
  expect_error(env$barlow_trajectory_inputs(d[, !grepl("^n_peri_", names(d))]), "needs their counts")
})

test_that("the inputs line names the nine inputs of the score in their two halves with public labels", {
  env <- trajectory_module_env()
  input <- function(source_class, half, direction) {
    list(source_class = source_class, column = "z", half = half, direction = direction, reference_mean = 0)
  }
  inputs <- list(input("Beta cell", "endocrine", -1L), input("Alpha cell", "endocrine", 1L),
                 input("Delta cell", "endocrine", 1L), input("CHGA+ hormone-negative", "endocrine", 1L),
                 input("CD8a Tcell", "immune", 1L), input("CD4 Tcell", "immune", 1L), input("B cell", "immune", 1L),
                 input("Macrophage_LGALS3+", "immune", 1L), input("Macrophage_LGALS3-", "immune", 1L))
  expected <- paste0(
    "Score inputs: endocrine half (intra, share of the typed intra endocrine cells): Endocrine Beta (lower = higher pseudotime); ",
    "Endocrine Alpha, Endocrine Delta, Endocrine CHGA⁺ hormone-negative (higher = higher pseudotime) | ",
    "immune half (intra + peri (0–20 µm), fraction of all cells): T Cell CD8a⁺, T Cell CD4⁺, B Cell, ",
    "Macrophage Gal3⁺, Macrophage Gal3⁻ (higher = higher pseudotime)")
  expect_identical(env$trajectory_inputs_text(inputs), expected)
  # The same record read as a table.
  table <- do.call(rbind, lapply(inputs, as.data.frame, stringsAsFactors = FALSE))
  expect_identical(env$trajectory_inputs_text(table), expected)
  # An input without a registered direction is named without one.
  expect_identical(env$trajectory_inputs_text(list(list(source_class = "Beta cell", half = "endocrine"))),
                   "Score inputs: endocrine half (intra, share of the typed intra endocrine cells): Endocrine Beta")
  for (absent in list(NULL, list(), list(list(column = "z"))))
    expect_identical(env$trajectory_inputs_text(absent), "Score inputs: not registered for this data root")
})

test_that("trajectory identities preserve complete subject and islet names", {
  keys <- trajectory_link_key(c("0078", "112", "78", "6356"),
    c("Islet_1234", "Islet_1", "Islet_Islet_1", "Islet_1"))
  expect_identical(keys, c("78|Islet_1234", "112|Islet_1", "78|Islet_1", "6356|Islet_1"))
  expect_identical(trajectory_link_key(c(NA, "../78", "78"),
                                      c("Islet_1", "Islet_1", "Islet_1/../2")),
                   rep(NA_character_, 3))
})

test_that("linked point keys survive ggplotly grouping and row reordering", {
  skip_if_not_installed("plotly")
  skip_if_not_installed("ggplot2")
  df <- data.frame(donor = c("78", "112", "78", "112"),
                   islet = c("Islet_1234", "Islet_1", "Islet_1", "Islet_1234"),
                   x = c(3, 1, 4, 2), y = c(11, 12, 13, 14))
  df$key <- trajectory_link_key(df$donor, df$islet)
  build <- function(rows) {
    g <- ggplot2::ggplot(rows, ggplot2::aes(x, y, color = donor, key = key)) +
      ggplot2::geom_point() + ggplot2::geom_hline(yintercept = 12)
    trajectory_link_plot(plotly::ggplotly(g), function(x) paste0("traj-", x))
  }
  for (rows in list(df, df[c(4, 1, 2, 3), ])) {
    p <- build(rows)
    points <- Filter(function(t) identical(t$meta$trajectory_role, "islet"), p$x$data)
    actual <- do.call(rbind, lapply(points, function(t) data.frame(key = t$key, x = t$x, y = t$y)))
    expect_setequal(actual$key, df$key)
    expect_equal(as.numeric(actual$x), df$x[match(actual$key, df$key)])
    expect_equal(as.numeric(actual$y), df$y[match(actual$key, df$key)])
    expect_length(p$preRenderHook(p)$x$shinyEvents, 0)
    expect_length(p$x$shinyEvents, 0)
    expect_false(p$x$layout$xaxis$autorange)
    expect_false(p$x$layout$yaxis$autorange)
  }
})

test_that("trajectory extent keeps jitter and panel limits synchronized", {
  ext <- traj_pt_extent(c(0, 10), jitter_frac = 0.02)
  expect_equal(ext$dom, c(0, 10))
  expect_equal(ext$jitter, 0.2)
  expect_equal(ext$lim, c(-0.2, 10.2))

  fallback <- traj_pt_extent(c(NA_real_, NA_real_))
  expect_equal(fallback$dom, c(0, 1))
})

test_that("the scale switch shows the registered percentile or the registered score and ranks nothing", {
  df <- data.frame(percentile = c(0.5, 0.2, 0.2, 0.9), score = c(0.1, -1.4, -1.4, 2.6))
  expect_identical(apply_pt_scale(df, "percentile")$pt, df$percentile)
  expect_identical(apply_pt_scale(df, "score")$pt, df$score)
  for (scale in c("percentile", "score")) {
    shown <- apply_pt_scale(df, scale)
    # Both registered columns are carried unchanged, and tied objects stay tied.
    expect_identical(shown[c("percentile", "score")], df)
    expect_identical(shown$pt[2], shown$pt[3])
    # A subset keeps the values of its objects. A rank over the rows shown would move them.
    expect_identical(apply_pt_scale(df[c(4, 2), ], scale)$pt, shown$pt[c(4, 2)])
  }
  # Any other value shows the percentile, the names of the retired scales included.
  for (scale in list("rank", "raw", NULL, NA_character_, c("score", "percentile"))) {
    expect_identical(apply_pt_scale(df, scale)$pt, df$percentile)
  }
  # A table without the registered column has no x value.
  expect_identical(apply_pt_scale(df["percentile"], "score")$pt, rep(NA_real_, 4))
  expect_identical(apply_pt_scale(df["score"], "percentile")$pt, rep(NA_real_, 4))
  expect_false(any(c("rank", "order", "sort", "ecdf", "quantile") %in% all.names(body(apply_pt_scale))))

  expect_identical(traj_pt_axis_title("percentile"), "Pseudotime (subject-balanced percentile)")
  expect_identical(traj_pt_axis_title("score"), "Score (0 = ND mean)")
  expect_identical(traj_pt_word("percentile"), "Pseudotime")
  expect_identical(traj_pt_word("score"), "Score")
  expect_identical(traj_pt_scale_line("percentile"), "Scale shown: pseudotime (subject-balanced percentile of the score)")
  expect_identical(traj_pt_scale_line("score"), "Scale shown: score (0 = ND mean)")
})


test_that("marker selection uses the named AnnData axis when var has no metadata columns", {
  empty_metadata <- data.frame(row.names = 1:3)
  adata <- list(var = empty_metadata, var_names = c("HLADR", "PDPN", "INS"))
  expect_identical(trajectory_marker_names(adata), c("HLADR", "PDPN", "INS"))
  expect_identical(match("PDPN", trajectory_marker_names(adata)), 2L)
})

test_that("the object CSV carries the registered values on either scale and no root column", {
  data <- data.frame(case_id = c("0112", "6450", "6450"), islet_key = c("Islet_1", "Islet_1", "Cluster_1"),
                     combined_islet_id = c("112_Islet_1", "6450_Islet_1", "6450_Cluster_1"),
                     object_uuid = c("a", "b", "c"), donor_status = c("ND", "Aab+", "Aab+"),
                     percentile = c(1 / 6, 2 / 3, 2 / 3), score = c(-0.8, 0.21, 0.21),
                     score_endocrine = c(-1, 0.5, 0.1), score_immune = c(-0.6, -0.08, 0.32),
                     donor_weight = c(0.05, 0.025, 0.025), one_cell_shift = c(0, 0.12, 0.4),
                     few_endocrine_cells = c(FALSE, FALSE, TRUE), outside_nd_size_range = c(FALSE, TRUE, FALSE),
                     umap_1 = c(1, NA, 3), umap_2 = c(2, NA, 4), feature_name = "Beta cell [input]",
                     value = c(50, 25, 100), numerator = c(4, 1, 1), denominator = c(8, 4, 1),
                     cells_core = c(20L, 9L, 1L), total_cells = c(30L, 12L, 3L), islet_diam_um = c(80, 40, 12),
                     link_key = c("112|Islet_1", "6450|Islet_1", "6450|Cluster_1"), stringsAsFactors = FALSE)
  metadata <- data.frame(case_id = c(6450L, 112L), donor_status = c("Aab+", "ND"), gender = c("Female", "Male"),
                         age = c(22, 3.72), stringsAsFactors = FALSE)
  for (scale in c("percentile", "score")) {
    current <- apply_pt_scale(data, scale)[c(3, 1), , drop = FALSE]
    out <- trajectory_export_names(trajectory_umap_export(current, metadata))
    expect_identical(out$combined_islet_id, current$combined_islet_id)
    expect_identical(out$object_uuid, c("c", "a"))
    # pseudotime is the registered percentile and score the registered score, whatever scale is shown.
    expect_identical(out$pseudotime, c(2 / 3, 1 / 6))
    for (column in TRAJ_REGISTERED_COLUMNS) expect_identical(out[[column]], current[[column]])
    expect_identical(out$feature_value, c(100, 50))
    expect_identical(out$feature_numerator, c(1, 4))
    expect_identical(out$feature_denominator, c(1, 8))
    expect_identical(out$total_cells_core, c(1L, 20L))
    expect_identical(out$donor_status, c("Aab+", "ND"))
    expect_identical(out$age, c(22, 3.72))
    expect_identical(out$sex, c("Female", "Male"))
    expect_false(any(c("pt", "percentile", "pt_rank", "pt_raw", "pseudotime_raw", "value", "numerator",
                       "denominator", "cells_core", "gender", "link_key") %in% names(out)))
    expect_false(any(grepl("root", names(out), fixed = TRUE)))
  }
  expect_null(trajectory_umap_export(data[0, ], metadata))
  expect_null(trajectory_umap_export(NULL, metadata))
  expect_null(trajectory_export_names(NULL))
})

test_that("the composition UMAP download keeps the registered rows and joins the selected measure by object", {
  objects <- data.frame(object_uuid = c("a", "b"), case_id = c("112", "6450"), object_key = c("Islet_1", "Cluster_1"),
                        object_class = c("Islet", "EndocrineCluster"), donor_status = c("ND", "Aab+"),
                        pseudotime_rank = c(0.1, 0.9), pseudotime_raw = c(-1.2, 1.6), score_endocrine = c(-1, 2),
                        score_immune = c(-1.4, 1.2), donor_weight = c(0.05, 0.025), one_cell_shift = c(0.01, 0.3),
                        few_endocrine_cells = c(FALSE, TRUE), outside_nd_size_range = c(FALSE, FALSE),
                        umap1 = c(1, 2), umap2 = c(3, 4), leiden_cluster = c("0", "3"), area_um2 = c(5000, 90),
                        frac_alpha = c(0.2, 0), frac_beta = c(0.7, 1), frac_delta = c(0.1, 0), frac_chga = c(0, 0),
                        total_cells_core = c(40L, 1L), total_cells_peri = c(60L, 9L),
                        link_key = c("112|Islet_1", "6450|Cluster_1"), workbook_hover = c("h1", "h2"),
                        stringsAsFactors = FALSE)
  scatter <- data.frame(combined_islet_id = c("6450_Cluster_1", "9999_Islet_9"), case_id = c("6450", "9999"),
                        pseudotime = c(0.5, 0.5), feature_name = "Beta cell [input]", feature_value = c(100, 1),
                        feature_numerator = c(1, 1), feature_denominator = c(1, 100), stringsAsFactors = FALSE)
  metadata <- data.frame(case_id = c("6450", "112"), gender = c("Female", "Male"), stringsAsFactors = FALSE)
  out <- trajectory_export_names(trajectory_registered_umap_export(objects, scatter, metadata))
  expect_identical(nrow(out), 2L)
  expect_identical(out$combined_islet_id, c("112_Islet_1", "6450_Cluster_1"))
  expect_identical(out$islet_key, objects$object_key)
  # The registered values under the names of the download. The scatter's copy does not replace them.
  expect_identical(out$pseudotime, objects$pseudotime_rank)
  expect_identical(out$score, objects$pseudotime_raw)
  expect_identical(out$umap_1, objects$umap1)
  expect_identical(out$umap_2, objects$umap2)
  for (column in c("object_uuid", "score_endocrine", "score_immune", "donor_weight", "one_cell_shift",
                   "few_endocrine_cells", "outside_nd_size_range", "leiden_cluster", "area_um2", "frac_beta",
                   "total_cells_core", "total_cells_peri")) {
    expect_identical(out[[column]], objects[[column]])
  }
  expect_identical(out$sex, c("Male", "Female"))
  # The selected measure follows its object. An object the scatter does not hold stays blank.
  expect_identical(out$feature_value, c(NA, 100))
  expect_identical(out$feature_numerator, c(NA, 1))
  expect_identical(out$feature_denominator, c(NA, 1))
  expect_identical(out$feature_name, c(NA, "Beta cell [input]"))
  expect_false(any(c("pseudotime_rank", "pseudotime_raw", "umap1", "umap2", "link_key", "workbook_hover",
                     "gender") %in% names(out)))
  expect_false(any(grepl("root", names(out), fixed = TRUE)))
  # Without a selected measure or a donor table the registered rows are exported as they are.
  alone <- trajectory_registered_umap_export(objects)
  expect_identical(alone$score, objects$pseudotime_raw)
  expect_false(any(c("feature_value", "gender", "sex") %in% names(alone)))
  expect_null(trajectory_registered_umap_export(objects[0, ], scatter, metadata))
  expect_null(trajectory_registered_umap_export(NULL))
})

test_that("the column definitions of a download are the registered ones under the download's column names", {
  ready <- list(column_definitions = list(
    pseudotime_rank = "Subject-balanced percentile of the score among the fitted objects, 0-1.",
    pseudotime_raw = "The score: mean of the two half-scores; 0 is the ND mean.",
    score_endocrine = "Endocrine-composition half of the score.", donor_weight = "The object's share of the axis.",
    one_cell_shift = "", paga = "Positions of the display graph."))
  expect_identical(trajectory_column_definitions(ready), c(
    "pseudotime: Subject-balanced percentile of the score among the fitted objects, 0-1.",
    "score: The score: mean of the two half-scores; 0 is the ND mean.",
    "score_endocrine: Endocrine-composition half of the score.",
    "donor_weight: The object's share of the axis."))
  # Every object column of a download has a registered source.
  expect_identical(names(TRAJ_COLUMN_SOURCES), c("pseudotime", TRAJ_REGISTERED_COLUMNS))
  for (absent in list(NULL, list(), list(column_definitions = list())))
    expect_identical(trajectory_column_definitions(absent), character(0))
})

test_that("PAGA colour choices draw one registered layout, keep its values and name no root", {
  env <- trajectory_module_env()
  expect_identical(env$PAGA_COLOR_CHOICES,
                   c("Pseudotime" = "pseudotime", "Score" = "score", "Endocrine half-score" = "score_endocrine",
                     "Immune half-score" = "score_immune", "Subject Status" = "donor_status",
                     "Leiden Cluster" = "leiden", "Subject" = "case_id", "Selected Feature" = "feature"))
  d <- data.frame(islet_id = c("0078_Islet_1", "112_Cluster_2", "6356_Islet_3"),
                  case_id = c("0078", "112", "6356"), donor_status = c("ND", "Aab+", "T1D"),
                  leiden = c("0", "1", "0"), fa_1 = c(1.125, -3.625, 7.75), fa_2 = c(-2.25, 0.5, 4.875),
                  base_fa_1 = c(1.25, -3.625, 7.75), base_fa_2 = c(-2.5, 0.5, 4.875),
                  pseudotime = c(0, 0.25, 1), score = c(-1.5, -0.25, 2.125), score_endocrine = c(-2, 0.5, 3),
                  score_immune = c(-1, -1, 1.25), donor_weight = c(0.05, 0.025, 0.05),
                  one_cell_shift = c(0, 0.3125, 0.0625), few_endocrine_cells = c(FALSE, TRUE, FALSE),
                  outside_nd_size_range = c(FALSE, FALSE, TRUE), stringsAsFactors = FALSE)
  original <- d
  features <- data.frame(combined_islet_id = d$islet_id[c(3, 1)], value = c(9, 2),
                         feature_name = "Endocrine Beta (%, intra)", stringsAsFactors = FALSE)
  for (by in unname(env$PAGA_COLOR_CHOICES)) {
    actual <- env$paga_display_data(d, by, features)
    expect_identical(actual$data[, names(d)], original)
    expect_identical(actual$data$.key, c("78|Islet_1", "112|Cluster_2", "6356|Islet_3"))
    expect_identical(actual$colour_by, by)
    if (by == "feature") {
      expect_equal(actual$data$.colour, c(2, NA, 9))
      expect_identical(actual$title, "Endocrine Beta (%, intra)")
      expect_match(actual$data$.hover[2], "<br>Endocrine Beta (%, intra): Unavailable", fixed = TRUE)
      expect_match(actual$data$.hover[3], "<br>Endocrine Beta (%, intra): 9", fixed = TRUE)
    } else {
      expect_identical(actual$data$.colour, original[[by]])
      expect_identical(actual$title, names(env$PAGA_COLOR_CHOICES)[env$PAGA_COLOR_CHOICES == by])
    }
    # Hover gives the registered values and the object's flags, and names no root.
    hover <- actual$data$.hover
    expect_match(hover[2], fixed = TRUE, paste0(
      "Object: 112_Cluster_2<br>Subject: 112 (Aab+)<br>Pseudotime: 0.25<br>Score: -0.25",
      "<br>Endocrine half-score: 0.5<br>Immune half-score: -1<br>Leiden: 1"))
    expect_match(hover[2], "<br>flags TRUE FALSE 0.3125", fixed = TRUE)
    expect_match(hover[3], "<br>flags FALSE TRUE 0.0625", fixed = TRUE)
    expect_false(any(grepl("root|DPT", hover, ignore.case = TRUE)))
  }
  expect_identical(d, original)
})

test_that("missing PAGA features stay explicit instead of silently changing coloring", {
  d <- data.frame(islet_id = "112_Islet_1", case_id = "112", donor_status = "ND", leiden = "0",
                  fa_1 = 1, fa_2 = 2, pseudotime = 0.5)
  missing <- paga_display_data(d, "feature")
  expect_true(all(is.na(missing$data$.colour)))
  expect_identical(missing$colour_by, "feature")
  expect_identical(missing$data[, names(d)], d)
  invalid <- paga_display_data(d, "unrecognized")
  expect_identical(invalid$colour_by, "pseudotime")
  expect_identical(invalid$data$.colour, d$pseudotime)
  # A colouring whose column the layout does not hold shows the pseudotime.
  for (absent in c("score", "score_endocrine", "score_immune")) {
    expect_identical(paga_display_data(d, absent)$colour_by, "pseudotime")
  }
})

test_that("PAGA clinical overlays preserve the fit and distinguish censored or missing values", {
  d <- data.frame(islet_id = paste0(1:4, "_Islet_1"), case_id = as.character(1:4),
                  donor_status = c("ND","Aab+","T1D","T1D"), leiden = "1",
                  pseudotime = c(0,.3,.7,1), fa_1 = 1:4, fa_2 = 4:1,
                  C_peptide_ng_mL = c(.02, 2, 4, NA_real_),
                  C_peptide_censored = c(TRUE, FALSE, FALSE, FALSE),
                  AAb_GADA = c(FALSE,TRUE,NA,TRUE))
  result <- paga_display_data(d, "C_peptide_ng_mL", clinical_fields = TRAJ_DONOR_FIELDS)
  expect_identical(result$data[names(d)], d)
  expect_equal(result$data$.colour, c(NA_real_, 2, 4, NA_real_))
  expect_match(result$data$.hover[1], "&lt;0.02", fixed = TRUE)
  expect_identical(paga_display_data(d, "AAb_GADA", clinical_fields = TRAJ_DONOR_FIELDS)$data$.colour,
                   c("Negative","Positive","Unavailable","Positive"))
})

test_that("the PAGA download holds the drawn and the registered positions, the registered values and no root column", {
  expect_identical(PAGA_EXPORT_COLUMNS,
                   c("islet_id", "object_uuid", "case_id", "donor_status", "total_cells_core", "leiden", "fa_1", "fa_2",
                     "base_fa_1", "base_fa_2", "pseudotime", "score", "score_endocrine", "score_immune", "donor_weight",
                     "one_cell_shift", "few_endocrine_cells", "outside_nd_size_range"))
  d <- data.frame(islet_id = c("112_Islet_1", "6533_Cluster_1"), object_uuid = c("a", "b"), case_id = c("112", "6533"),
                  donor_status = c("ND", "T1D"), total_cells_core = c(12L, 1L), leiden = c("1", "2"),
                  fa_1 = c(-1.01, 1), fa_2 = c(2, 0.02), base_fa_1 = c(-1, 1), base_fa_2 = c(2, 0),
                  pseudotime = c(0.1, 0.9), score = c(-1, 2), score_endocrine = c(-1.5, 3), score_immune = c(-0.5, 1),
                  donor_weight = c(0.05, 0.05), one_cell_shift = c(0, 0.4), few_endocrine_cells = c(FALSE, TRUE),
                  outside_nd_size_range = c(FALSE, TRUE), gender = c("Male", "Female"), age = c(3.72, 14),
                  C_peptide_ng_mL = c(4, 0.02), C_peptide_censored = c(FALSE, TRUE), stringsAsFactors = FALSE)
  # Columns of the drawing and of the retired engine never reach a download.
  extra <- cbind(d, is_dpt_root = c(TRUE, FALSE), display_fa_1 = c(9, 9), display_fa_2 = c(9, 9),
                 .key = c("112|Islet_1", "6533|Cluster_1"), .colour = c(0.1, 0.9), .hover = c("one", "two"),
                 stringsAsFactors = FALSE)
  out <- paga_export(extra)
  expect_identical(names(out), c(PAGA_EXPORT_COLUMNS, "age", "gender", "C_peptide_ng_mL", "C_peptide_censored"))
  for (column in names(out)) expect_identical(out[[column]], d[[column]])
  # The drawn positions and the registered ones are separate columns.
  expect_false(identical(out$fa_1, out$base_fa_1))
  expect_identical(out$base_fa_1, c(-1, 1))
  shown <- trajectory_export_names(out)
  expect_identical(shown$sex, d$gender)
  expect_false("gender" %in% names(shown))
  expect_false(any(grepl("root|display_fa|^[.]", names(shown))))
  # Without a layout the download has no rows.
  expect_identical(nrow(paga_export(NULL)), 0L)
  expect_identical(nrow(trajectory_export_names(paga_export(NULL))), 0L)
})

test_that("the Trajectory page offers the registered measures and scales and describes a score without a root", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("plotly")
  page <- trajectory_page()
  html <- gsub(">\\s+<", "><", as.character(page))
  select <- function(id) {
    regmatches(html, regexpr(sprintf("(?s)<select[^>]*\\bid=\"traj-%s\"[^>]*>.*?</select>", id), html, perl = TRUE))
  }
  expect_match(select("traj_y_mode"), fixed = TRUE, paste0(
    "<option value=\"fraction\" selected>Cell-type fraction (%)</option>",
    "<option value=\"ratio\">Cell-type ratio (log1p per intra endocrine cell)</option>",
    "<option value=\"marker\">Marker expression</option>"))
  expect_match(select("traj_fraction_feature"), fixed = TRUE,
               "<option value=\"Beta cell [input]\" selected>Endocrine Beta</option>")
  expect_match(select("traj_fraction_feature"), fixed = TRUE,
               "<optgroup label=\"Peri (0–20 µm)\"><option value=\"Stromal [peri]\">Stromal</option></optgroup>")
  expect_match(select("pt_scale"), fixed = TRUE, paste0(
    "<option value=\"percentile\" selected>Subject-balanced percentile</option>",
    "<option value=\"score\">Score</option>"))
  expect_match(select("paga_color_by"), fixed = TRUE, paste0(
    "<option value=\"pseudotime\" selected>Pseudotime</option><option value=\"score\">Score</option>",
    "<option value=\"score_endocrine\">Endocrine half-score</option>",
    "<option value=\"score_immune\">Immune half-score</option><option value=\"donor_status\">Subject Status</option>",
    "<option value=\"leiden\">Leiden Cluster</option><option value=\"case_id\">Subject</option>",
    "<option value=\"feature\">Selected Feature</option>"))
  expect_match(select("paga_color_right"), "<option value=\"donor_status\" selected>Subject Status</option>",
               fixed = TRUE)
  # Owner, 2026-12-09: the 95% bands are on and points are 3.7 by default; the PAGA panels offer no clinical field.
  expect_match(html, "<input id=\"traj-traj_trend_ci\" type=\"checkbox\"[^>]*checked=\"checked\"")
  expect_match(html, "id=\"traj-traj_point_size_slider\"[^>]*data-from=\"3.7\"")
  expect_false(grepl("clinical", select("paga_color_by"), ignore.case = TRUE))
  for (id in c("traj_status", "traj_scatter", "traj_heatmap", "traj_feature_stats", "dl_feature_tests_csv",
               "traj_feature_selector", "traj_umap_donor", "traj_umap_feature", "workbook_umap_left",
               "workbook_umap_right", "dl_umap_csv", "traj_multi_heatmap", "dl_multi_heatmap_csv", "paga_show_layout",
               "paga_layout", "paga_layout_right", "dl_paga_csv", "clear_link_selection")) {
    expect_match(html, sprintf("id=\"traj-%s\"", id), fixed = TRUE)
  }

  # The condition under which each control is shown. The statistics line and the feature tests download are
  # shown in every Y-axis mode.
  shown_if <- function(id) {
    parents <- htmltools::tagQuery(page)$find(paste0("#traj-", id))$parents()$selectedTags()
    unlist(lapply(parents, function(tag) tag$attribs[["data-display-if"]]), use.names = FALSE)
  }
  expect_identical(shown_if("traj_fraction_feature"), "input.traj_y_mode == 'fraction'")
  expect_identical(shown_if("traj_ratio_region"), "input.traj_y_mode == 'ratio'")
  expect_identical(shown_if("dl_paga_csv"), "input.paga_show_layout")
  for (id in c("traj_y_mode", "traj_feature_selector", "pt_scale", "traj_feature_stats", "dl_feature_tests_csv",
               "paga_show_layout")) {
    expect_null(shown_if(id), info = id)
  }

  text <- gsub("&#39;", "'", gsub("\\s+", " ", gsub("<[^>]+>", " ", html)), fixed = TRUE)
  expect_match(text, fixed = TRUE, paste0(
    "Endocrine half, intra: Endocrine Beta share (lower = higher pseudotime) and Endocrine Alpha, Endocrine Delta and ",
    "Endocrine CHGA⁺ hormone-negative shares (higher = higher pseudotime) of the typed intra endocrine cells. Immune half, ",
    "intra + peri (0–20 µm): T Cell CD8a⁺, T Cell CD4⁺, B Cell, Macrophage Gal3⁺ and Macrophage Gal3⁻ as ",
    "fractions of all cells (higher = higher pseudotime)."))
  expect_match(text, "Every subject is 1/20 of the axis, whatever its number of objects.", fixed = TRUE)
  expect_match(text, "The score is a cross-sectional ordering.", fixed = TRUE)
  expect_match(text, "and chronology is unknown. Endocrine Beta share is half of the score", fixed = TRUE)
  expect_match(text, "It does not order the objects and is not evidence for the score.", fixed = TRUE)
  # The one mention of a root says that there is none.
  expect_match(text, "There is no root object.", fixed = TRUE)
  expect_identical(lengths(regmatches(text, gregexpr("\\broot\\b", text, ignore.case = TRUE))), 1L)
  expect_false(grepl("DPT|rank-normalized|diffusion|cosine|\\bstar\\b|endpoint", text, ignore.case = TRUE))

  # Without a registered analysis the page keeps its controls and states no donor count.
  bare <- gsub(">\\s+<", "><", as.character(trajectory_page(NULL)))
  expect_match(gsub("\\s+", " ", gsub("<[^>]+>", " ", bare)), "Every subject has the same share of the axis,",
               fixed = TRUE)
  for (id in c("traj_y_mode", "traj_fraction_feature", "pt_scale", "traj_feature_stats", "dl_feature_tests_csv",
               "traj_umap_feature_title")) {
    expect_match(bare, sprintf("id=\"traj-%s\"", id), fixed = TRUE)
  }
  expect_false(grepl("id=\"traj-workbook_umap_left\"", bare, fixed = TRUE))
})

test_that("terminal review panel and exclusion labels never enter trajectory features", {
  env <- trajectory_input_env()
  for (region in c("core", "peri"))
    expect_identical(env$trajectory_feature_allowed(region, c("Panel undetected", "Panel undected", "Conflicting markers - excluded")), rep(FALSE, 3))
})

test_that("a trajectory requires a typed intra beta cell inside a measured object", {
  env <- new.env(parent = globalenv())
  sys.source(.find_source("R/barlow_pseudotime.R"), env)
  d <- data.frame(core_complete = c(TRUE, TRUE, TRUE, FALSE, TRUE, TRUE),
    n_endocrine_core = 2, total_cells_peri = c(1, 1, 1, 1, 0, 1), check.names = FALSE)
  d[["n_core_Beta cell"]] <- c(1, 0, NA, 2, 1, 2)
  d[["n_peri_Beta cell"]] <- 5
  d[["core_Beta cell"]] <- log1p(c(1, 1, 1, 2, 1, 2) / 2)
  expect_identical(env$barlow_region_eligible(d), c(TRUE, FALSE, FALSE, FALSE, FALSE, TRUE))
  d[["n_core_Beta cell"]] <- NULL
  d[["core_Beta cell"]][2:3] <- c(0, NA)
  expect_identical(env$barlow_region_eligible(d), c(TRUE, FALSE, FALSE, FALSE, FALSE, TRUE))
  d[["core_Beta cell"]] <- NULL
  expect_false(any(env$barlow_region_eligible(d)))
})
