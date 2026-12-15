test_that("drilldown shows classified phenotypes and retains independent marker measurements", {
  skip_if_not_installed("ggplot2")
  env <- new.env(parent = globalenv())
  defs <- c("PHENOTYPE_RETIRED", "phenotype_keep", "phenotype_retired", "phenotype_is_kept",
            "phenotype_is_conflict", "phenotype_is_unclassified", "UNCLASSIFIED_KEYS", "UNCLASSIFIED_PARENT",
            "UNCLASSIFIED_RAW_TO_KEY", "unclassified_collapse",
            "MACROPHAGE_LABEL_PATTERN", "MACROPHAGE_KEY_PATTERN", "is_macrophage_label", "macrophage_profile")
  for (expr in parse(.find_source("R/00_globals.R"))) {
    if (is.call(expr) && identical(expr[[1]], as.name("<-")) && is.symbol(expr[[2]]) &&
        as.character(expr[[2]]) %in% defs) eval(expr, env)
  }
  for (expr in parse(.find_source("R/drilldown_helpers.R"))) {
    if (is.call(expr) && identical(expr[[1]], as.name("<-")) && is.symbol(expr[[2]]) &&
        as.character(expr[[2]]) %in% c("phenotype_palette_for", "render_islet_drilldown_plot",
                                       "render_drilldown_summary")) eval(expr, env)
  }
  env$build_segmentation_base_plot <- function(...) ggplot2::ggplot()
  env$theme_islet <- ggplot2::theme_minimal
  env$ISLET_FONT_SIZES <- list(legend_text = 14, legend_title = 14)
  env$PIXEL_SIZE_UM <- 0.5
  env$phenotype_text <- identity
  env$PHENOTYPE_COLORS <- c("Beta cell" = "red", "CD4 Tcell" = "blue", "Tissue" = "gray")
  cells <- data.frame(phenotype = c("Beta cell", "Conflict B/T", "T cell", "CD4 Tcell", "Tissue",
                                   "Unresolved identity", "Unclassified", "Panel undetected", "Endocrine", "Immune"),
                      X_centroid = 1:10, Y_centroid = 6:15, INS = 11:20,
                      cell_region = c("core", "core", rep("peri", 8)))
  original <- cells
  info <- list(islet_key = "Islet_1")
  categorical <- env$render_islet_drilldown_plot(info, cells)
  expect_identical(categorical$layers[[1]]$data$phenotype, c("Beta cell", "CD4 Tcell"))
  expect_equal(categorical$layers[[1]]$data$x_px, c(2, 8))
  summary <- env$render_drilldown_summary(cells)
  expect_setequal(levels(summary$data$phenotype), c("Beta cell", "CD4 Tcell"))
  expect_equal(sum(summary$data$count), 2)
  continuous <- env$render_islet_drilldown_plot(info, cells, color_by = "INS")
  expect_equal(continuous$layers[[1]]$data$marker_val, c(11, 13:20))
  core <- env$render_islet_drilldown_plot(info, cells, show_peri = FALSE)
  expect_identical(core$layers[[1]]$data$phenotype, "Beta cell")
  expect_identical(cells, original)
})

test_that("empty measurements and unavailable drill-downs have distinct displays", {
  skip_if_not_installed("shiny")
  env <- new.env(parent = asNamespace("shiny"))
  env$CELLS_DIR <- withr::local_tempdir()
  env$data_path <- function(...) file.path(env$CELLS_DIR, ...)
  env$drilldown_cache <- new.env()
  env$islet_safe_path_segment <- islet_safe_path_segment
  env$islet_log_event <- function(...) NULL
  env$card_help <- env$card_title_help <- env$unclassified_help_ui <- function(...) NULL
  env$phenotype_aggregate_members <- function(aggregate, labels) {
    stopifnot(identical(aggregate, "All endocrine cells"))
    intersect(labels, "Beta cell")
  }
  helpers <- c("load_islet_cells", "drilldown_available", "drilldown_region_counts", "render_islet_drilldown_plot")
  for (expr in parse(.find_source("R/drilldown_helpers.R"))) {
    if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
        as.character(expr[[2]])[1] %in% helpers) eval(expr, env)
  }
  sys.source(.find_source("R/segmentation_helpers.R"), envir = env)
  header <- "X_centroid,Y_centroid,phenotype,cell_region"
  writeLines(header, file.path(env$CELLS_DIR, "1_Cluster_1.csv"))
  writeLines("invalid_header", file.path(env$CELLS_DIR, "1_Cluster_3.csv"))
  empty <- env$load_islet_cells("1", "Cluster_1")
  expect_s3_class(empty, "data.frame")
  expect_equal(nrow(empty), 0L)
  info <- list(case_id = "1", islet_key = "Cluster_1", centroid_x = 1, centroid_y = 1)
  env$PIXEL_SIZE_UM <- 1
  env$build_segmentation_base_plot <- function(...) ggplot2::ggplot()
  expect_equal(env$render_islet_drilldown_plot(info, empty)$labels$title, "Cluster_1 - Case 1")
  expect_null(env$load_islet_cells("1", "Cluster_2"))
  expect_null(env$load_islet_cells("1", "Cluster_3"))
  panel <- function(key) as.character(env$segmentation_viewer_panel_ui(
    list(case_id = "1", islet_key = key, centroid_x = 1, centroid_y = 1), "close"))
  for (key in c("Cluster_1", "Cluster_2")) expect_match(panel(key), "islet_segmentation_view")
  expect_match(panel("Cluster_1"), "0 measured cells")
  expect_match(panel("Cluster_2"), "measurements are unavailable")
  expect_false(grepl("0 measured cells", panel("Cluster_3")))

  writeLines(c(header, "1,1,Beta cell,core"), file.path(env$CELLS_DIR, "1_Cluster_4.csv"))
  writeLines(c(header, "2,2,Macrophage,peri", "2,3,Beta cell,peri"),
             file.path(env$CELLS_DIR, "1_Cluster_5.csv"))
  writeLines(c(header, "1,1,Macrophage,core", "2,2,Beta cell,peri"),
             file.path(env$CELLS_DIR, "1_Cluster_6.csv"))
  expect_match(panel("Cluster_5"), "0 measured intra cells")
  expect_match(panel("Cluster_6"), "None of its measured intra cells")
  expect_false(grepl("None of its measured intra cells", panel("Cluster_4")))
  core <- env$load_islet_cells("1", "Cluster_4")
  peri <- env$load_islet_cells("1", "Cluster_5")
  expect_equal(env$drilldown_region_counts(empty)$Cells, c(0, 0, 0))
  expect_equal(env$drilldown_region_counts(core)$Cells, c(1, 0, 1))
  expect_equal(env$drilldown_region_counts(peri)$Cells, c(0, 2, 2))
  expect_equal(env$drilldown_region_counts(peri, FALSE), data.frame(Region = c("Intra", "Total"), Cells = c(0, 0)))
  expect_equal(env$drilldown_region_counts(data.frame(phenotype = "Beta cell")),
               data.frame(Region = "All", Cells = 1L))
})

test_that("selected contours require a unique exact object and peri parent", {
  env <- new.env(parent = globalenv())
  for (expr in parse(.find_source("R/segmentation_helpers.R"))) {
    if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
        identical(expr[[2]], as.name("selected_object_contour"))) eval(expr, env)
  }
  layer <- data.frame(name = c("Cluster_11", "Cluster_1"),
                      qupath_object_id = c("uuid-11", "uuid-1"), object_class = "EndocrineCluster")
  info <- list(islet_key = "Cluster_1", qupath_object_id = "uuid-1", object_class = "EndocrineCluster")
  pick <- env$selected_object_contour
  expect_identical(pick(layer, info)$qupath_object_id, "uuid-1")
  expect_equal(nrow(pick(layer[1, ], info)), 0)
  expect_equal(nrow(pick(rbind(layer, layer[2, ]), info)), 0)
  expect_equal(nrow(pick(layer, modifyList(info, list(object_class = "Islet")))), 0)
  expect_equal(nrow(pick(layer, modifyList(info, list(islet_key = "Cluster_11")))), 0)
  peri <- transform(layer, name = paste0(name, "_exp20um"), parent_core_uuid = qupath_object_id)
  expect_identical(pick(peri, info, TRUE)$name, "Cluster_1_exp20um")
  peri$parent_core_uuid[2] <- "uuid-11"
  expect_equal(nrow(pick(peri, info, TRUE)), 0)
  legacy <- layer["name"]
  expect_identical(pick(legacy, list(islet_key = "Cluster_1"))$name, "Cluster_1")
  expect_equal(nrow(pick(legacy[1, , drop = FALSE], list(islet_key = "Cluster_1"))), 0)
  expect_equal(nrow(pick(legacy, list())), 0)
})
