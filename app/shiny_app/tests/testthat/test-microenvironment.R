test_that("microenvironment selector captions preserve the original regional target keys", {
  classes <- c("Capillary", "CD34 sensitive", "Lymphatic", "Nerve", "Collagen IV")
  markers <- c("CD31", "CD34", "Podoplanin", "βIII-tubulin", "Collagen IV")
  choices <- microenvironment_selection_choices(list(targets_all = data.frame(
    class = c(classes, classes, "", NA_character_))))
  feature <- Filter(function(expr) is.call(expr) && identical(expr[[1]], as.name("<-")) &&
                       identical(expr[[2]], as.name("feature_display_label")), parse(.find_source("R/00_globals.R")))
  feature_label <- eval(feature[[1L]])
  regions <- c("islet_core", "islet_band", "islet_union")
  for (i in seq_along(regions)) {
    keys <- paste(classes, regions[i], sep = "|")
    expect_identical(unname(choices[[i]][markers]), keys)
    expect_identical(unname(vapply(keys, feature_label, character(1))),
                     paste0(markers, " area (% of region area), ", tolower(names(choices)[i])))
    expect_length(choices[[i]], length(markers))
  }
  expect_true(all(lengths(microenvironment_selection_choices(list(targets_all = data.frame()))) == 0L))
  expect_identical(microenvironment_label(c("Endothelium Lymphatic", NA)), c("Endothelium Lymphatic", NA))
})

test_that("overlap captions retain the distinction between marker area and cell identities", {
  expect_identical(drilldown_measure_label(c("crossed_frac_nerve", "crossed_frac_lymphatic",
      "crossed_frac_vessel", "PDPN", "B3TUBB", "CD34")),
    c("βIII-tubulin overlap fraction", "Podoplanin overlap fraction", "CD31 overlap fraction", "PDPN", "B3TUBB", "CD34"))
  env <- new.env(parent = globalenv())
  env$phenotype_is_unclassified <- function(x) x == "Unclassified"
  env$phenotype_text <- identity
  sys.source(.find_source("R/mod_trajectory_server.R"), env)
  keys <- c("peri_Endothelium Lymphatic__count", "peri_Endothelium Lymphatic__lymphatic", "peri_Neural__nerve",
            "peri_Neural__vessel")
  caption <- env$trajectory_inputs_text(keys, include_source = TRUE)
  expect_match(caption[1], "Endothelium Lymphatic Podoplanin overlap", fixed = TRUE)
  expect_match(caption[1], "Neural βIII-tubulin overlap", fixed = TRUE)
  expect_match(caption[1], "Neural CD31 overlap", fixed = TRUE)
  expect_identical(caption[2], paste("Source column:", paste(keys, collapse = ", ")))
})

test_that("each native marker outline receives its own drilldown legend entry", {
  skip_if_not_installed("sf")
  env <- new.env(parent = globalenv())
  env$data_path <- function(...) file.path(tempdir(), ...)
  env$islet_log_event <- function(...) NULL
  env$SF_AVAILABLE <- TRUE
  env$PIXEL_SIZE_UM <- 1
  env$theme_islet <- ggplot2::theme_minimal
  env$ISLET_FONT_SIZES <- list(title = 16)
  sys.source(.find_source("R/segmentation_helpers.R"), env)
  square <- sf::st_polygon(list(matrix(c(-1,-1, -1,1, 1,1, 1,-1, -1,-1), byrow = TRUE, ncol = 2)))
  classes <- c("Islet", "Nerve", "Capillary", "Lymphatic", "CD34 sensitive")
  native <- sf::st_sf(name = c("Islet_1", classes[-1]), classification = sprintf('{"name":"%s"}', classes),
                      geometry = sf::st_sfc(rep(list(square), length(classes))))
  env$load_case_geojson <- function(...) native
  info <- list(case_id = "1", islet_key = "Islet_1", centroid_x = 0, centroid_y = 0, object_class = "Islet")
  plot <- env$build_segmentation_base_plot(info)
  visible <- as.character(plot$layers[[1]]$data$structure_type)
  expect_setequal(visible, c("Intra-islet boundary", "βIII-tubulin", "CD31", "Podoplanin", "CD34"))
  expect_identical(as.character(env$build_segmentation_base_plot(info, show_structures = FALSE)$layers[[1]]$data$structure_type),
                   "Intra-islet boundary")
})
