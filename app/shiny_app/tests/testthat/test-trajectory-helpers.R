source(.find_source("R/trajectory_links.R"))

# The destiny fallback with only the app definitions its graph inputs use.
trajectory_input_env <- function() {
  env <- new.env(parent = globalenv())
  need <- c("PHENOTYPE_RETIRED", "phenotype_is_conflict", "UNCLASSIFIED_KEYS", "UNCLASSIFIED_RAW_TO_KEY",
            "MACROPHAGE_LABELS", "MACROPHAGE_LABEL_PATTERN", "MACROPHAGE_KEY_PATTERN", "is_macrophage_label",
            "macrophage_profile", "unclassified_collapse", "PHENOTYPE_DISPLAY_NAMES", "phenotype_text")
  for (expr in parse(.find_source("R/00_globals.R"))) {
    if (is.call(expr) && identical(expr[[1]], as.name("<-")) && as.character(expr[[2]])[1] %in% need) {
      eval(expr, envir = env)
    }
  }
  sys.source(.find_source("R/barlow_pseudotime.R"), envir = env)
  env
}

test_that("destiny graph inputs follow the current typing format", {
  env <- trajectory_input_env()
  qc <- c(names(env$UNCLASSIFIED_RAW_TO_KEY), "Conflict B/T", "Conflict_Endocrine/Exocrine")
  expect_setequal(names(env$UNCLASSIFIED_RAW_TO_KEY),
                  c("Tissue", "Unclassified", "Doublet suspected", "Hematopoietic CD45+",
                    "Hematopoietic CD45-", "T cell"))
  columns <- c("n_endocrine_core", "n_core_Beta cell", "core_Beta cell", "peri_Beta cell",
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
  m <- env$barlow_trajectory_inputs(d)
  expect_identical(colnames(m), c("core_Beta cell", "core_Macrophage_LGALS3+", "core_Macrophage_LGALS3-",
                                  "peri_Macrophage_LGALS3+", "peri_Macrophage_LGALS3-"))
  expect_equal(m[, "peri_Macrophage_LGALS3+"], log1p(c(4, 1, 2) / c(10, 1, 4)), tolerance = 1e-15)
  expect_equal(m[, "core_Macrophage_LGALS3-"], log1p(c(2, 7, 3) / c(10, 1, 4)), tolerance = 1e-15)
  expect_identical(unname(m[, "core_Beta cell"]), d[["core_Beta cell"]])

  # The current two labels are used as stored; without counts the older labels cannot be pooled.
  current <- data.frame(n_endocrine_core = 5, check.names = FALSE)
  current[["core_Macrophage_LGALS3+"]] <- 0.25
  current[["peri_Macrophage_LGALS3-"]] <- 0.5
  expect_identical(unname(env$barlow_trajectory_inputs(current)[1, ]), c(0.25, 0.5))
  expect_error(env$barlow_trajectory_inputs(d[, !grepl("^n_peri_", names(d))]), "needs their counts")
})

test_that("the provenance line names the fitted inputs by region", {
  inputs_text <- trajectory_inputs_text
  environment(inputs_text) <- trajectory_input_env()      # the app's display names
  text <- inputs_text(c("core_Beta cell", "peri_Exocrine", "core_Macrophage_LGALS3+",
                        "peri_Macrophage_LGALS3+"))
  expect_match(text, "core (2): Endocrine Beta, Macrophage Gal3⁺", fixed = TRUE)
  expect_match(text, "peri-islet band (2): Exocrine, Macrophage Gal3⁺", fixed = TRUE)
  expect_match(text, "Unclassified", fixed = TRUE)
  expect_match(inputs_text(NULL), "not reported", fixed = TRUE)
})

test_that("trajectory identities preserve complete donor and islet names", {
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

test_that("pseudotime scale helper preserves raw values and stable ranks", {
  df <- data.frame(pt = c(4, 2, 8), pt_rank = c(0.5, 0.2, 0.9))
  raw <- apply_pt_scale(df, "raw")
  ranked <- apply_pt_scale(df, "rank")

  expect_equal(raw$pt, c(4, 2, 8))
  expect_equal(raw$pt_raw, c(4, 2, 8))
  expect_equal(ranked$pt, c(0.5, 0.2, 0.9))
  expect_equal(ranked$pt_raw, c(4, 2, 8))
})


test_that("PAGA color choices share a cohort and preserve the fitted values", {
  d <- data.frame(islet_id = c("0078_Islet_1", "112_Cluster_2", "6356_Islet_3"),
                  case_id = c("0078", "112", "6356"), donor_status = c("ND", "Aab+", "T1D"),
                  leiden = c("0", "1", "0"), fa_1 = c(1.125, -3.625, 7.75),
                  fa_2 = c(-2.25, 0.5, 4.875), pseudotime = c(0, 0.25, 1))
  original <- d
  features <- data.frame(combined_islet_id = d$islet_id[c(3, 1)], value = c(9, 2),
                         feature_name = "CD8a Tcell")
  for (by in unname(PAGA_COLOR_CHOICES)) {
    actual <- paga_display_data(d, by, features)
    expect_identical(actual$data[, names(d)], original)
    expect_identical(actual$data$.key, c("78|Islet_1", "112|Cluster_2", "6356|Islet_3"))
    expect_identical(actual$colour_by, by)
    if (by == "feature") {
      expect_equal(actual$data$.colour, c(2, NA, 9))
      expect_identical(actual$title, "CD8a Tcell")
      expect_match(actual$data$.hover[2], "Unavailable", fixed = TRUE)
    } else {
      expect_identical(actual$data$.colour, original[[by]])
    }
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
})
