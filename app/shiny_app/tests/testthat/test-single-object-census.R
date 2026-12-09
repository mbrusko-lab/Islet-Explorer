source(.find_source("R/public_cell_labels.R"))
source(.find_source("R/object_class_rule.R"))
source(.find_source("R/object_counts.R"))

# A two-donor v33 release under the owner's object class rule (2026-12-07): one row per served object with its
# intra cells, its QC-passing endocrine intra cells by type, and the census of schema 2. A Single holds one cell.
.v33_ledger <- function() {
  rows <- data.frame(case_id = c(1L, 1L, 1L, 1L, 2L),
                     object_uuid = sprintf("00000000-0000-0000-0000-%012d", 1:5),
                     object_name = c("Islet_1", "Cluster_2", "Single_3", "Single_4", "Single_1"),
                     object_class = c("Islet", "EndocrineCluster", "EndocrineSingle", "EndocrineSingle", "EndocrineSingle"),
                     core_area_um2 = c(1500, 961.5, 40, 2000, 30), intra_cells = c(6L, 3L, 1L, 1L, 1L),
                     stringsAsFactors = FALSE)
  types <- rbind(c(3, 1, 0, 0), c(0, 2, 0, 0), c(1, 0, 0, 0), c(0, 0, 1, 0), c(0, 0, 0, 1))
  for (i in seq_along(OBJECT_CLASS_TYPE_COLUMNS)) rows[[OBJECT_CLASS_TYPE_COLUMNS[[i]]]] <- as.integer(types[, i])
  rows$qc_endocrine_core_cells <- as.integer(rowSums(types))
  rows
}

.v33_census <- function() {
  d <- data.frame(case_id = c(1L, 2L), donor_status = c("ND", "T1D"), tissue_area_mm2 = c(2, 4),
                  islets = c(1L, 0L), clusters = c(1L, 0L), singles = c(2L, 1L),
                  single_census_schema = SINGLE_CENSUS_SCHEMA)
  d$singles_Beta_cell <- c(1L, 0L)
  d$singles_Alpha_cell <- c(0L, 0L)
  d$singles_Delta_cell <- c(1L, 0L)
  d[["singles_CHGAplus_hormone-negative"]] <- c(0L, 1L)
  d$singles_endocrine_cell_edge_eligible <- c(2L, 1L)
  d$singles_endocrine_cell_edge_excluded <- c(0L, 0L)
  d$islets_per_mm2 <- d$clusters_per_mm2 <- d$singles_per_mm2 <- 0  # recomputed on load
  d
}

.v33_release <- function(dir, census = .v33_census(), ledger = .v33_ledger(), schema = SINGLE_CENSUS_SCHEMA) {
  path <- file.path(dir, "endocrine_objects_by_donor.csv")
  utils::write.csv(census, path, row.names = FALSE)
  classes <- file.path(dir, OBJECT_CLASS_FILE)
  utils::write.csv(ledger, classes, row.names = FALSE)
  sha <- function(p) digest::digest(file = p, algo = "sha256", serialize = FALSE)
  list(path = path, manifest = list(
    review_schema = "uniform.terminal_typing/33", donors = nrow(census), objects = 2L,
    typing_ready_sha256 = "typing", scientific_ready_sha256 = "nuclei",
    single_object_census = list(schema = schema, file = basename(path), objects = sum(census$singles),
                                typing_ready_sha256 = "typing", scientific_ready_sha256 = "nuclei", sha256 = sha(path)),
    object_call = list(rule = OBJECT_CLASS_RULE, schema = OBJECT_CLASS_SCHEMA, file = OBJECT_CLASS_FILE,
                       sha256 = sha(classes), classified = nrow(ledger))))
}

test_that("the v33 census counts final classes and types each Single by its one endocrine cell", {
  release <- .v33_release(withr::local_tempdir())
  actual <- read_object_counts(release$path, release$manifest)
  expect_true(current_single_census(actual))
  expect_equal(rowSums(actual[unname(SINGLE_TYPE_COLUMNS)]), actual$singles)
  expect_equal(actual$singles_per_mm2, c(1, 0.25))
  expect_equal(actual$islets_per_mm2, c(0.5, 0))
  expect_true(any(grepl("pass cell QC", single_census_header(actual))))
  expect_error(read_object_counts(release$path, NULL), "matching release")
})

test_that("the v33 census refuses objects that break the class rule or the census", {
  dir <- withr::local_tempdir()
  release <- function(...) .v33_release(dir, ...)
  read <- function(r) read_object_counts(r$path, r$manifest)
  ledger <- .v33_ledger()
  ledger$object_class[4] <- "EndocrineCluster"  # 2,000 µm² but one qualifying cell: a Single
  ledger$object_name[4] <- "Cluster_5"
  expect_error(read(release(ledger = ledger)), "class rule")
  ledger <- .v33_ledger()
  ledger[3, c("qc_endocrine_core_cells", "qc_endocrine_Beta_cell")] <- 0L  # no qualifying cell: not served
  expect_error(read(release(ledger = ledger)), "no qualifying endocrine cell")
  ledger <- .v33_ledger()
  ledger$intra_cells[4] <- 7L  # a Single's outline holding other cells
  expect_error(read(release(ledger = ledger)), "Singles hold more than one cell")
  ledger <- .v33_ledger()
  ledger$intra_cells[1] <- 3L  # fewer cells than its four qualifying cells
  expect_error(read(release(ledger = ledger)), "fewer cells than qualify")
  census <- .v33_census()
  census[1, c("singles_Beta_cell", "singles_Delta_cell")] <- c(2L, 0L)
  expect_error(read(release(census = census)), "Beta cell Singles")
  census <- .v33_census()
  census$singles_endocrine_cell_edge_excluded[1] <- 1L
  expect_error(read(release(census = census)), "does not reconcile")
  census <- .v33_census()
  census[1, c("singles_endocrine_cell_edge_eligible", "singles_endocrine_cell_edge_excluded")] <- c(1L, 1L)
  expect_error(read(release(census = census)), "reaching the image edge is not counted")
  expect_error(read(release(schema = "pancfloyd.single_object_membership/1")), "does not match")
  current <- release()
  utils::write.csv(.v33_ledger()[-5, ], file.path(dir, OBJECT_CLASS_FILE), row.names = FALSE)
  expect_error(read(current), "differs from the release")
})

test_that("legacy object tables use the original Single categories", {
  path <- withr::local_tempfile(fileext=".csv")
  utils::write.csv(data.frame(case_id=1, donor_status="ND", singles=4, singles_Beta_cell=2,
                              singles_excluded=1), path, row.names=FALSE)
  d <- read_object_counts(path, NULL)
  expect_false(current_single_census(d))
  expect_equal(attr(d,"singles_unavailable"), "no_analysed_count")
  expect_true(is.na(d$singles))
  expect_true(any(grepl("historical", single_census_header(d))))
})

.single_type_plot <- function(d) {
  skip_if_not_installed("plotly")
  view <- new.env(parent = environment())
  sys.source(.find_source("R/object_counts.R"), envir = view)
  view$phenotype_text <- identity
  view$plotly_islet_fonts <- function() list()
  view$plotly_islet_config <- function(p, ...) p
  view$plotly_islet_empty <- function(msg) {
    plotly::layout(plotly::plotly_empty(type = "scatter", mode = "markers"), title = list(text = msg))
  }
  view[["%>%"]] <- magrittr::`%>%`
  plotly::plotly_build(view$object_counts_plot(d, "singles_by_type", NULL))$x
}

test_that("v33 bars show classified endocrine types as a proportion within each donor", {
  d <- data.frame(case_id = c("11", "22", "33"), donor_status = factor(c("ND", "Aab+", "T1D")),
                  single_census_schema = SINGLE_CENSUS_SCHEMA)
  d$singles_Beta_cell <- c(6L, 0L, 0L)
  d$singles_Alpha_cell <- c(0L, 3L, 0L)
  d$singles_Delta_cell <- c(1L, 0L, 0L)
  d[["singles_CHGAplus_hormone-negative"]] <- c(0L, 1L, 0L)
  d$singles <- rowSums(d[unname(SINGLE_TYPE_COLUMNS)])
  d$singles_endocrine_cell_edge_eligible <- d$singles
  d$singles_endocrine_cell_edge_excluded <- 0L

  export <- object_counts_export(d)
  expect_equal(export$singles_classified_endocrine, c(7, 4, 0))
  expect_equal(export$proportion_singles_Beta_cell, c(6/7, 0, NA))
  expect_true(all(SINGLE_EDGE_COLUMNS %in% names(export)))
  p <- .single_type_plot(d)
  expect_equal(p$layout$barmode, "stack")
  expect_match(p$layout$yaxis$tickformat, "%")
  expect_true("33 (T1D)" %in% p$layout$xaxis$categoryarray)
  expected <- list("Beta cell" = c(6/7, 0), "Alpha cell" = c(0, 3/4), "Delta cell" = c(1/7, 0),
                   "CHGA+ hormone-negative" = c(0, 1/4))
  bars <- Filter(function(trace) identical(trace$type, "bar"), p$data)
  expect_setequal(vapply(bars, `[[`, "", "name"), names(expected))
  expect_length(unique(vapply(bars, function(trace) trace$marker$color, "")), length(expected))
  for (bar in bars) {
    donors <- match(c("11 (ND)", "22 (Aab+)", "33 (T1D)"), as.character(bar$x))
    y <- as.numeric(bar$y)[donors]
    expect_equal(y[1:2], expected[[bar$name]])
    expect_true(is.na(y[3]) && !is.nan(y[3]))
  }

  empty <- .single_type_plot(d[3, , drop = FALSE])
  expect_false(any(vapply(empty$data, function(trace) identical(trace$type, "bar"), logical(1))))
  expect_match(empty$layout$title$text, "[Ss]ingles")
})

test_that("sparse historical censuses normalize over their classified Single types", {
  d <- data.frame(case_id = "11", donor_status = factor("ND"), singles = 20L, singles_Beta_cell = 2L,
                  singles_Alpha_cell = 6L, singles_excluded = 5L, singles_not_analysed = 7L)
  p <- .single_type_plot(d)
  bars <- Filter(function(trace) identical(trace$type, "bar"), p$data)
  fractions <- stats::setNames(vapply(bars, function(trace) as.numeric(trace$y), numeric(1)),
                               vapply(bars, `[[`, "", "name"))
  expect_setequal(names(fractions), c("Beta cell", "Alpha cell"))
  expect_equal(unname(fractions[c("Beta cell", "Alpha cell")]), c(1/4, 3/4))
})
