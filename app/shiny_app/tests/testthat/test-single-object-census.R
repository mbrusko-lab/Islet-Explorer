source(.find_source("R/public_cell_labels.R"))
source(.find_source("R/object_counts.R"))

test_that("current census counts unique objects and measures nuclear support independently", {
  dir <- withr::local_tempdir()
  path <- file.path(dir, "endocrine_objects_by_donor.csv")
  d <- data.frame(case_id=1, donor_status="ND", singles=4L, single_census_schema="pancfloyd.single_object_membership/1")
  for (field in unname(V33_SINGLE_TYPE_COLUMNS)) d[[field]] <- 0L
  d$singles_Beta_cell <- 1L
  d$singles_unresolved_identity <- 1L
  d$singles_multiple_eligible_cells <- 1L
  d$singles_no_eligible_cells <- 1L
  d$singles_with_eligible_cells <- 3L
  d$singles_one_eligible_cell <- 2L
  d$singles_with_eligible_nuclei <- 2L
  d$singles_with_eligible_cells_without_eligible_nuclei <- 1L
  save <- function(data) {
    utils::write.csv(data, path, row.names=FALSE)
    entry <- list(schema=d$single_census_schema, file=basename(path), objects=4L, typing_ready_sha256="typing",
                  scientific_ready_sha256="nuclei", sha256=digest::digest(file=path, algo="sha256", serialize=FALSE))
    list(review_schema="uniform.terminal_typing/33", donors=1L, single_object_census=entry,
         typing_ready_sha256="typing", scientific_ready_sha256="nuclei")
  }
  manifest <- save(d)
  actual <- read_object_counts(path, manifest)
  expect_true(current_single_census(actual))
  expect_equal(sum(actual[unname(V33_SINGLE_TYPE_COLUMNS)]), actual$singles)
  expect_equal(actual$singles_unresolved_identity, 1)
  expect_false("singles_not_analysed" %in% names(actual))
  expect_false(any(grepl("no nucleus", single_census_header(actual), ignore.case=TRUE)))
  expect_error(read_object_counts(path, NULL), "matching release")
  changed <- d
  changed$singles_missing_identity <- NA_integer_
  expect_error(read_object_counts(path, save(changed)), "incomplete")
  expect_error(read_object_counts(path, manifest), "does not match")
  changed <- d
  changed$singles_with_eligible_nuclei <- 0L
  expect_error(read_object_counts(path, save(changed)), "does not reconcile")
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
                  single_census_schema = "pancfloyd.single_object_membership/1")
  for (field in unname(V33_SINGLE_TYPE_COLUMNS)) d[[field]] <- c(4L, 9L, 7L)
  d$singles_Beta_cell <- c(6L, 0L, 0L)
  d$singles_Alpha_cell <- c(0L, 3L, 0L)
  d$singles_Delta_cell <- c(1L, 0L, 0L)
  d[["singles_CHGAplus_hormone-negative"]] <- c(0L, 1L, 0L)
  d$singles_Endocrine_subtype_undetermined <- c(1L, 0L, 0L)
  d$singles <- rowSums(d[unname(V33_SINGLE_TYPE_COLUMNS)])

  export <- object_counts_export(d)
  expect_equal(export$singles_classified_endocrine, c(8, 4, 0))
  expect_equal(export$proportion_singles_Beta_cell, c(6/8, 0, NA))
  expect_false(any(setdiff(V33_SINGLE_TYPE_COLUMNS, ENDOCRINE_SINGLE_COLUMNS) %in% names(export)))
  p <- .single_type_plot(d)
  expect_equal(p$layout$barmode, "stack")
  expect_match(p$layout$yaxis$tickformat, "%")
  expect_true("33 (T1D)" %in% p$layout$xaxis$categoryarray)
  expected <- list("Beta cell" = c(6/8, 0), "Alpha cell" = c(0, 3/4), "Delta cell" = c(1/8, 0),
                   "CHGA+ hormone-negative" = c(0, 1/4), "Endocrine, subtype undetermined" = c(1/8, 0))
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
