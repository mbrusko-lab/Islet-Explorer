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

test_that("v33 stacked traces include every nonempty Single disposition", {
  view <- new.env(parent=environment())
  sys.source(.find_source("R/object_counts.R"), envir=view)
  view$phenotype_text <- identity
  view$plotly_islet_fonts <- function() list()
  view$plotly_islet_config <- function(p, ...) p
  view[["%>%"]] <- magrittr::`%>%`
  d <- data.frame(case_id=c("11","22"), donor_status=factor(c("ND","T1D")),
                  single_census_schema="pancfloyd.single_object_membership/1")
  for (n in seq_along(view$V33_SINGLE_TYPE_COLUMNS)) d[[view$V33_SINGLE_TYPE_COLUMNS[n]]] <- c(n,2*n)
  d$singles_missing_identity <- 0L
  p <- plotly::plotly_build(view$object_counts_plot(d,"singles_by_type",NULL))
  active <- view$V33_SINGLE_TYPE_COLUMNS[colSums(d[unname(view$V33_SINGLE_TYPE_COLUMNS)]) > 0]
  expect_identical(vapply(p$x$data, "[[", "", "name"), names(active))
  for (i in seq_along(active)) expect_equal(as.numeric(p$x$data[[i]]$y),d[[active[i]]])
  expect_length(unique(vapply(p$x$data,function(trace) trace$marker$color,"")),length(active))
})
