library(testthat)
source("scripts/verify_release_parity.R")

test_that("v33 nuclear Ki67 preserves UUID-level callability, positives and shared peri memberships", {
  root <- tempfile("ki67-state-")
  src <- file.path(root, "source")
  dest <- file.path(root, "release")
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  for (p in c(file.path(src, "donors"), file.path(src, "cells"), file.path(dest, "cells"))) {
    dir.create(p, recursive = TRUE)
  }
  contract <- list(review_schema = "uniform.terminal_typing/33",
    cell_states = list(Ki67_pos = list(endpoint = "nuclear Ki67",
      callability = "edge_adjusted_nucleus_eligible and finite native Ki67 assay")))
  for (p in c(src, dest)) jsonlite::write_json(contract, file.path(p, "uniform_release.json"), auto_unbox = TRUE)
  # c lacks a usable nucleus. d has a usable nucleus and an unavailable assay.
  truth <- data.frame(cell_uuid = letters[1:4], edge_adjusted_physical_eligible = TRUE,
    edge_adjusted_nucleus_eligible = c(TRUE, TRUE, FALSE, TRUE), Ki67_pos = c(1L, 0L, NA, NA))
  distance <- data.frame(case_id = "10", truth)
  data.table::fwrite(distance, file.path(src, "cell_distance.csv"))
  data.table::fwrite(truth, file.path(src, "donors", "10.csv"))
  object <- transform(truth, cell_region = c("core", "core", "peri", "peri"))
  for (p in c(src, dest)) {
    data.table::fwrite(object, file.path(p, "cells", "10_Islet_1.csv"))
    data.table::fwrite(object[c(1,3), ], file.path(p, "cells", "10_Islet_2.csv"))
  }
  runtime <- new.env()
  runtime$islet_read_parquet <- function(path, columns) {
    x <- if (endsWith(path, "cell_distance.parquet")) distance else truth
    x[rev(seq_len(nrow(x))), columns, drop = FALSE]
  }
  check <- function(reference = truth) parity_cell_states(src, dest, runtime, function(donor) reference)
  good <- check()
  expect_equal(unlist(good$donors[["10"]]), c(physical = 4, nuclear_eligible = 3,
    callable = 2, positive = 1, unavailable = 2))
  expect_equal(good$object_rows, 6)
  expect_true(good$native_assay_checked)
  # A lost positive must fail even when source and released files agree.
  wrong <- truth
  wrong$Ki67_pos[2] <- 1L
  expect_error(check(wrong), "numeric_mismatch")
  wrong <- truth
  wrong$Ki67_pos[1] <- NA_integer_
  expect_error(check(wrong), "missing_value_mismatch")
  x <- object
  x$Ki67_pos[3] <- 0L
  data.table::fwrite(x, file.path(dest, "cells", "10_Islet_1.csv"))
  expect_error(check(), "cell_state_ineligible_call")
  x <- object
  x$Ki67_pos[4] <- 0L
  data.table::fwrite(x, file.path(dest, "cells", "10_Islet_1.csv"))
  expect_error(check(), "missing_value_mismatch")
})
