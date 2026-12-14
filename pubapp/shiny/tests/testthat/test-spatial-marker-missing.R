test_that("marker profiles keep independently positive cells when nuclear Ki67 is unavailable", {
  env <- new.env(parent = globalenv())
  env$data_path <- file.path
  sys.source(.find_source("R/spatial_helpers.R"), envir = env)
  env$.cd_visible_rows <- identity
  cells <- data.frame(donor_status = "ND", signed_dist = c(-85, -80, 10, 11, 16),
                      Ki67_pos = c(NA, NA, 1L, 0L, NA),
                      CD3e_pos = c(1L, 1L, 0L, 1L, 0L))
  env$load_cell_distance <- function() cells
  positives <- env$.cd_subset(cells, "marker", "Ki67")
  expect_equal(positives$signed_dist, 10)
  profile <- env$.query_cell_distance_composition_memory("marker", c("Ki67", "CD3e"), "ND")
  expect_lt(profile$lo, -79)
  expect_false(anyNA(profile$comp$donor_status))
  expect_equal(sum(profile$comp$n[profile$comp$item == "Ki67"]), 1)
  expect_true(any(profile$comp$item == "CD3e" & profile$comp$x < -75))
  shared_bin <- subset(profile$comp, item == "Ki67" & x > 10 & x < 15)
  expect_equal(shared_bin$val, 1 / 2)
})
