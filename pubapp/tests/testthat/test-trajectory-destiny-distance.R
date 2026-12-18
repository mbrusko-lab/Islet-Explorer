test_that("destiny fallback returns the same root distances without fitting branch assignments", {
  skip_if_not_installed("destiny")
  env <- new.env(parent = globalenv())
  sys.source(.find_source("R/barlow_pseudotime.R"), envir = env)
  set.seed(17)
  dm <- destiny::DiffusionMap(matrix(rnorm(600), ncol = 5), k = 15, n_eigs = 8)
  root <- 7L
  expected <- destiny::DPT(dm, tips = root)[root, ]
  actual <- env$barlow_root_distances(destiny::eigenvectors(dm), destiny::eigenvalues(dm), root)
  expect_equal(as.numeric(actual), as.numeric(expected), tolerance = 1e-12)
  expect_equal(actual[[root]], 0)
})

test_that("a destiny fit with no ND anatomical islet records the frozen reference", {
  env <- new.env(parent = globalenv())
  sys.source(.find_source("R/barlow_pseudotime.R"), envir = env)
  env$object_class_key <- function(...) ""
  env$barlow_features <- function() data.frame(
    case_id = rep(1:2, 60), donor_status = "ND", object_class = "EndocrineCluster",
    islet_id = as.character(1:120), qupath_object_id = sprintf("uuid_%03d", 1:120),
    total_cells_core = 10L, `n_core_Beta cell` = 1L, check.names = FALSE)
  set.seed(11)
  m <- matrix(rexp(120 * 8), nrow = 120)
  env$barlow_trajectory_inputs <- function(...) m
  fit <- env$compute_barlow_pseudotime(1)
  expect_equal(nrow(fit), 0L)
  expect_identical(attr(fit, "root_policy"), "nd_after_geometric_endpoint")
  expect_match(attr(fit, "geometric_reference_uuid"), "^uuid_")
  expect_match(attr(fit, "root_unavailable"), "No eligible ND anatomical islet")
  expect_null(attr(fit, "root_uuid"))

  env$.barlow_cache <- new.env(parent = emptyenv())
  get_clusters <- env$barlow_features
  # Assign rather than transform(): R < 4.4 transform() renames non-syntactic columns such as
  # `n_core_Beta cell`, which would make every object ineligible.
  env$barlow_features <- function() {
    d <- get_clusters()
    d$object_class <- "Islet"
    d
  }
  fit <- env$compute_barlow_pseudotime(1)
  expect_equal(nrow(fit), 120L)
  expect_equal(fit$pseudotime[fit$islet_id == attr(fit, "root_islet_id")], 0)
  expect_identical(attr(fit, "root_uuid"), attr(fit, "nd_comparator_uuid"))
  expect_identical(attr(fit, "root_uuid"), attr(fit, "geometric_reference_uuid"))
})
