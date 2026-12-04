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

test_that("the ND endpoint uses donors, preserves observed identity, and ignores beta labels", {
  env <- new.env(parent = globalenv())
  sys.source(.find_source("R/barlow_pseudotime.R"), envir = env)
  dm <- cbind(stationary = 1, slow = 0:39)
  rows <- data.frame(case_id = paste0("T", seq_len(40)), donor_status = "T1D",
                     islet_id = paste0("islet_", seq_len(40)), qupath_object_id = paste0("object_", seq_len(40)))
  rows$donor_status[c(1, 2, 40)] <- "ND"
  rows$case_id[c(1, 2, 40)] <- c("N1", "N2", "N3")
  duplicate <- rows[c(rep(40L, 10), 1), ]
  duplicate$islet_id <- c(paste0("expanded_", seq_len(10)), "a_chosen")
  duplicate$qupath_object_id <- paste0("new_", seq_len(nrow(duplicate)))
  members <- rbind(rows, duplicate)
  back <- c(seq_len(40), rep(40L, 10), 1L)
  choose <- function(order, data = members)
    env$barlow_peripheral_root(dm, c(1, .8), back[order], data[order, ])
  root <- choose(seq_len(nrow(members)))
  expect_identical(root$profile, 1L)
  expect_identical(root$uuid, "new_11")
  expect_identical(root$islet_id, "a_chosen")
  expect_identical(root$donor, "N1")
  members[["n_core_Beta cell"]] <- ifelse(back == 40L, 100, 0)
  expect_identical(choose(rev(seq_len(nrow(members))))$uuid, root$uuid)
})

test_that("diameter ties, small subsets, and missing endpoints have defined behavior", {
  env <- new.env(parent = globalenv())
  sys.source(.find_source("R/barlow_pseudotime.R"), envir = env)
  fn <- env$barlow_peripheral_root
  pts <- cbind(stationary = 1, x = c(0, 1, 0, 1), y = c(0, 0, 1, 1))
  members <- data.frame(islet_id = letters[1:4], case_id = as.character(1:4), donor_status = "ND")
  # Two opposite corners are tied. Both endpoint neighborhoods have one ND donor.
  expect_identical(fn(pts, c(1, .5, .5), 1:4, members)$profile, 1L)
  members$donor_status <- c("AAb+", "ND", "T1D", "T1D")
  expect_identical(fn(pts, c(1, .5, .5), 1:4, members)$profile, 2L)
  expect_error(fn(pts[1, , drop = FALSE], c(1, .5, .5), 1L, members[2, ]), "distinct diffusion")
  expect_error(fn(pts, rep(1, 3), 1:4, members), "nonstationary")
  members$donor_status <- "T1D"
  expect_error(fn(pts, c(1, .5, .5), 1:4, members), "No ND")
})
