testthat::test_that("both PAGA panels can use reproducible bounded placement in which only the root is pinned", {
  source(.find_source("R/paga_layout.R"), local = TRUE)
  d <- data.frame(islet_id = paste0("object", 1:6),
                  fa_1 = c(0, 0, 0, 0.07, 5, 10), fa_2 = c(2, 2, 2, 2, 3, 5))
  p <- paga_display_positions(d)
  testthat::expect_identical(p[names(d)], d)
  move <- sqrt((p$display_fa_1 - d$fa_1)^2 + (p$display_fa_2 - d$fa_2)^2)
  # The four crowded marks all move, the first one included. The two isolated marks stay.
  testthat::expect_true(all(move[1:4] > 0))
  testthat::expect_equal(move[5:6], rep(0, 2))
  testthat::expect_lte(max(move), 0.02 * diff(range(d$fa_1)) + 1e-10)
  testthat::expect_false(anyDuplicated(p[c("display_fa_1", "display_fa_2")]) > 0L)
  shuffled <- paga_display_positions(d[c(6:1), ])
  testthat::expect_identical(shuffled[match(p$islet_id, shuffled$islet_id), ], p)
  # The root of the fit keeps its position, and the marks around it still separate within the bound.
  rooted <- paga_display_positions(cbind(d, is_dpt_root = c(TRUE, rep(FALSE, 5))))
  move <- sqrt((rooted$display_fa_1 - d$fa_1)^2 + (rooted$display_fa_2 - d$fa_2)^2)
  testthat::expect_identical(move[1], 0)
  testthat::expect_lte(max(move), 0.02 * diff(range(d$fa_1)) + 1e-10)
  testthat::expect_false(anyDuplicated(rooted[c("display_fa_1", "display_fa_2")]) > 0L)
})

testthat::test_that("a dense group of coincident marks is spread within the 2 % bound, in any row order", {
  source(.find_source("R/paga_layout.R"), local = TRUE)
  d <- data.frame(islet_id = sprintf("object%02d", 1:42),
                  fa_1 = c(rep(5, 40), 0, 10), fa_2 = c(rep(5, 40), 0, 10))
  p <- paga_display_positions(d)
  move <- sqrt((p$display_fa_1 - d$fa_1)^2 + (p$display_fa_2 - d$fa_2)^2)
  bound <- 0.02 * diff(range(d$fa_1))
  testthat::expect_true(all(move[1:40] > 0))
  testthat::expect_equal(move[41:42], rep(0, 2))
  # The group needs more room than the bound gives, so its outer marks stop at the bound.
  testthat::expect_lte(max(move), bound + 1e-10)
  testthat::expect_gt(max(move), 0.99 * bound)
  testthat::expect_false(anyDuplicated(p[c("display_fa_1", "display_fa_2")]) > 0L)
  shuffled <- paga_display_positions(d[order((seq_len(nrow(d)) * 0.6180339887498949) %% 1), ])
  testthat::expect_identical(shuffled[match(p$islet_id, shuffled$islet_id), ], p)
})
