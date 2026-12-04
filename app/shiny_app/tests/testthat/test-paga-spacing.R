testthat::test_that("both PAGA panels can use reproducible bounded placement while the root stays fixed", {
  source(.find_source("R/paga_layout.R"), local = TRUE)
  d <- data.frame(islet_id = paste0("object", 1:6),
                  fa_1 = c(0, 0, 0, 0.07, 5, 10), fa_2 = c(2, 2, 2, 2, 3, 5),
                  is_dpt_root = c(TRUE, rep(FALSE, 5)))
  p <- paga_display_positions(d)
  testthat::expect_identical(p[names(d)], d)
  move <- sqrt((p$display_fa_1 - d$fa_1)^2 + (p$display_fa_2 - d$fa_2)^2)
  testthat::expect_equal(move[c(1, 5, 6)], rep(0, 3))
  testthat::expect_true(all(move[2:4] > 0))
  testthat::expect_lte(max(move), 0.02 * diff(range(d$fa_1)) + 1e-10)
  testthat::expect_false(anyDuplicated(p[c("display_fa_1", "display_fa_2")]) > 0L)
  shuffled <- paga_display_positions(d[c(6:1), ])
  testthat::expect_identical(shuffled[match(p$islet_id, shuffled$islet_id), ], p)
})
