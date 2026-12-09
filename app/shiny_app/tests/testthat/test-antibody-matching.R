test_that("antibody checkboxes include every donor positive for any selected assay", {
  env <- new.env(parent = globalenv())
  sys.source(.find_source("R/mod_plot_server.R"), env)
  d <- data.frame(id = letters[1:7], donor_status = c("ND", "Aab+", "T1D", "ND", "T1D", "Aab+", "T1D"),
    AAb_GADA = c(FALSE, TRUE, FALSE, NA, TRUE, FALSE, TRUE),
    AAb_IA2A = c(FALSE, FALSE, TRUE, NA, TRUE, FALSE, FALSE),
    AAb_ZnT8A = FALSE, AAb_IAA = c(FALSE, TRUE, FALSE, NA, FALSE, TRUE, FALSE),
    AAb_mIAA = c(FALSE, FALSE, TRUE, NA, FALSE, FALSE, FALSE))
  expect_identical(env$aab_filter_rows(d, character(0)), d)
  expect_identical(env$aab_filter_rows(d, NULL), d)
  expect_identical(env$aab_filter_rows(d, "AAb_IA2A")$id, c("c", "e"))
  expect_identical(env$aab_filter_rows(d, "AAb_GADA")$id, c("b", "e", "g"))
  expect_identical(env$aab_filter_rows(d, c("AAb_GADA", "AAb_IAA"))$id, c("b", "c", "e", "f", "g"))
  expect_identical(env$aab_filter_rows(d, "AAb_IAA")$id, c("b", "c", "f"))
  expect_identical(env$aab_filter_rows(d, "AAb_ZnT8A")$id, character())
  expect_identical(env$aab_filter_rows(d, "AAb_mIAA"), env$aab_filter_rows(d, "AAb_IAA"))
  d$AAb_IAA <- NULL
  expect_identical(env$aab_filter_rows(d, "AAb_IAA")$id, "c")
  expect_match(env$aab_filter_description(c("AAb_GADA", "AAb_IAA")), "GADA, IAA")
  expect_match(env$aab_filter_description(NULL), "filter off")
})

test_that("area range comes from finite cohort measurements or legacy intra area, in whole square micrometres", {
  env <- new.env(parent=globalenv())
  sys.source(.find_source("R/plot_types.R"),env)
  sys.source(.find_source("R/mod_plot_server.R"),env)
  env$compute_diameter_um <- function(area) 2*sqrt(area/pi)
  expect_equal(env$cohort_area_range(list(comp=data.frame(islet_diam_um=c(Inf,NA,470.8888,4.1,-1)))),
               c(floor(pi*(4.1/2)^2), ceiling(pi*(470.8888/2)^2)))
  expect_equal(env$cohort_area_range(list(comp=data.frame(core_region_um2=c(45.4,170373.6)))),c(45,170374))
  expect_equal(env$cohort_area_range(list(comp=data.frame(),core_area=list(core_region_um2=pi*25))),c(78,79))
  expect_length(env$cohort_area_range(list(comp=data.frame(islet_diam_um=NA_real_))),0)
})
