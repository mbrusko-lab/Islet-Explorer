test_that("autoantibody modes combine the insulin assays and preserve other disease groups", {
  env <- new.env(parent = globalenv())
  sys.source(.find_source("R/mod_plot_server.R"),env)
  d <- data.frame(id = letters[1:7], donor_status = c(rep("Aab+",5),"ND","T1D"),
    AAb_GADA = c(TRUE,TRUE,FALSE,NA,TRUE,TRUE,TRUE),
    AAb_IA2A = c(FALSE,FALSE,FALSE,NA,TRUE,TRUE,TRUE),
    AAb_ZnT8A = FALSE, AAb_IAA = c(FALSE,TRUE,FALSE,NA,FALSE,TRUE,TRUE),
    AAb_mIAA = c(FALSE,FALSE,TRUE,NA,FALSE,TRUE,TRUE))
  sel <- c("AAb_GADA","AAb_IAA")
  expect_setequal(env$aab_filter_rows(d,sel)$id,c("a","b","c","d","f","g"))
  expect_setequal(env$aab_filter_rows(d,sel,"any")$id,c("a","b","c","e","f","g"))
  expect_setequal(env$aab_filter_rows(d,sel,"all")$id,c("b","f","g"))
  for (rule in env$AAB_MATCH_MODES) {
    expect_identical(env$aab_filter_rows(d,character(0),rule)$donor_status,c("ND","T1D"))
    expect_match(env$aab_filter_description(character(0),rule),"no AAb\\+ donors")
  }
  d$AAb_IAA <- NULL
  expect_setequal(env$aab_filter_rows(d,"AAb_IAA","all")$id,c("c","f","g"))
  expect_match(env$aab_filter_description(sel,"all"),"Positive for all selected.*GADA, IAA")
  expect_error(env$aab_filter_rows(d,sel,"unknown"),"Unknown")
})

test_that("diameter range comes from finite cohort measurements or legacy intra area", {
  env <- new.env(parent=globalenv())
  sys.source(.find_source("R/mod_plot_server.R"),env)
  env$compute_diameter_um <- function(area) 2*sqrt(area/pi)
  expect_equal(env$cohort_diameter_range(list(comp=data.frame(islet_diam_um=c(Inf,NA,470.8888,4.1,-1)))),c(4.1,470.8888))
  expect_equal(env$cohort_diameter_range(list(comp=data.frame(core_region_um2=pi*c(4,16)))),c(4,8))
  expect_equal(env$cohort_diameter_range(list(comp=data.frame(),core_area=list(core_region_um2=pi*25))),c(10,10))
  expect_length(env$cohort_diameter_range(list(comp=data.frame(islet_diam_um=NA_real_))),0)
})
