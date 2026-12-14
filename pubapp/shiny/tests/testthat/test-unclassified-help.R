test_that("phenotype help describes the denominator without exposing hidden identity categories", {
  view <- new.env(parent = globalenv())
  sys.source(.find_source("R/unclassified_help.R"), view)
  html <- as.character(view$unclassified_help_ui())
  expect_match(html, "Overall cell counts include all eligible cells", fixed = TRUE)
  expect_false(grepl("unresolved|unclassified|<table", html, ignore.case = TRUE))
})
