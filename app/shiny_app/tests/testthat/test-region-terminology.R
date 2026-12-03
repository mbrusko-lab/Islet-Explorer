test_that("public region names are whole tokens and preserve scientific identifiers", {
  words <- c("Core", "peri-islet band", "n_core_Beta", "core_complete", "core+peri",
             "primary", "endocrine", "score", "trimmed", "confidence band", "age band", NA)
  expect_identical(public_region_text(words),
    c("Intra", "peri region", "n_intra_Beta", "intra_complete", "intra+peri",
      "primary", "endocrine", "score", "trimmed", "confidence band", "age band", NA_character_))
  raw <- data.frame(cell_uuid = "raw_core_code", region = c("core", "peri"),
                    core_Beta = c(2, 0), objective = "primary", stringsAsFactors = FALSE)
  out <- public_region_table(raw)
  expect_identical(raw$region, c("core", "peri"))
  expect_identical(out$region, c("intra", "peri"))
  expect_identical(out$cell_uuid, raw$cell_uuid)
  expect_identical(out$intra_Beta, c(2, 0))
  file <- tempfile(fileext = ".csv")
  on.exit(unlink(file))
  write_public_region_csv(raw, file, row.names = FALSE)
  expect_identical(read.csv(file, check.names = FALSE)$region, c("intra", "peri"))
})
