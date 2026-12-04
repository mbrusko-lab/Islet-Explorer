test_that("public region names are whole tokens and preserve scientific identifiers", {
  words <- c("Core", "peri-islet band", "n_core_Beta", "core_complete", "core+peri",
             "islet core", "intra-islet", "Peri only", "20 µm band", "20 µm peri-cluster region",
             "peri-islet (0–10 µm)", "20–40 µm peri region", "perivascular", "peri-ductal",
             "Source column: n_core_Beta -> current", "primary", "score", "confidence band", NA)
  expected <- c("Intra", "peri-islet (0–20 µm)", "n_intra_Beta", "intra_complete", "intra+peri (0–20 µm)",
                "intra-islet", "intra-islet", "Peri (0–20 µm) only", "peri (0–20 µm)", "peri-cluster (0–20 µm)",
                words[11:18], NA_character_)
  expect_identical(public_region_text(words), expected)
  expect_identical(public_region_text(expected), expected)
})

test_that("region exports retain IDs, measured values and unambiguous region selectors", {
  raw <- data.frame(
    cell_uuid = c("raw_core_code", "raw_rim_code", "third_id"), assigned_core_uuid = c("core_A", NA, "core_C"),
    region = factor(c("core", "peri", NA)), type = c("islet_core", "islet_band", "islet_union"),
    n_core_Beta = c(0L, 2L, 7L), total_cells_peri = c(8L, 5L, NA_integer_),
    source_column = c("core_Beta", "peri_Alpha", "islet_band"), broad_evidence_ref = c("a/core/x", "a/rim/y", NA),
    stringsAsFactors = FALSE
  )
  tab <- public_region_table(raw)
  expect_identical(as.character(raw$region), c("core", "peri", NA_character_))
  expect_identical(tab$region, c("intra", "peri (0–20 µm)", NA_character_))
  expect_identical(tab$type, c("intra", "peri (0–20 µm)", "intra + peri (0–20 µm)"))
  expect_identical(tab$type_source, raw$type)
  expect_identical(tab$n_intra_Beta, raw$n_core_Beta)
  expect_identical(tab$total_cells_peri, raw$total_cells_peri)
  for (key in c("cell_uuid", "assigned_core_uuid", "source_column", "broad_evidence_ref"))
    expect_identical(tab[[key]], raw[[key]])
  expect_false("region_source" %in% names(tab))
  expect_identical(public_region_table(tab), tab)
})

test_that("CSV and table writers include measured ranges and preserve quantitative source names", {
  data <- data.frame(region_type=c("islet_union","islet_band"), total_cells_core=c(2L,0L),
                     total_cells_peri=c(1L,6L), stringsAsFactors=FALSE)
  for (writer in c("csv", "table")) {
    file <- tempfile()
    if (writer=="csv") write_public_region_csv(data,file,row.names=FALSE)
    else write_public_region_table(data,file,row.names=FALSE,sep=",")
    out <- utils::read.csv(file,check.names=FALSE,stringsAsFactors=FALSE)
    unlink(file)
    expect_identical(out$region_type,c("intra + peri (0–20 µm)","peri (0–20 µm)"))
    expect_identical(out$region_type_source,data$region_type)
    expect_identical(out$total_cells_intra,data$total_cells_core)
    expect_identical(out$total_cells_peri,data$total_cells_peri)
  }
  expect_match(public_region_measurement_note(data), "peri (0–20 µm)", fixed=TRUE)
  expect_length(public_region_measurement_note(data.frame(assigned_core_uuid="A",source_peri_key="B",CD45=1)),0)
  expect_length(public_region_measurement_note(data.frame(peri_50um_count=3)),0)
  unrelated <- data.frame(type=c("Islet","EndocrineCluster"), source_region_key=c("islet_core","islet_band"))
  expect_identical(public_region_table(unrelated),unrelated)
})
