#!/usr/bin/env Rscript

os_release <- readLines("/etc/os-release", warn = FALSE)
r_series <- paste(R.version$major, strsplit(R.version$minor, ".", fixed = TRUE)[[1L]][1L], sep = ".")
if (!all(c("ID=ubuntu", 'VERSION_ID="24.04"') %in% os_release) ||
    !identical(unname(Sys.info()[["machine"]]), "x86_64") || r_series != "4.3") {
  stop("The pinned CI DuckDB source requires Ubuntu 24.04, x86_64, and R 4.3.", call. = FALSE)
}

runner_temp <- Sys.getenv("RUNNER_TEMP")
library_dir <- Sys.getenv("R_LIBS_USER")
if (!nzchar(runner_temp) || !dir.exists(runner_temp) ||
    !nzchar(library_dir) || !dir.exists(library_dir)) {
  stop("RUNNER_TEMP and the isolated R_LIBS_USER directory must exist.", call. = FALSE)
}
if (!startsWith(normalizePath(library_dir), paste0(normalizePath(runner_temp), "/"))) {
  stop("The CI library must be inside RUNNER_TEMP.", call. = FALSE)
}

script_dir <- dirname(normalizePath(
  sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[[1L]]),
  mustWork = TRUE
))
receipt <- file.path(runner_temp, "islet-ci-r", "duckdb-source-receipt.json")
Sys.setenv(
  ISLET_DUCKDB_LOCK = file.path(script_dir, "duckdb-lock.json"),
  ISLET_DUCKDB_LIBRARY = library_dir,
  ISLET_DUCKDB_RECEIPT = receipt
)
status <- system2(
  file.path(R.home("bin"), "Rscript"),
  shQuote(file.path(script_dir, "install-duckdb-source.R"))
)
if (!identical(status, 0L)) stop("Pinned DuckDB CI source installation failed.", call. = FALSE)

lock <- jsonlite::read_json(file.path(script_dir, "duckdb-lock.json"), simplifyVector = TRUE)
version <- lock$current$package_version
if (!requireNamespace("DBI", quietly = TRUE) ||
    !requireNamespace("duckdb", lib.loc = library_dir, quietly = TRUE) ||
    !identical(as.character(utils::packageVersion("duckdb", lib.loc = library_dir)), version)) {
  stop("DuckDB ", version, " must load from the verified isolated CI library.", call. = FALSE)
}
connection <- DBI::dbConnect(duckdb::duckdb(), dbdir = ":memory:")
on.exit(DBI::dbDisconnect(connection, shutdown = TRUE), add = TRUE)
if (!identical(DBI::dbGetQuery(connection, "SELECT 42::INTEGER AS answer")$answer, 42L)) {
  stop("The verified DuckDB source package failed its connection/query smoke check.", call. = FALSE)
}
message("Verified DuckDB ", version, " source installed; provenance recorded at ", receipt)
