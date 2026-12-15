#!/usr/bin/env Rscript
# Production-only dependency checks layered on top of the application's package
# manifest. Version/source changes are pinned in deploy/duckdb-lock.json.

build_dir <- "/opt/islet-explorer-build"
Sys.setenv(ISLET_SKIP_DUCKDB_SOURCE_INSTALL = "1")
source(file.path(build_dir, "install_shiny_deps.R"), local = new.env())

lock_path <- file.path(build_dir, "duckdb-lock.json")
lock <- jsonlite::read_json(lock_path, simplifyVector = TRUE)
if (!identical(lock$schema, "islet.duckdb_source_lock/1") ||
    !identical(lock$cve, "CVE-2026-111497") ||
    !is.list(lock$current)) {
  stop("Invalid DuckDB source lock.", call. = FALSE)
}
expected <- c(
  destiny = "3.22.0",
  duckdb = unname(lock$current$package_version)
)

repos <- getOption("repos")
if (is.null(repos) || !length(repos) || any(is.na(repos)) || any(repos == "@CRAN@")) {
  repos <- c(CRAN = "https://cloud.r-project.org")
}

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = repos)
}

# R 4.5 uses Bioconductor 3.21. Setting it explicitly prevents a future default
# release from silently changing the trajectory implementation.
if (as.character(BiocManager::version()) != "3.21") {
  BiocManager::install(version = "3.21", ask = FALSE, update = FALSE)
}
if (!requireNamespace("destiny", quietly = TRUE) ||
    as.character(utils::packageVersion("destiny")) != expected[["destiny"]]) {
  BiocManager::install("destiny", ask = FALSE, update = FALSE)
}

Sys.setenv(
  ISLET_DUCKDB_LOCK = lock_path,
  ISLET_DUCKDB_RECEIPT = file.path(build_dir, "duckdb-source.json")
)
status <- system2(
  file.path(R.home("bin"), "Rscript"),
  shQuote(file.path(build_dir, "install-duckdb-source.R"))
)
if (!identical(status, 0L)) stop("Pinned DuckDB source installation failed.", call. = FALSE)

actual <- vapply(names(expected), function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) return(NA_character_)
  as.character(utils::packageVersion(pkg))
}, character(1))

bad <- names(expected)[is.na(actual) | actual != expected]
if (length(bad)) {
  details <- paste(sprintf("%s expected=%s actual=%s", bad, expected[bad], actual[bad]), collapse = "; ")
  stop("Production R dependency pin mismatch: ", details)
}

message("Production R dependency pins verified: ",
        paste(sprintf("%s=%s", names(actual), actual), collapse = ", "))
