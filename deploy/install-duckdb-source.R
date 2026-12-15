#!/usr/bin/env Rscript

script_file <- function() {
  arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(arg)) return(normalizePath(sub("^--file=", "", arg[[1L]]), mustWork = TRUE))
  stop("Cannot resolve the DuckDB installer path.", call. = FALSE)
}

read_lock <- function(path) {
  lock <- jsonlite::read_json(path, simplifyVector = TRUE)
  if (!identical(lock$schema, "islet.duckdb_source_lock/1") ||
      !identical(lock$cve, "CVE-2026-111497") ||
      !is.list(lock$current)) {
    stop("Invalid DuckDB source lock.", call. = FALSE)
  }
  current <- lock$current
  required <- c("package", "package_version", "source_url", "source_sha256")
  if (!all(required %in% names(current)) ||
      !identical(current$package, "duckdb") ||
      !grepl("^[0-9]+[.][0-9]+[.][0-9]+$", current$package_version) ||
      !grepl("^https://", current$source_url) ||
      !grepl("^[0-9a-f]{64}$", current$source_sha256)) {
    stop("Invalid current DuckDB pin.", call. = FALSE)
  }
  current
}

install_duckdb_source <- function() {
  installer <- script_file()
  lock_path <- Sys.getenv("ISLET_DUCKDB_LOCK")
  if (!nzchar(lock_path)) lock_path <- file.path(dirname(installer), "duckdb-lock.json")
  lock_path <- normalizePath(lock_path, mustWork = TRUE)
  pin <- read_lock(lock_path)

  target_lib <- Sys.getenv("ISLET_DUCKDB_LIBRARY")
  if (!nzchar(target_lib)) target_lib <- .libPaths()[[1L]]
  dir.create(target_lib, recursive = TRUE, showWarnings = FALSE)
  if (file.access(target_lib, 2L) != 0L) {
    stop("DuckDB library is not writable: ", target_lib, call. = FALSE)
  }
  .libPaths(c(target_lib, setdiff(.libPaths(), target_lib)))

  installed <- utils::installed.packages(lib.loc = target_lib)
  receipt_path <- Sys.getenv("ISLET_DUCKDB_RECEIPT")
  force_source <- identical(tolower(Sys.getenv("ISLET_DUCKDB_FORCE_SOURCE", "0")), "1") ||
    nzchar(receipt_path)
  if ("duckdb" %in% rownames(installed)) {
    installed_version <- unname(installed["duckdb", "Version"])
    if (identical(installed_version, pin$package_version) && !force_source) {
      message("DuckDB ", installed_version, " already installed in ", target_lib)
    } else if (!identical(installed_version, pin$package_version)) {
      utils::remove.packages("duckdb", lib = target_lib)
    }
  }

  loaded_version <- if ("duckdb" %in% rownames(utils::installed.packages(lib.loc = target_lib))) {
    unname(utils::installed.packages(lib.loc = target_lib)["duckdb", "Version"])
  } else {
    NA_character_
  }
  if (force_source || !identical(loaded_version, pin$package_version)) {
    archive <- tempfile(pattern = paste0("duckdb-", pin$package_version, "-"), fileext = ".tar.gz")
    on.exit(unlink(archive), add = TRUE)
    options(timeout = max(300, getOption("timeout")))
    utils::download.file(pin$source_url, archive, mode = "wb", method = "libcurl", quiet = TRUE)
    actual_sha256 <- digest::digest(file = archive, algo = "sha256", serialize = FALSE)
    if (!identical(actual_sha256, pin$source_sha256)) {
      stop("DuckDB source SHA-256 mismatch; refusing to install.", call. = FALSE)
    }
    old_makeflags <- Sys.getenv("MAKEFLAGS", unset = NA_character_)
    old_prebuilt <- Sys.getenv("DUCKDB_R_PREBUILT_ARCHIVE", unset = NA_character_)
    old_system_lib <- Sys.getenv("DUCKDB_R_USE_SYSTEM_LIB", unset = NA_character_)
    build_jobs <- Sys.getenv("ISLET_DUCKDB_BUILD_JOBS", "2")
    if (!grepl("^[1-4]$", build_jobs)) {
      stop("ISLET_DUCKDB_BUILD_JOBS must be an integer from 1 to 4.", call. = FALSE)
    }
    Sys.setenv(MAKEFLAGS = paste0("-j", build_jobs))
    Sys.unsetenv("DUCKDB_R_PREBUILT_ARCHIVE")
    Sys.unsetenv("DUCKDB_R_USE_SYSTEM_LIB")
    tryCatch({
      status <- system2(
        file.path(R.home("bin"), "R"),
        c("CMD", "INSTALL", "--preclean", paste0("--library=", shQuote(target_lib)), shQuote(archive))
      )
      if (!identical(status, 0L)) stop("DuckDB source installation failed.", call. = FALSE)
    }, finally = {
      if (is.na(old_makeflags)) Sys.unsetenv("MAKEFLAGS") else Sys.setenv(MAKEFLAGS = old_makeflags)
      if (is.na(old_prebuilt)) Sys.unsetenv("DUCKDB_R_PREBUILT_ARCHIVE") else
        Sys.setenv(DUCKDB_R_PREBUILT_ARCHIVE = old_prebuilt)
      if (is.na(old_system_lib)) Sys.unsetenv("DUCKDB_R_USE_SYSTEM_LIB") else
        Sys.setenv(DUCKDB_R_USE_SYSTEM_LIB = old_system_lib)
    })
  }

  if (!requireNamespace("duckdb", lib.loc = target_lib, quietly = TRUE) ||
      !identical(as.character(utils::packageVersion("duckdb", lib.loc = target_lib)),
                 pin$package_version)) {
    stop("DuckDB did not install at the pinned version in ", target_lib, call. = FALSE)
  }

  if (nzchar(receipt_path)) {
    dir.create(dirname(receipt_path), recursive = TRUE, showWarnings = FALSE)
    receipt <- list(
      schema = "islet.duckdb_source/2",
      cve = "CVE-2026-111497",
      package = pin$package,
      package_version = pin$package_version,
      result = "source_verified",
      source_url = pin$source_url,
      source_sha256 = pin$source_sha256,
      lock_sha256 = digest::digest(file = lock_path, algo = "sha256", serialize = FALSE),
      installer_sha256 = digest::digest(file = installer, algo = "sha256", serialize = FALSE),
      library = normalizePath(target_lib, mustWork = TRUE)
    )
    jsonlite::write_json(receipt, receipt_path, auto_unbox = TRUE, pretty = TRUE)
    Sys.chmod(receipt_path, mode = "0444")
  }
  message("DuckDB ", pin$package_version, " verified in ", target_lib)
}

install_duckdb_source()
