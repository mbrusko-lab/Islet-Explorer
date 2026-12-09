#!/usr/bin/env Rscript
# Verify an Islet Explorer release before promotion.
# Usage: Rscript scripts/verify_release_data.R --root /path/to/release [--mode full|core] [--schema 1|5]
# --schema sets ISLET_DATA_SCHEMA for the check (the release's declared schema must equal it); without it
# the environment's value applies, as in the container.

`%||%` <- function(x, y) if (is.null(x)) y else x

parse_args <- function(args) {
  out <- list(mode = "full")
  i <- 1L
  while (i <= length(args)) {
    key <- sub("^--", "", args[[i]])
    i <- i + 1L
    if (i > length(args)) stop("Missing value for --", key, call. = FALSE)
    out[[gsub("-", "_", key, fixed = TRUE)]] <- args[[i]]
    i <- i + 1L
  }
  out
}

script_path <- function() {
  arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  normalizePath(if (length(arg)) sub("^--file=", "", arg[[1]])
                else "scripts/verify_release_data.R", mustWork = TRUE)
}

check_exported_csv_labels <- function(file, phenotypes, figure_classes, check_values) {
  columns <- names(data.table::fread(file, nrows = 0L))
  if (!"phenotype" %in% columns) stop("Missing public phenotype column in ", file, call. = FALSE)
  fields <- intersect(c("phenotype", "public_broad_class"), columns)
  cells <- data.table::fread(file, select = fields, colClasses = "character", na.strings = "")
  if (anyNA(cells$phenotype) || any(!nzchar(cells$phenotype)))
    stop("Missing required v33 phenotype in ", file, call. = FALSE)
  check_values(unique(cells$phenotype), phenotypes, file)
  if ("public_broad_class" %in% columns)
    check_values(unique(cells$public_broad_class), figure_classes, file)
}

# The endocrine object class rule (owner, 2026-12-07; app/shiny_app/R/object_class_rule.R): the release's object
# class table, Single census and object totals agree with the rule, as the app loader requires.
check_release_object_classes <- function(data_root, uniform, rule_file) {
  rules <- new.env(parent = globalenv())
  sys.source(rule_file, envir = rules)
  census_path <- file.path(data_root, "endocrine_objects_by_donor.csv")
  entry <- uniform$single_object_census
  if (!identical(entry$schema, rules$SINGLE_CENSUS_SCHEMA) || !identical(entry$file, basename(census_path)) ||
      !file.exists(census_path) ||
      !identical(entry$sha256, digest::digest(file = census_path, algo = "sha256", serialize = FALSE))) {
    stop("The Single object census is missing, differs from the release or predates the object class rule.",
         call. = FALSE)
  }
  census <- utils::read.csv(census_path, check.names = FALSE, stringsAsFactors = FALSE)
  ledger <- rules$read_object_classes(data_root, uniform)
  rules$check_object_classes(ledger, census, uniform)
  rules$check_v33_published_bands(data_root, ledger, check_area = TRUE)
  invisible(TRUE)
}

main <- function() {
  opts <- parse_args(commandArgs(trailingOnly = TRUE))
  if (is.null(opts$root)) stop("--root is required", call. = FALSE)
  data_root <<- normalizePath(opts$root, mustWork = TRUE)
  data_path <<- function(...) file.path(data_root, ...)
  Sys.setenv(ISLET_VERIFY_RELEASE_HASHES = opts$mode %||% "full")
  if (!is.null(opts$schema)) Sys.setenv(ISLET_DATA_SCHEMA = opts$schema)
  repo_root <- dirname(dirname(script_path()))
  source(file.path(repo_root, "app", "shiny_app", "R", "01_runtime_data_backend.R"),
         local = globalenv())
  manifest <- islet_validate_release(data_root)

  con <- islet_duckdb_connection()
  uniform_path <- file.path(data_root, "uniform_release.json")
  if (file.exists(uniform_path)) {
    uniform <- jsonlite::read_json(uniform_path, simplifyVector = TRUE)
    source(file.path(repo_root, "app/shiny_app/R/public_cell_labels.R"), local = TRUE)
    if (uses_current_cell_vocabulary(uniform)) {
      vocabulary_path <- file.path(repo_root, "app/shiny_app/config/v33_cell_labels.json")
      validate_v33_cell_labels(uniform, data_root, vocabulary_path)
      check_release_object_classes(data_root, uniform, file.path(repo_root, "app/shiny_app/R/object_class_rule.R"))
      figure_classes <- jsonlite::read_json(vocabulary_path, simplifyVector = TRUE)$figure_classes
      tissue <- list.files(file.path(data_root, "spatial/tissue"), pattern = "[.]parquet$", recursive = TRUE, full.names = TRUE)
      tables <- c(tissue, file.path(data_root, "spatial", c("cell_distance.parquet", "signed_distance_kde.parquet")))
      for (file in tables) {
        relation <- islet_parquet_relation(file, con)
        columns <- DBI::dbGetQuery(con, paste("DESCRIBE SELECT * FROM", relation))$column_name
        if (!"phenotype" %in% columns) stop("Missing public phenotype column in ", file, call. = FALSE)
        for (field in intersect(c("phenotype", "public_broad_class"), columns)) {
          values <- DBI::dbGetQuery(con, paste("SELECT DISTINCT", field, "FROM", relation))[[field]]
          approved <- if (field == "phenotype") uniform$labels else figure_classes
          # The signed-distance KDE uses assemble_uniform.safe() identifiers for lookup.
          if (field == "phenotype" && identical(basename(file), "signed_distance_kde.parquet"))
            approved <- gsub("/", "_", gsub("+", "plus", gsub(" ", "_", approved, fixed = TRUE), fixed = TRUE), fixed = TRUE)
          check_v33_export_column(values, approved, file)
        }
      }
      if (identical(opts$mode, "full")) {
        for (file in list.files(file.path(data_root, "cells"), pattern = "[.]csv$", full.names = TRUE)) {
          check_exported_csv_labels(file, uniform$labels, figure_classes, check_v33_export_column)
        }
      }
    }
  }
  for (name in names(manifest$artifacts)) {
    artifact <- manifest$artifacts[[name]]
    rel <- as.character(artifact$relative_path %||% "")
    expected <- artifact$row_count %||% NULL
    if (is.null(expected) || !grepl("[.]parquet$", rel)) next
    path <- .islet_artifact_path(data_root, rel)
    actual <- as.numeric(DBI::dbGetQuery(con, paste0(
      "SELECT count(*) AS n FROM ", islet_parquet_relation(path, con)
    ))$n[[1]])
    if (!identical(actual, as.numeric(expected))) {
      stop("Row-count mismatch for ", name, ": expected ", expected,
           ", read ", actual, call. = FALSE)
    }
  }
  islet_disconnect_backend()
  message("Verified release schema ", manifest$schema_version, " at ", data_root,
          " (hash mode: ", opts$mode, ")")
}

if (sys.nframe() == 0L) main()
