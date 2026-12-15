#!/usr/bin/env Rscript
# Real-data acceptance, without printing scientific rows, filenames or exceptions.
# Rscript data/generation/verify_release_parity.R --source-root data --image-root PATH \
#   --release-root PATH --output-prefix /restricted/evidence/release-parity
# Split release compatibility: also supply --app-commit FULL --data-commit FULL.
# Omit --release-root for a source preparation report (never a parity pass).
# Set RETICULATE_PYTHON to the approved interpreter before running this script.

`%||%` <- function(x, y) if (is.null(x)) y else x

PARITY_SUMMARY_KEYS <- list(
  core_area = c("Case ID", "Donor Status", "islet_key"),
  targets_all = c("Case ID", "Donor Status", "islet_key", "type", "class"),
  markers_all = c("Case ID", "Donor Status", "islet_key", "region_type", "marker"),
  comp = c("Case ID", "Donor Status", "islet_key"),
  combined_pairs = "stem"
)

parity_fail <- function(code) stop(structure(
  list(message = code, call = NULL), class = c("parity_failure", "error", "condition")
))

parity_column <- function(value) {
  if (is.factor(value)) return(as.character(value))
  # The H5AD bridge supplies one-dimensional R arrays. Parquet supplies plain
  # vectors; remove that storage-only attribute without changing any values.
  if (is.array(value)) {
    if (length(dim(value)) > 1L && any(dim(value)[-1L] != 1L)) {
      parity_fail("unsupported_array_column")
    }
    return(as.vector(value))
  }
  unname(value)
}

# DuckDB stores optional public identity and parent fields as SQL NULL. islet_name
# deliberately retains the empty string for tissue, and required labels remain strict.
parity_spatial_csv <- function(path, case_character = FALSE) {
  data <- data.table::fread(path, colClasses = if (case_character) c(case_id = "character") else NULL,
                            data.table = FALSE)
  optional <- c("assigned_core_uuid", "public_broad_class", "subtype", "broad_evidence_ref",
                "display_parent", "display_name", "evidence_ref", "rule_version")
  for (field in intersect(optional,names(data))) {
    value <- as.character(data[[field]])
    value[!is.na(value) & value == ""] <- NA_character_
    data[[field]] <- value
  }
  data
}

parity_compare_vectors <- function(expected, actual, exact = FALSE, tolerance = 1e-12) {
  expected <- parity_column(expected)
  actual <- parity_column(actual)
  if (length(expected) != length(actual)) parity_fail("length_mismatch")
  if (!identical(is.na(expected), is.na(actual))) parity_fail("missing_value_mismatch")
  numeric_pair <- is.numeric(expected) && is.numeric(actual)
  if (numeric_pair) {
    if (!identical(is.nan(expected), is.nan(actual))) parity_fail("nan_mismatch")
    keep <- !is.na(expected)
    expected <- as.numeric(expected[keep]); actual <- as.numeric(actual[keep])
    if (!identical(is.finite(expected), is.finite(actual))) parity_fail("nonfinite_mismatch")
    finite <- is.finite(expected)
    if (!identical(expected[!finite], actual[!finite])) parity_fail("infinity_mismatch")
    difference <- abs(expected[finite] - actual[finite])
    if (any(difference > if (exact) 0 else tolerance)) parity_fail("numeric_mismatch")
    return(if (length(difference)) max(difference) else 0)
  }
  if (!identical(unname(expected), unname(actual))) parity_fail("categorical_mismatch")
  0
}

parity_compare_frames <- function(expected, actual, keys, tolerance = 1e-12) {
  if (!is.data.frame(expected) || !is.data.frame(actual)) parity_fail("table_missing")
  if (!setequal(names(expected), names(actual))) parity_fail("column_mismatch")
  if (nrow(expected) != nrow(actual)) parity_fail("row_count_mismatch")
  if (!all(keys %in% names(expected))) parity_fail("stable_key_missing")
  actual <- actual[, names(expected), drop = FALSE]
  # All remaining columns break ties, preserving duplicate-row multiplicities.
  # Factor storage is an implementation detail; labels must match exactly.
  order_columns <- unique(c(keys, names(expected)))
  canonical <- function(frame) {
    frame[] <- lapply(frame, parity_column)
    if (!all(vapply(frame, is.atomic, logical(1)))) parity_fail("unsupported_column_type")
    frame[do.call(order, c(unname(frame[order_columns]), list(na.last = TRUE, method = "radix"))),
          , drop = FALSE]
  }
  expected <- canonical(expected); actual <- canonical(actual)
  rownames(expected) <- NULL; rownames(actual) <- NULL
  count_columns <- grep(paste0(
    "(^n$|^n_|^count$|count_|_count$|^cells_total$|^total_cells_|_pos$|_single$|",
    "^(Multi_Pos|Triple_Neg|Ins_any|Glu_any|Stt_any|binx)$)"), names(expected), value = TRUE)
  exact_columns <- unique(c(keys, count_columns))
  differences <- vapply(names(expected), function(column) {
    parity_compare_vectors(expected[[column]], actual[[column]],
                            exact = column %in% exact_columns, tolerance = tolerance)
  }, numeric(1))
  list(rows = nrow(expected), columns = ncol(expected), keys = as.list(keys),
       max_absolute_difference = if (length(differences)) max(differences) else 0)
}

# State flags are independent of phenotype and the protein embedding. Historical
# roots without this export contract remain historical; a declared state must
# survive every declared cell-level runtime export, including the full distance
# table rather than only its aggregate queries.
parity_cell_state_values <- function(frame, fields, nullable = FALSE) {
  if (!all(fields %in% names(frame))) parity_fail("cell_state_field_missing")
  if (nullable) {
    mask <- frame$qc_nucleus_eligible
    if (is.null(mask) || anyNA(mask) || !(is.logical(mask) || is.numeric(mask)) ||
        any(!mask %in% c(0, 1))) parity_fail("invalid_nuclear_eligibility")
    if ("Ki67_pos" %in% fields && any(!as.logical(mask) & !is.na(frame$Ki67_pos))) {
      parity_fail("ki67_without_usable_nucleus")
    }
  }
  for (field in fields) {
    value <- frame[[field]]
    if (!(is.numeric(value) || (nullable && all(is.na(value)))) || (!nullable && anyNA(value)) || any(!value[!is.na(value)] %in% c(0, 1))) {
      parity_fail("cell_state_not_binary")
    }
  }
  invisible(TRUE)
}

# The v33 state is defined only for physically eligible cells with callable
# nuclear signal. Source object files may repeat a cell across neighboring peri
# regions, so distinguish whole-donor cell counts from object memberships.
parity_ki67_v33 <- function(source_root, release_root, release_env, definition, native_reference = NULL) {
  expected_definition <- list(endpoint = "nuclear Ki67",
    callability = "edge_adjusted_nucleus_eligible and finite native Ki67 assay")
  if (!identical(names(definition), "Ki67_pos") ||
      !identical(definition$Ki67_pos$endpoint, expected_definition$endpoint) ||
      !identical(definition$Ki67_pos$callability, expected_definition$callability)) {
    parity_fail("cell_state_contract_invalid")
  }
  packed <- file.path(release_root, "uniform_release.json")
  if (!file.exists(packed) || !identical(jsonlite::read_json(packed, simplifyVector = TRUE)$cell_states,
                                         definition)) parity_fail("cell_state_contract_mismatch")
  physical <- "edge_adjusted_physical_eligible"
  nuclear <- "edge_adjusted_nucleus_eligible"
  fields <- c("cell_uuid", physical, nuclear, "Ki67_pos")
  state <- function(frame) {
    if (!all(fields %in% names(frame))) parity_fail("cell_state_field_missing")
    for (field in c(physical, nuclear)) {
      x <- frame[[field]]
      if (!(is.logical(x) || is.numeric(x)) || anyNA(x) || any(!x %in% c(0, 1))) {
        parity_fail("cell_state_eligibility_invalid")
      }
      frame[[field]] <- as.logical(x)
    }
    x <- frame$Ki67_pos
    # CSV readers infer logical for a column comprising only empty values.
    if (is.logical(x) && all(is.na(x))) x <- as.integer(x)
    if (!is.numeric(x) || any(is.nan(x)) || any(!is.na(x) & !x %in% c(0, 1))) {
      parity_fail("cell_state_not_binary")
    }
    if (any(!frame[[physical]]) || any(!frame[[nuclear]] & !is.na(x))) {
      parity_fail("cell_state_ineligible_call")
    }
    frame$Ki67_pos <- as.integer(x)
    frame
  }
  rows <- function(frame) {
    x <- frame$Ki67_pos
    list(physical = length(x), nuclear_eligible = sum(frame[[nuclear]]), callable = sum(!is.na(x)),
         positive = sum(x == 1L, na.rm = TRUE), unavailable = sum(is.na(x)))
  }
  # Index once per donor. Every object member must retain the donor's own
  # nuclear eligibility and state, including shared cells with unavailable calls.
  against <- function(query, reference) {
    if (!nrow(query)) return(invisible(TRUE))
    ix <- reference[data.table::data.table(cell_uuid = query$cell_uuid), on = "cell_uuid", which = TRUE]
    if (length(ix) != nrow(query) || anyNA(ix)) parity_fail("cell_state_uuid_mismatch")
    for (f in fields[-1L]) parity_compare_vectors(reference[[f]][ix], query[[f]], exact = TRUE)
  }
  read_csv <- function(path, columns) {
    data.table::fread(path, select = columns, data.table = FALSE, showProgress = FALSE,
      colClasses = if ("case_id" %in% columns) c(case_id = "character") else NULL)
  }
  distance_fields <- c("case_id", fields)
  expected <- state(read_csv(file.path(source_root, "cell_distance.csv"), distance_fields))
  actual <- state(release_env$islet_read_parquet(file.path(release_root, "spatial", "cell_distance.parquet"),
                                                columns = distance_fields))
  expected$case_id <- as.character(expected$case_id)
  actual$case_id <- as.character(actual$case_id)
  if (anyNA(expected$cell_uuid) || anyDuplicated(expected[c("case_id","cell_uuid")])) {
    parity_fail("cell_state_uuid_mismatch")
  }
  parity_compare_frames(expected, actual, c("case_id", "cell_uuid"))
  distance_n <- nrow(expected)
  references <- split(data.table::as.data.table(expected), by = "case_id", keep.by = FALSE)
  rm(expected, actual)
  donors <- sort(list.files(file.path(source_root, "donors"), pattern = "[.]csv$", full.names = TRUE))
  objects <- sort(list.files(file.path(source_root, "cells"), pattern = "[.]csv$", full.names = TRUE))
  if (!length(donors) || !length(objects) || !setequal(names(references), tools::file_path_sans_ext(basename(donors)))) {
    parity_fail("cell_state_export_missing")
  }
  census <- list()
  for (file in donors) {
    donor <- tools::file_path_sans_ext(basename(file))
    ref <- references[[donor]]
    data.table::setkeyv(ref, "cell_uuid")
    source <- state(read_csv(file, fields))
    released <- state(release_env$islet_read_parquet(file.path(release_root, "spatial", "tissue",
      paste0("case_id=", donor), paste0(donor, ".parquet")), columns = fields))
    if (nrow(source) != nrow(ref) || anyNA(source$cell_uuid) || anyDuplicated(source$cell_uuid)) {
      parity_fail("cell_state_uuid_mismatch")
    }
    against(source, ref)
    parity_compare_frames(source, released, "cell_uuid")
    if (!is.null(native_reference)) {
      native <- state(native_reference(donor))
      if (nrow(native) != nrow(ref) || anyNA(native$cell_uuid) || anyDuplicated(native$cell_uuid)) {
        parity_fail("cell_state_uuid_mismatch")
      }
      against(native, ref)
    }
    census[[donor]] <- rows(released)
  }
  object_rows <- 0L
  membership <- list()
  object_fields <- c(fields, "cell_region")
  for (file in objects) {
    donor <- sub("_.*", "", basename(file))
    ref <- references[[donor]]
    if (is.null(ref)) parity_fail("cell_state_uuid_mismatch")
    source <- state(read_csv(file, object_fields))
    released <- state(read_csv(file.path(release_root, "cells", basename(file)), object_fields))
    if (anyDuplicated(source[c("cell_uuid", "cell_region")])) parity_fail("cell_state_uuid_mismatch")
    against(source, ref)
    parity_compare_frames(source, released, c("cell_uuid", "cell_region"))
    for (region in unique(released$cell_region)) {
      values <- unlist(rows(released[released$cell_region == region, , drop = FALSE]))
      if (is.null(membership[[region]])) membership[[region]] <- values * 0L
      membership[[region]] <- membership[[region]] + values
    }
    object_rows <- object_rows + nrow(released)
  }
  list(applicable = TRUE, fields = list("Ki67_pos"), distance_rows = distance_n,
       donor_files = length(donors), donor_rows = sum(vapply(census, function(x) x$physical, integer(1))),
       object_files = length(objects), object_rows = object_rows, donors = census,
       membership_counts = lapply(membership, as.list), native_assay_checked = !is.null(native_reference))
}

parity_cell_states <- function(source_root, release_root, release_env, native_reference = NULL) {
  path <- file.path(source_root, "uniform_release.json")
  if (!file.exists(path)) return(list(applicable = FALSE))
  metadata <- jsonlite::read_json(path, simplifyVector = TRUE)
  contract <- metadata$cell_states
  if (identical(metadata$review_schema, "uniform.terminal_typing/33")) {
    return(parity_ki67_v33(source_root, release_root, release_env, contract, native_reference))
  }
  if (is.null(contract)) return(list(applicable = FALSE))
  nullable <- identical(contract$schema, "uniform.cell_states/2")
  if ((!nullable && !identical(contract$schema, "uniform.cell_states/1")) ||
      !identical(contract$identity_and_embedding_inputs, FALSE)) {
    parity_fail("cell_state_contract_invalid")
  }
  fields <- names(contract$flags)
  export_fields <- c(fields, if (nullable) "qc_nucleus_eligible")
  if (!length(fields) || anyNA(fields) || anyDuplicated(fields)) parity_fail("cell_state_contract_invalid")
  for (field in fields) {
    flag <- contract$flags[[field]]
    if (!identical(flag$role, "state") || !identical(field, paste0(flag$marker, "_pos")) ||
        !identical(as.numeric(flag$values), c(0, 1)) || !length(flag$by_image)) {
      parity_fail("cell_state_contract_invalid")
    }
  }
  # These keys also retain duplicate-row multiplicity; _pos columns are exact
  # count fields in parity_compare_frames, irrespective of numeric storage type.
  keys <- c("case_id", "donor_status", "cell_region", "phenotype")
  # Preserve distance associations and duplicate multiplicities through the
  # canonical sort, but compare CSV-parser floating values at the established
  # tolerance. Only categorical keys and the binary state are exact.
  columns <- c(keys, "signed_dist", export_fields)
  expected <- data.table::fread(file.path(source_root, "cell_distance.csv"),
    select = columns, colClasses = c(case_id = "character"), data.table = FALSE)
  actual <- release_env$islet_read_parquet(file.path(release_root, "spatial", "cell_distance.parquet"),
                                          columns = columns)
  parity_cell_state_values(expected, fields, nullable)
  parity_cell_state_values(actual, fields, nullable)
  distance <- parity_compare_frames(expected, actual, keys)

  donors <- sort(list.files(file.path(source_root, "donors"), pattern = "[.]csv$", full.names = TRUE))
  objects <- sort(list.files(file.path(source_root, "cells"), pattern = "[.]csv$", full.names = TRUE))
  if (!length(donors) || !length(objects)) parity_fail("cell_state_export_missing")
  donor_rows <- 0L; object_rows <- 0L
  for (file in donors) {
    donor <- sub("[.]csv$", "", basename(file))
    expected <- data.table::fread(file, select = export_fields, data.table = FALSE)
    actual <- release_env$islet_read_parquet(file.path(release_root, "spatial", "tissue",
      paste0("case_id=", donor), paste0(donor, ".parquet")), columns = export_fields)
    parity_cell_state_values(expected, fields, nullable)
    parity_cell_state_values(actual, fields, nullable)
    # The complete donor table comparison separately checks row associations.
    parity_compare_frames(expected, actual, export_fields)
    donor_rows <- donor_rows + nrow(expected)
  }
  for (file in objects) {
    expected <- data.table::fread(file, select = export_fields, data.table = FALSE)
    actual <- data.table::fread(file.path(release_root, "cells", basename(file)),
                                select = export_fields, data.table = FALSE)
    parity_cell_state_values(expected, fields, nullable)
    parity_cell_state_values(actual, fields, nullable)
    for (field in export_fields) parity_compare_vectors(expected[[field]], actual[[field]], exact = TRUE)
    object_rows <- object_rows + nrow(expected)
  }
  list(applicable = TRUE, fields = as.list(fields), distance_rows = distance$rows,
       donor_files = length(donors), donor_rows = donor_rows,
       object_files = length(objects), object_rows = object_rows)
}

# The builder's own file lists and digests (passthrough files by schema, the image bundle with its
# resolved sidecars, the JSON form of the embedding metadata), so the check cannot drift from the build.
parity_builder <- function(repo) {
  env <- new.env(parent = globalenv())
  sys.source(file.path(repo, "data", "generation", "build_release_data.R"), envir = env)
  # Use the same byte-for-byte SHA-256 check for large source files without
  # the much slower R digest implementation; small files keep the R path.
  env$sha256_file <- parity_hash
  env
}

parity_runtime <- function(repo, root) {
  env <- new.env(parent = globalenv())
  env$data_root <- root
  env$data_path <- function(...) file.path(root, ...)
  env$master_path <- env$data_path("master_results.xlsx")
  env$h5ad_path <- env$data_path("islet_explorer.h5ad")
  env$project_root <- repo
  # Read only the canonical phenotype policy, the pixel constant and the definitions prep_data() needs for the
  # phenotype group aggregates (app commit 82ce23e), without running the UI/credential/package startup code in
  # 00_globals.R.
  policy_names <- c("PHENOTYPE_RETIRED", "phenotype_keep", "phenotype_is_kept", "phenotype_retired",
                    "phenotype_is_conflict", "phenotype_filter_conflict_columns", "phenotype_partition_labels",
                    "phenotype_filter_rows", "PIXEL_SIZE_UM",
                    "ISLET_EXCLUDED_DONORS", "islet_canonical_donor_id", "islet_excluded_donors_in",
                    # Resolved 2026-11 component exports retain mutually exclusive Unclassified leaves.
                    # Load the same projection/metric-collapse definitions used by prep_data(), so parity
                    # compares the new canonical aggregate values instead of failing on an unknown helper.
                    "UNCLASSIFIED_KEYS", "UNCLASSIFIED_PARENT", "UNCLASSIFIED_RAW_TO_KEY",
                    "unclassified_collapse", "unclassified_collapse_comp",
                    "phenotype_is_unclassified", "phenotype_selectable",
                    "MACROPHAGE_LABEL_PATTERN", "MACROPHAGE_KEY_PATTERN", "is_macrophage_label",
                    "root_phenotype_labels", "root_has_marker_profile_labels", "TOP_MARKER_BASE",
                    "CD45_RULE_LABEL", "CD45_TOP_MARKER_LABEL", "root_has_top_marker_labels",
                    "root_cd45_is_rule_label", "top_marker_labels", "PHENOTYPE_GROUP_AGGREGATES",
                    "phenotype_group", "is_phenotype_aggregate", "phenotype_aggregate_members",
                    "phenotype_aggregates_for", "add_phenotype_aggregate_columns",
                    # drilldown_helpers.R builds its palettes at load time with the macrophage-profile and
                    # top-marker families (app commits 82ce23e-270d000)
                    "MACROPHAGE_LABELS", "MACROPHAGE_MARKERS", "macrophage_profile", "macrophage_collapse",
                    "TOP_MARKER_LABELS")
  expressions <- parse(file.path(repo, "pubapp", "R", "00_globals.R"))
  for (expr in expressions) {
    if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
        is.symbol(expr[[2]]) && as.character(expr[[2]]) %in% policy_names) eval(expr, env)
  }
  if (!all(vapply(policy_names, exists, logical(1), envir = env, inherits = FALSE))) {
    parity_fail("runtime_policy_missing")
  }
  # The app files after the definitions: drilldown_helpers.R uses some of them while it loads.
  for (file in c("00_audit.R", "utils_safe_join.R", "01_runtime_data_backend.R",
                  "macrophage_reportability.R", "data_loading.R", "drilldown_helpers.R")) {
    sys.source(file.path(repo, "pubapp", "R", file), envir = env)
  }
  # The release runtime still supplies tree ordering and comparison; only the
  # per-file SHA-256 implementation changes for large files in this validator.
  env$.islet_sha256_file <- parity_hash
  env$SF_AVAILABLE <- TRUE
  sys.source(file.path(repo, "pubapp", "R", "spatial_helpers.R"), envir = env)
  env
}

parity_hash <- function(path) {
  size <- file.info(path)$size
  sha256sum <- if (length(size) == 1L && is.finite(size) && size >= 64 * 1024^2)
    Sys.which("sha256sum") else ""
  if (!nzchar(sha256sum)) return(digest::digest(file = path, algo = "sha256", serialize = FALSE))
  result <- suppressWarnings(system2(sha256sum, c("--", shQuote(path)), stdout = TRUE, stderr = TRUE))
  status <- attr(result, "status")
  if ((!is.null(status) && status != 0L) || length(result) != 1L) {
    stop("Could not hash large parity input with sha256sum.", call. = FALSE)
  }
  # GNU sha256sum prefixes a backslash if it had to escape a file name.
  line <- if (startsWith(result[[1]], "\\")) substring(result[[1]], 2L) else result[[1]]
  if (!grepl("^[0-9a-f]{64} [ *]", line)) stop("Invalid sha256sum output.", call. = FALSE)
  substr(line, 1L, 64L)
}

parity_read_stored_parquet <- function(env, path) {
  # Compare stored CSV-derived columns, excluding case_id synthesized by
  # DuckDB from the Hive-style directory name. Runtime queries are tested
  # separately through the unchanged application readers.
  con <- env$islet_duckdb_connection()
  DBI::dbGetQuery(con, paste0("SELECT * FROM read_parquet(",
    env$islet_sql_string(normalizePath(path, mustWork = TRUE), con),
    ", hive_partitioning=false)"))
}

parity_tree <- function(root, env) env$.islet_sha256_tree(normalizePath(root, mustWork = TRUE))

parity_query_result <- function(expected, actual, kind) {
  if (is.null(expected) || is.null(actual)) {
    if (!is.null(expected) || !is.null(actual)) parity_fail("query_availability_mismatch")
    return(list(rows = 0L, empty = TRUE))
  }
  keys <- if (kind == "hist") c("donor_status", "binx") else c("donor_status", "binx", "item")
  result <- parity_compare_frames(expected[[kind]], actual[[kind]], keys)
  for (field in intersect(c("lo", "hi", "bw"), names(expected))) {
    parity_compare_vectors(expected[[field]], actual[[field]])
  }
  if (!identical(expected$norm, actual$norm)) parity_fail("query_normalization_mismatch")
  result
}

# Explicit split identities permit any committed application revision to be
# tested against an independently produced data release. They change provenance
# checks only: all scientific comparisons and byte hashes below still run.
parity_split_identity_requested <- function(options) {
  app <- options$app_commit
  data <- options$data_commit
  if (xor(is.null(app), is.null(data))) parity_fail("split_commit_pair_required")
  if (is.null(app)) return(FALSE)
  valid <- function(value) is.character(value) && length(value) == 1L &&
    !is.na(value) && grepl("^[0-9a-f]{40}$", value)
  if (!valid(app) || !valid(data)) parity_fail("invalid_explicit_commit")
  if (is.null(options$release_root)) parity_fail("split_release_root_required")
  TRUE
}

parity_source_identity <- function(options, validator_commit, validator_dirty,
                                   manifest, legacy_changed = character()) {
  split <- parity_split_identity_requested(options)
  if (split) {
    if (!identical(options$app_commit, validator_commit)) parity_fail("app_commit_mismatch")
    if (!identical(options$data_commit, manifest$git_commit)) parity_fail("data_commit_mismatch")
  } else if (!identical(manifest$git_commit, validator_commit) &&
             !identical(legacy_changed, "data/generation/verify_release_parity.R")) {
    # Preserve the historical verifier-only correction exception.
    parity_fail("source_commit_mismatch")
  }
  if (!identical(manifest$git_dirty, FALSE) || isTRUE(validator_dirty) ||
      (split && !identical(validator_dirty, FALSE))) {
    parity_fail("uncommitted_source_changes")
  }
  list(identity_mode = if (split) "independent_app_data" else "legacy",
       app_git_commit = validator_commit, validator_git_commit = validator_commit,
       data_producer_git_commit = manifest$git_commit,
       source_commit_matches = TRUE, source_worktree_clean = TRUE)
}

parity_producer_prepared <- function(repo, commit, source_root) {
  if (!is.character(commit) || length(commit) != 1L || is.na(commit) ||
      !grepl("^[0-9a-f]{40}$", commit)) parity_fail("invalid_producer_commit")
  # Read the exact producer's committed factory: current policy definitions may
  # require helpers that did not exist when these Parquets were produced.
  # Neither the current dirty worktree nor the historical script's main runs.
  stage <- tempfile("parity-producer-")
  dir.create(stage)
  on.exit(unlink(stage, recursive = TRUE, force = TRUE), add = TRUE)
  archive <- file.path(stage, "source.tar")
  flat_layout <- identical(suppressWarnings(system2(
    "git", c("-C", shQuote(repo), "cat-file", "-e", paste0(commit, ":pubapp/app.R")),
    stdout = FALSE, stderr = FALSE)), 0L)
  source_roots <- if (flat_layout) c("pubapp", "data/generation") else c("app", "scripts")
  status <- suppressWarnings(system2("git", c("-C", shQuote(repo), "archive", "--format=tar",
    paste0("--output=", shQuote(archive)), commit, source_roots), stdout = FALSE, stderr = FALSE))
  if (!identical(status, 0L)) parity_fail("producer_export_failed")
  if (!identical(utils::untar(archive, exdir = stage), 0L)) parity_fail("producer_export_failed")
  unlink(archive)
  verifier <- if (flat_layout) {
    file.path(stage, "data", "generation", "verify_release_parity.R")
  } else {
    file.path(stage, "scripts", "verify_release_parity.R")
  }
  if (!file.exists(verifier)) parity_fail("producer_factory_missing")
  factory <- new.env(parent = globalenv())
  sys.source(verifier, envir = factory)
  if (!exists("parity_runtime", envir = factory, inherits = FALSE) ||
      !is.function(factory$parity_runtime)) parity_fail("producer_factory_missing")
  env <- factory$parity_runtime(stage, source_root)
  required <- c("load_master_h5ad", "prep_data", "islet_disconnect_backend")
  if (!is.environment(env) || !all(vapply(required, function(name) {
      exists(name, envir = env, inherits = FALSE) && is.function(env[[name]])
    }, logical(1)))) parity_fail("producer_factory_incompatible")
  on.exit(env$islet_disconnect_backend(), add = TRUE, after = FALSE)
  master <- env$load_master_h5ad(env$h5ad_path)
  if (is.null(master)) parity_fail("producer_h5ad_preparation_failed")
  list(prepared = env$prep_data(master), producer_commit = commit,
       producer_factory_sha256 = parity_hash(verifier))
}

parity_served_prepared <- function(env, root, mode) {
  if (!mode %in% c("development", "production")) parity_fail("invalid_runtime_mode")
  previous <- Sys.getenv("ISLET_RUNTIME_MODE", unset = NA_character_)
  on.exit(if (is.na(previous)) Sys.unsetenv("ISLET_RUNTIME_MODE") else
    Sys.setenv(ISLET_RUNTIME_MODE = previous), add = TRUE)
  Sys.setenv(ISLET_RUNTIME_MODE = mode)
  # Exercise the application entrypoint, including its donor exclusions,
  # presentation taxonomy, aggregates, and paired metric reconstruction.
  env$load_shared_prepared_data(root)
}

# Each independent R process creates its own data reader and database connection.
parity_spatial_job <- function(job, source, release, statuses) {
  if (job$kind=="histogram") {
    expected <- source$.query_cell_distance_hist_memory(job$mode, job$items, statuses, job$norm, 120L, job$distance)
    observed <- release$.query_cell_distance_hist_duckdb(job$mode, job$items, statuses, job$norm, 120L, job$distance)
    kind <- "hist"
  } else {
    expected <- source$.query_cell_distance_composition_memory(job$mode, job$items, statuses, job$norm, job$distance)
    observed <- release$.query_cell_distance_composition_duckdb(job$mode, job$items, statuses, job$norm, job$distance)
    kind <- "comp"
  }
  parity_query_result(expected,observed,kind)$rows
}

parity_spatial_batch <- function(jobs, source, release, statuses) {
  lapply(jobs,function(job) {
    tryCatch(list(id=job$id, rows=parity_spatial_job(job,source,release,statuses)),
             error=function(e)list(id=job$id,error=conditionMessage(e)))
  })
}

parity_spatial_groups <- function(modes, distances, statuses, workers, repo, source_root, release_root,
                                  source_env, release_env) {
  jobs <- list()
  for (mode in names(modes)) {
    items <- modes[[mode]]
    items <- items[!is.na(items) & nzchar(items)]
    for (norm in c("prop","count")) for (dist in distances) {
      for (item in c("__all__",items)) {
        id <- length(jobs)+1L
        jobs[[id]] <- list(id=id,kind="histogram",mode=mode,items=item,norm=norm,distance=dist)
      }
      id <- length(jobs)+1L
      jobs[[id]] <- list(id=id,kind="composition",mode=mode,items=items,norm=norm,distance=dist)
    }
  }
  if (workers==1L) {
    results <- parity_spatial_batch(jobs,source_env,release_env,statuses)
  } else {
    dir <- tempfile("spatial-parity-")
    dir.create(dir)
    on.exit(unlink(dir,recursive=TRUE),add=TRUE)
    groups <- split(jobs,rep(seq_len(min(workers,length(jobs))),length.out=length(jobs)))
    processes <- list()
    on.exit(for (process in processes) if (process$is_alive()) process$kill(),add=TRUE)
    for (i in seq_along(groups)) {
      path <- file.path(dir,paste0(i,".rds"))
      saveRDS(list(jobs=groups[[i]],statuses=statuses,source=source_root,release=release_root,repo=repo),path)
      processes[[i]] <- processx::process$new(file.path(R.home("bin"),"Rscript"),
        c(file.path(repo,"data","generation","verify_release_parity.R"),"--spatial-batch",path),
        stdout=paste0(path,".log"),stderr="2>&1")
    }
    results <- list()
    for (i in seq_along(processes)) {
      process <- processes[[i]]
      process$wait()
      path <- file.path(dir,paste0(i,".rds"))
      if (process$get_exit_status()!=0L) stop(paste(readLines(paste0(path,".log"),warn=FALSE),collapse="\n"))
      results <- c(results,readRDS(paste0(path,".result")))
    }
  }
  ids <- vapply(results,function(x)x$id,integer(1))
  if (!identical(sort(ids),seq_along(jobs))) parity_fail("spatial_query_coverage_mismatch")
  results <- results[order(ids)]
  checks <- list()
  for (mode in names(modes)) for (norm in c("prop","count")) for (kind in c("histogram","composition")) {
    selected <- vapply(jobs,function(job)job$mode==mode && job$norm==norm && job$kind==kind,logical(1))
    rows <- results[selected]
    failures <- vapply(rows,function(row)!is.null(row$error),logical(1))
    name <- paste("spatial",kind,mode,norm,sep="_")
    if (any(failures)) { checks[[name]] <- list(error=rows[failures][[1L]]$error); next }
    checks[[name]] <- list(distances=length(distances),rows=sum(vapply(rows,function(r)as.numeric(r$rows),numeric(1))))
    if (kind=="histogram") checks[[name]]$selections <- length(rows)/length(distances)
  }
  checks
}

parity_spatial_worker <- function(path) {
  suppressPackageStartupMessages({library(dplyr);library(tidyr);library(readxl)})
  data.table::setDTthreads(2L)
  config <- readRDS(path)
  source <- parity_runtime(config$repo,config$source)
  release <- parity_runtime(config$repo,config$release)
  on.exit(release$islet_disconnect_backend(),add=TRUE)
  saveRDS(parity_spatial_batch(config$jobs,source,release,config$statuses),paste0(path,".result"))
}

parity_run <- function(options, repo) {
  split_identity <- parity_split_identity_requested(options)
  source_root <- normalizePath(options$source_root %||% file.path(repo, "data"), mustWork = TRUE)
  release_root <- if (!is.null(options$release_root)) {
    normalizePath(options$release_root, mustWork = TRUE)
  } else NULL
  image_root <- normalizePath(options$image_root %||%
    file.path(repo, "pubapp", "www", "local_images"), mustWork = TRUE)
  report <- list(schema_version = 1L, created_at_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
                 mode = if (is.null(release_root)) "source_only" else "release_comparison",
                 numeric_absolute_tolerance = 1e-12, categorical_count_na_parity = "exact",
                 identity = list(), summaries = list(), checks = list())
  record <- function(name, expr) {
    message("[parity] ", name, " started")
    result <- tryCatch(suppressWarnings(suppressMessages(force(expr))), error = identity)
    failed <- inherits(result, "error")
    report$checks[[length(report$checks) + 1L]] <<- list(
      check = name, status = if (failed) "failed" else "passed",
      details = if (failed) list(error_code = if (inherits(result, "parity_failure")) {
        conditionMessage(result)
      } else "check_execution_failed") else result)
    message("[parity] ", name, if (failed) " failed" else " passed")
    if (failed) NULL else result
  }
  report$identity$git_commit <- unname(system2("git", c("-C", shQuote(repo), "rev-parse", "HEAD"),
                                             stdout = TRUE, stderr = FALSE)[[1]])
  report$identity$git_dirty <- length(system2("git", c("-C", shQuote(repo), "status", "--porcelain"),
                                              stdout = TRUE, stderr = FALSE)) > 0L
  report$identity$canonical_h5ad_sha256 <- parity_hash(file.path(source_root, "islet_explorer.h5ad"))
  report$identity$donor_metadata_sha256 <- parity_hash(file.path(source_root, "donor_metadata.csv"))
  source_env <- parity_runtime(repo, source_root)
  on.exit(source_env$islet_disconnect_backend(), add = TRUE)
  prepared <- record("canonical_h5ad_preparation", {
    master <- source_env$load_master_h5ad(source_env$h5ad_path)
    if (is.null(master)) parity_fail("h5ad_preparation_failed")
    source_env$prep_data(master)
  })
  # Prepared scientific frames are never serialized to evidence.
  if (!is.null(prepared)) {
    report$checks[[length(report$checks)]]$details <- list(tables = length(prepared))
    report$summaries <- lapply(prepared, function(frame) list(
      rows = nrow(frame), fields = as.list(names(frame)),
      column_types = as.list(vapply(frame, function(x) paste(class(x), collapse = "/"), character(1)))))
  }
  if (is.null(release_root) || is.null(prepared)) {
    report$status <- if (is.null(prepared)) "failed" else "source_prepared_release_pending"
    return(report)
  }

  release_env <- parity_runtime(repo, release_root)
  on.exit(release_env$islet_disconnect_backend(), add = TRUE)
  report$identity$release_manifest_sha256 <- parity_hash(file.path(release_root, "manifest.json"))
  manifest <- record("release_manifest_and_full_hashes", {
    value <- release_env$islet_read_manifest(release_root)
    # The runtime validates a release against ISLET_DATA_SCHEMA; here the release's declared schema is the
    # one under test (the builder has already refused the wrong schema for the root, and the runtime
    # refuses an id it does not know).
    Sys.setenv(ISLET_DATA_SCHEMA = as.character(value$schema_version %||% ""))
    release_env$islet_validate_release(release_root)
    release_env$islet_verify_release_hashes(value, release_root, mode = "full")
    value
  })
  if (!is.null(manifest)) {
    report$checks[[length(report$checks)]]$details <- list(artifacts = length(manifest$artifacts))
    report$identity$release_git_commit <- manifest$git_commit
    report$identity$release_schema <- manifest$schema_version
    report$identity$canonical_sources_manifest_sha256 <- digest::digest(
      jsonlite::toJSON(manifest$canonical_sources, auto_unbox = TRUE, digits = 16),
      algo = "sha256", serialize = FALSE)
    record("release_source_identity", {
      validator_commit <- report$identity$git_commit
      changed <- character()
      if (!split_identity && !identical(manifest$git_commit, validator_commit)) {
        # A validator-only correction can be checked against the unchanged
        # producer release without rebuilding application/data artifacts. The
        # exception is intentionally limited to this verifier's own file.
        changed <- system2("git", c("-C", shQuote(repo), "diff", "--name-only",
                                   paste0(manifest$git_commit, "..", validator_commit)),
                          stdout = TRUE, stderr = FALSE)
      }
      source_identity <- parity_source_identity(options, validator_commit,
        report$identity$git_dirty, manifest, legacy_changed = changed)
      report$identity$validator_git_commit <- validator_commit
      if (split_identity) {
        report$identity$identity_mode <- source_identity$identity_mode
        report$identity$app_git_commit <- source_identity$app_git_commit
        report$identity$data_producer_git_commit <- source_identity$data_producer_git_commit
      } else {
        # Keep historical report consumers' source-commit semantics unchanged.
        report$identity$git_commit <- manifest$git_commit
      }
      if (split_identity) source_identity else
        list(source_commit_matches = TRUE, source_worktree_clean = TRUE)
    })
    record("canonical_source_hashes", {
      for (item in manifest$canonical_sources) {
        path <- release_env$.islet_artifact_path(source_root, item$path)
        if (!identical(parity_hash(path), item$sha256)) parity_fail("source_hash_mismatch")
      }
      list(files = length(manifest$canonical_sources))
    })
  }
  raw_prepared <- prepared
  if (split_identity) {
    producer <- record("producer_h5ad_preparation", {
      if (is.null(manifest)) parity_fail("verified_manifest_required")
      parity_producer_prepared(repo, manifest$git_commit, source_root)
    })
    if (is.null(producer)) {
      raw_prepared <- NULL
    } else {
      # Never serialize prepared scientific frames into the evidence report.
      report$checks[[length(report$checks)]]$details <- list(
        tables = length(producer$prepared), producer_commit = producer$producer_commit,
        producer_factory_sha256 = producer$producer_factory_sha256)
      raw_prepared <- producer$prepared
    }
  }
  for (name in names(PARITY_SUMMARY_KEYS)) {
    record(paste0("summary_", name), {
      if (is.null(raw_prepared)) parity_fail("producer_preparation_required")
      actual <- release_env$islet_read_parquet(file.path(release_root,
        release_env$ISLET_SUMMARY_ARTIFACTS[[name]]))
      parity_compare_frames(raw_prepared[[name]], actual, PARITY_SUMMARY_KEYS[[name]])
    })
  }
  if (split_identity) {
    served <- record("candidate_shared_preparation", {
      list(source = parity_served_prepared(source_env, source_root, "development"),
           release = parity_served_prepared(release_env, release_root, "production"))
    })
    if (!is.null(served)) report$checks[[length(report$checks)]]$details <- list(
      source_tables = length(served$source), release_tables = length(served$release))
    for (name in names(PARITY_SUMMARY_KEYS)) {
      record(paste0("served_summary_", name), {
        if (is.null(served)) parity_fail("candidate_preparation_required")
        parity_compare_frames(served$source[[name]], served$release[[name]], PARITY_SUMMARY_KEYS[[name]])
      })
    }
  }
  builder <- parity_builder(repo)
  schema <- as.character(manifest$schema_version %||% "")
  record("endocrine_group_definition", {
    builder$validate_release_label_groups(source_root, source_env$phenotype_aggregate_members)
  })
  record("passthrough_files_and_trees", {
    if (is.null(manifest)) parity_fail("verified_manifest_required")
    spec <- builder$release_passthrough_files(schema, source_root)
    files <- c(spec$required, spec$optional[file.exists(file.path(source_root, spec$optional))])
    for (name in files) {
      if (!identical(parity_hash(file.path(source_root, name)),
                     parity_hash(file.path(release_root, name)))) parity_fail("passthrough_hash_mismatch")
    }
    # The release trees were read in full above. Compare their verified digests
    # with the current source trees without re-reading the 100+ GiB image copy.
    # The image digest is taken over the bundle the builder materializes: the
    # source tree plus the sidecars resolved beside each linked TIFF.
    if (!identical(parity_tree(file.path(source_root, "cells"), source_env),
                   manifest$artifacts$cells$sha256)) parity_fail("passthrough_tree_mismatch")
    if (!identical(builder$sha256_image_bundle(image_root), manifest$artifacts$images$sha256)) {
      parity_fail("passthrough_tree_mismatch")
    }
    list(files = length(files), trees = 2L)
  })
  record("embedding_metadata", {
    if (is.null(manifest)) parity_fail("verified_manifest_required")
    # A schema-5 release carries the H5AD's embedding records; the frozen schema has none to carry.
    if (!identical(schema, "5")) return(list(applicable = FALSE))
    actual <- release_env$islet_read_embedding_metadata(manifest, release_root)
    if (is.null(actual)) parity_fail("embedding_metadata_missing")
    expected <- list(composition_embedding = prepared$composition_embedding,
                     protein_embedding = prepared$protein_embedding)
    canonical <- function(x) jsonlite::fromJSON(jsonlite::toJSON(
      builder$release_plain_list(x), auto_unbox = TRUE, null = "null", na = "null", digits = I(17)),
      simplifyVector = TRUE)
    if (!identical(canonical(expected), canonical(actual))) parity_fail("embedding_metadata_mismatch")
    list(applicable = TRUE, records = sum(!vapply(expected, is.null, logical(1))))
  })
  record("signed_distance_kde_table", {
    expected <- parity_spatial_csv(file.path(source_root, "signed_distance_kde.csv"), case_character = TRUE)
    actual <- release_env$islet_read_parquet(file.path(release_root, "spatial", "signed_distance_kde.parquet"))
    parity_compare_frames(expected, actual, c("case_id", "donor_status", "phenotype", "cell_region"))
  })
  record("donor_tissue_tables", {
    files <- sort(list.files(file.path(source_root, "donors"), pattern = "[.]csv$", full.names = TRUE))
    if (!length(files)) parity_fail("donor_tissue_missing")
    rows <- 0L
    for (file in files) {
      donor <- sub("[.]csv$", "", basename(file))
      expected <- parity_spatial_csv(file)
      actual <- parity_read_stored_parquet(release_env, file.path(release_root, "spatial", "tissue",
        paste0("case_id=", donor), paste0(donor, ".parquet")))
      parity_compare_frames(expected, actual, c("phenotype", "cell_region", "islet_name"))
      rows <- rows + nrow(expected)
    }
    list(files = length(files), rows = rows)
  })
  record("cell_state_exports", parity_cell_states(source_root, release_root, release_env))

  cells <- record("spatial_source_load", {
    frame <- source_env$load_cell_distance()
    if (is.null(frame)) parity_fail("spatial_source_missing")
    frame
  })
  if (!is.null(cells)) {
    report$checks[[length(report$checks)]]$details <- list(rows = nrow(cells))
    statuses <- sort(unique(as.character(cells$donor_status)))
    modes <- list(phenotype = sort(unique(as.character(cells$phenotype))),
                  marker = source_env$cell_distance_markers())
    # The distance to the nearest Islet or Cluster, and (roots from v9) to the nearest Islet only.
    distance_columns <- "signed_dist"
    if (source_env$cell_distance_has_islet_distance()) {
      if (!release_env$cell_distance_has_islet_distance()) parity_fail("islet_distance_availability_mismatch")
      distance_columns <- c(distance_columns, "signed_dist_islet")
    }
    workers <- suppressWarnings(as.integer(options$spatial_workers %||% 1L))
    if (!is.finite(workers) || workers < 1L || workers > 32L) parity_fail("invalid_spatial_workers")
    checks <- parity_spatial_groups(modes,distance_columns,statuses,workers,repo,source_root,release_root,
                                    source_env,release_env)
    for (name in names(checks)) record(name, {
      if (!is.null(checks[[name]]$error)) parity_fail(checks[[name]]$error)
      checks[[name]]
    })
  }

  record("geometry_representative_bounding_boxes", {
    sys.source(file.path(repo, "pubapp", "R", "segmentation_helpers.R"), envir = release_env)
    lookup <- read.csv(file.path(source_root, "islet_spatial_lookup.csv"), stringsAsFactors = FALSE)
    groups <- split(lookup, as.character(lookup$case_id))
    regions <- 0L; features <- 0L
    for (group in groups) {
      group <- group[order(group$islet_key), , drop = FALSE]
      case_id <- as.character(group$case_id[[1]])
      ids <- unique(c(case_id, sprintf("%04d", as.integer(case_id))))
      candidates <- unlist(lapply(ids, function(id) c(file.path(source_root, "json", paste0(id, ".geojson")),
        file.path(source_root, "gson", paste0(id, ".geojson.gz")))))
      candidates <- candidates[file.exists(candidates)]
      if (!length(candidates)) parity_fail("geometry_source_missing")
      geometry <- sf::st_read(builder$release_geometry_dsn(candidates[[1]]), quiet = TRUE,
                              options = "ARRAY_AS_STRING=YES", promote_to_multi = FALSE)
      sf::st_crs(geometry) <- NA
      for (index in unique(c(1L, ceiling(nrow(group) / 2), nrow(group)))) {
        row <- group[index, , drop = FALSE]
        x <- row$centroid_x_um / source_env$PIXEL_SIZE_UM
        y <- row$centroid_y_um / source_env$PIXEL_SIZE_UM
        b <- 200 / source_env$PIXEL_SIZE_UM
        bbox <- sf::st_as_sfc(sf::st_bbox(c(xmin = x - b, ymin = y - b, xmax = x + b, ymax = y + b)))
        expected <- geometry[lengths(sf::st_intersects(geometry, bbox)) > 0L, , drop = FALSE]
        actual <- release_env$load_case_geojson(case_id, row$centroid_x_um, row$centroid_y_um, 200)
        if (is.null(actual) || nrow(expected) != nrow(actual)) parity_fail("geometry_selection_mismatch")
        # Hash geometry bytes internally; evidence contains only aggregate counts.
        fingerprints <- function(frame) vapply(sf::st_as_binary(sf::st_geometry(frame), EWKB = FALSE),
          digest::digest, character(1), algo = "sha256", serialize = FALSE)
        a <- fingerprints(expected); z <- fingerprints(actual)
        if (!identical(sort(a), sort(z))) parity_fail("geometry_coordinate_mismatch")
        expected_fields <- sf::st_drop_geometry(expected)[order(a), , drop = FALSE]
        actual_fields <- sf::st_drop_geometry(actual)[order(z), , drop = FALSE]
        # GPKG may add fid; all source properties must be retained unchanged.
        actual_fields <- actual_fields[, names(expected_fields), drop = FALSE]
        expected_fields$.geometry_fingerprint <- a[order(a)]
        actual_fields$.geometry_fingerprint <- z[order(z)]
        parity_compare_frames(expected_fields, actual_fields, ".geometry_fingerprint")
        regions <- regions + 1L; features <- features + nrow(actual)
      }
    }
    list(donors = length(groups), regions = regions, selected_features = features, buffer_um = 200)
  })
  report$status <- if (any(vapply(report$checks, function(check) check$status != "passed", logical(1)))) {
    "failed"
  } else "passed"
  report
}

parity_write_report <- function(report, prefix) {
  paths <- paste0(prefix, c(".json", ".md"))
  if (any(file.exists(paths))) parity_fail("evidence_output_exists")
  dir.create(dirname(prefix), recursive = TRUE, showWarnings = FALSE)
  jsonlite::write_json(report, paths[[1]], auto_unbox = TRUE, pretty = TRUE, null = "null", digits = 16)
  lines <- c("# Release data parity", "", paste("Status:", report$status), "",
             paste("Source commit:", report$identity$git_commit),
             if (!is.null(report$identity$app_git_commit))
               paste("App commit:", report$identity$app_git_commit),
             if (!is.null(report$identity$data_producer_git_commit))
               paste("Data producer commit:", report$identity$data_producer_git_commit),
             paste("Parity validator commit:", report$identity$validator_git_commit %||% report$identity$git_commit),
             paste("Source H5AD SHA-256:", report$identity$canonical_h5ad_sha256),
             paste("Release manifest SHA-256:", report$identity$release_manifest_sha256 %||% "not supplied"), "",
             "Numeric tolerance: absolute 1e-12. Categories, counts, missingness and infinities: exact.", "",
             "| Check | Result |", "|---|---|")
  lines <- c(lines, vapply(report$checks, function(check) {
    paste0("| ", check$check, " | ", check$status,
           if (check$status == "failed") paste0(" (", check$details$error_code, ")") else "", " |")
  }, character(1)), "", "No scientific rows, donor/image identifiers, coordinates, raw exceptions or absolute source paths are included.")
  writeLines(lines, paths[[2]], useBytes = TRUE)
}

parity_main <- function(args = commandArgs(trailingOnly = TRUE)) {
  options <- list()
  if (!length(args) || length(args) %% 2L != 0L) stop("Arguments require --name value pairs.", call. = FALSE)
  for (i in seq.int(1L, length(args), by = 2L)) {
    key <- sub("^--", "", args[[i]])
    if (!(key %in% c("source-root", "image-root", "release-root", "output-prefix",
                     "app-commit", "data-commit", "spatial-workers"))) {
      stop("Unsupported parity argument.", call. = FALSE)
    }
    options[[gsub("-", "_", key, fixed = TRUE)]] <- args[[i + 1L]]
  }
  parity_split_identity_requested(options)
  if (is.null(options$output_prefix)) stop("--output-prefix is required.", call. = FALSE)
  if (any(file.exists(paste0(options$output_prefix, c(".json", ".md"))))) {
    stop("Evidence outputs already exist; choose a new prefix.", call. = FALSE)
  }
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1]])
  repo <- dirname(dirname(dirname(normalizePath(script, mustWork = TRUE))))
  suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readxl) })
  required <- c("DBI", "duckdb", "data.table", "sf", "digest", "jsonlite", "anndata")
  if (!all(vapply(required, requireNamespace, logical(1), quietly = TRUE))) {
    stop("Required parity-check packages are unavailable.", call. = FALSE)
  }
  Sys.setenv(ISLET_RUNTIME_MODE = "development", ISLET_VERIFY_RELEASE_HASHES = "core")
  report <- parity_run(options, repo)
  parity_write_report(report, options$output_prefix)
  message("Release parity status: ", report$status)
  if (identical(report$status, "failed")) quit(status = 1L)
  invisible(report)
}

if (sys.nframe() == 0L && identical(commandArgs(trailingOnly=TRUE)[1L],"--spatial-batch")) {
  parity_spatial_worker(commandArgs(trailingOnly=TRUE)[2L])
} else if (sys.nframe() == 0L) parity_main()
