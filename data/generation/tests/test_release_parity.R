#!/usr/bin/env Rscript
# Run from repository root: Rscript data/generation/tests/test_release_parity.R
suppressPackageStartupMessages(library(testthat))
source("data/generation/verify_release_parity.R")

test_that("component release decisions use verified failures rather than a review-status flag", {
  builder <- new.env(parent = globalenv())
  sys.source("data/generation/build_release_data.R", envir = builder)
  root <- tempfile("component-review-contract-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  named <- c("Beta cell", "Alpha cell", "Delta cell", "CHGA+ hormone-negative")
  app_members <- function(aggregate, labels) intersect(named, labels)
  selection_path <- file.path(root, "component_selection.json")
  audit_path <- file.path(root, "component_selection_audit.json")
  path <- file.path(root, "uniform_release.json")
  identity_hash <- paste(rep("a", 64), collapse = "")
  write_contract <- function(boundary = 0, unresolved = 0, preserved_unresolved = 0) {
    selection <- list(schema = "uniform.component_selection/1", status = "diagnostic_pending_review",
      release_ready = FALSE, images = list(one = list(cells = 5, named_endocrine_cells = 4,
                                                     unresolved_endocrine_cells = preserved_unresolved)))
    jsonlite::write_json(selection, selection_path, auto_unbox = TRUE)
    row <- list(cells = 5, preserved_named_endocrine_cells = 4,
                preserved_unresolved_endocrine_cells = preserved_unresolved,
                unresolved_endocrine_cells = unresolved, boundary_conflicts = boundary,
                selected_endocrine_hormone_evidence_replayed = TRUE)
    audit <- c(list(schema = "uniform.component_selection_audit/1", status = "diagnostic_pending_review",
                    release_ready = FALSE, manifest_sha256 = builder$sha256_file(selection_path),
                    images = list(one = c(row, list(image = "one", identity = list(sha256 = identity_hash))))),
               row[names(row) != "selected_endocrine_hormone_evidence_replayed"])
    jsonlite::write_json(audit, audit_path, auto_unbox = TRUE)
    meta <- c(list(schema = selection$schema, status = selection$status, release_ready = FALSE,
                   manifest_file = "component_selection.json", manifest_sha256 = builder$sha256_file(selection_path),
                   audit_file = "component_selection_audit.json", audit_sha256 = builder$sha256_file(audit_path)),
              row[setdiff(names(row), c("cells", "selected_endocrine_hormone_evidence_replayed"))])
    contract <- list(labels = named, label_groups = list(endocrine = named), component_selection = meta,
                     donors = 1, cells_analysed = 5, cells_excluded = 0,
                     identity_sha256 = list(one = identity_hash))
    jsonlite::write_json(contract, path, auto_unbox = TRUE)
    contract
  }
  # Live deployment was authorized: an old diagnostic flag is not a fresh
  # permission requirement when real evidence and other release checks pass.
  contract <- write_contract()
  expect_true(builder$validate_release_label_groups(root, app_members)$applicable)
  contract$label_groups <- NULL
  jsonlite::write_json(contract, path, auto_unbox = TRUE)
  expect_error(builder$validate_release_label_groups(root, app_members), "assembly label groups are missing")
  write_contract(boundary = 1)
  expect_error(builder$validate_release_label_groups(root, app_members), "1 endocrine component boundary conflicts")
  write_contract(unresolved = 1)
  expect_error(builder$validate_release_label_groups(root, app_members), "1 unresolved object-class cell labels")
  write_contract(preserved_unresolved = 1)
  expect_error(builder$validate_release_label_groups(root, app_members), "component counts contradict")
  write_contract(boundary = 2)
  expect_error(builder$validate_release_label_groups(root, app_members), "component counts contradict")
  contract <- write_contract()
  contract$identity_sha256 <- list(other = identity_hash)
  jsonlite::write_json(contract, path, auto_unbox = TRUE)
  expect_error(builder$validate_release_label_groups(root, app_members), "donor inventory differs")
  contract <- write_contract()
  contract$identity_sha256$one <- paste(rep("b", 64), collapse = "")
  jsonlite::write_json(contract, path, auto_unbox = TRUE)
  expect_error(builder$validate_release_label_groups(root, app_members), "identity evidence differs")
  for (defect in c("stripped", "wrong_image")) {
    contract <- write_contract()
    audit <- jsonlite::read_json(audit_path, simplifyVector = FALSE)
    if (defect == "stripped") audit$images$one$identity <- NULL else audit$images$one$image <- "other"
    jsonlite::write_json(audit, audit_path, auto_unbox = TRUE)
    contract$component_selection$audit_sha256 <- builder$sha256_file(audit_path)
    jsonlite::write_json(contract, path, auto_unbox = TRUE)
    expect_error(builder$validate_release_label_groups(root, app_members), "identity evidence differs")
  }
  contract <- write_contract()
  cat("\n", file = audit_path, append = TRUE)
  expect_error(builder$validate_release_label_groups(root, app_members), "audit path/hash mismatch")
  contract <- write_contract()
  contract$component_selection$boundary_conflicts <- 1
  jsonlite::write_json(contract, path, auto_unbox = TRUE)
  expect_error(builder$validate_release_label_groups(root, app_members), "boundary_conflicts differs from assembly")
  contract <- write_contract()
  contract$component_selection <- NULL
  jsonlite::write_json(contract, path, auto_unbox = TRUE)
  expect_error(builder$validate_release_label_groups(root, app_members), "both evidence files are required")
  unlink(path)
  expect_error(builder$validate_release_label_groups(root, app_members), "uniform manifest is missing")
  unlink(c(selection_path, audit_path))
  contract$labels <- c(named, "Conflict component_boundary")
  jsonlite::write_json(contract, path, auto_unbox = TRUE)
  expect_error(builder$validate_release_label_groups(root, app_members), "component boundary conflicts")
})

test_that("resolved component contracts retain source uncertainty and require object provenance", {
  builder <- new.env(parent = globalenv())
  sys.source("data/generation/build_release_data.R", envir = builder)
  root <- tempfile("component-resolved-contract-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  named <- c("Beta cell", "Alpha cell", "Delta cell", "CHGA+ hormone-negative")
  app_members <- function(aggregate, labels) intersect(named, labels)
  hash <- paste(rep("a", 64), collapse = "")
  write_json <- function(value, name) jsonlite::write_json(value, file.path(root, name), auto_unbox = TRUE)
  make_contract <- function(unresolved = 0, boundary = 0, source_unresolved = 10, resolved = 20, unclassified = 15) {
    selection <- list(schema = "uniform.component_selection/2", status = "assignments_resolved", release_ready = FALSE,
      resolution_policy = "exact_v19_named_membership_existing_nonendocrine_rules",
      images = list(one = list(cells = 100, named_endocrine_cells = 50, unresolved_endocrine_cells = source_unresolved)))
    write_json(selection, "component_selection.json")
    counts <- list(cells = 100, preserved_named_endocrine_cells = 50,
      source_unresolved_endocrine_cells = source_unresolved, unresolved_endocrine_cells = unresolved,
      boundary_conflicts = boundary, resolved_nonselected_cells = resolved, unclassified_cells = unclassified)
    row <- c(counts, list(image = "one", status = "assignments_resolved", release_ready = FALSE,
      resolution_policy = selection$resolution_policy, resolution_marker_state_invariants_passed = TRUE,
      untargeted_identity_invariants_passed = TRUE,
      identity = list(sha256 = hash), selected_endocrine_hormone_evidence_replayed = TRUE))
    audit <- c(list(schema = "uniform.component_selection_audit/2", status = "assignments_resolved", release_ready = FALSE,
      resolution_policy = selection$resolution_policy,
      manifest_sha256 = builder$sha256_file(file.path(root, "component_selection.json")), images = list(one = row)), counts)
    write_json(audit, "component_selection_audit.json")
    meta <- c(list(schema = selection$schema, status = selection$status, release_ready = FALSE,
      manifest_file = "component_selection.json", manifest_sha256 = audit$manifest_sha256,
      audit_file = "component_selection_audit.json", audit_sha256 = builder$sha256_file(file.path(root, "component_selection_audit.json"))),
      counts[names(counts) != "cells"])
    inputs <- as.list(setNames(rep(hash, 4), c("/processing/typing/levels.csv", "/processing/typing/redsea/one.parquet",
      "/processing/typing/context/one.parquet", "/processing/islets/one.geojson")))
    object_counts <- list(objects = 2, objects_with_classifier_support = 2, singles = 1,
      singles_with_exact_cell_association = 1, singles_with_centroid_membership_difference = 0,
      split_descendants = 0, split_descendants_with_multiple_parent_candidates = 0)
    proof <- list(schema = "uniform.endocrine_object_audit/2", audit_mode = "classifier_lineage", run = "/processing",
      images = list("one"), passes = TRUE, corrected_cell_diagnostic_passes = FALSE,
      totals = list(objects = 2),
      source_sha256 = c(inputs, list("/replay.json" = hash, "/geometry.json" = hash)),
      classifier_lineage = list(passes = TRUE,
        classifier_replay = list(path = "/replay.json", sha256 = hash),
        geometry_provenance = list(path = "/geometry.json", sha256 = hash),
        totals = c(object_counts, list(failures = 0)),
        images = list(c(object_counts, list(image = "one", final_islets_sha256 = hash, reference_islets_sha256 = hash,
          cell_geometry_sha256 = hash, original_outlines_sha256 = hash, fit_sha256 = hash, mask_sha256 = hash,
          failures = list())))))
    write_json(proof, "endocrine_object_audit.json")
    object_meta <- list(schema = proof$schema, audit_mode = proof$audit_mode, file = "endocrine_object_audit.json",
      sha256 = builder$sha256_file(file.path(root, "endocrine_object_audit.json")), passes = TRUE,
      corrected_cell_diagnostic_passes = FALSE, input_sha256 = inputs, geometry_sha256 = list(one = hash))
    contract <- list(run = "/processing", labels = c(named, "Unclassified"), label_groups = list(endocrine = named),
      component_selection = meta, endocrine_object_audit = object_meta, donors = 1, cells_analysed = 100, cells_excluded = 0,
      identity_sha256 = list(one = hash), levels_sha256 = hash)
    write_json(contract, "uniform_release.json")
    contract
  }
  # Source uncertainty is provenance; the final assignment state is what gates release.
  contract <- make_contract()
  expect_true(builder$validate_release_label_groups(root, app_members)$applicable)
  make_contract(resolved = 2, unclassified = 15)
  expect_true(builder$validate_release_label_groups(root, app_members)$applicable)
  make_contract(unresolved = 1)
  expect_error(builder$validate_release_label_groups(root, app_members), "1 unresolved object-class")
  make_contract(boundary = 1)
  expect_error(builder$validate_release_label_groups(root, app_members), "1 endocrine component boundary")
  for (field in c("source_unresolved", "resolved", "unclassified")) {
    args <- setNames(list(51), field)
    do.call(make_contract, args)
    expect_error(builder$validate_release_label_groups(root, app_members), "component counts contradict")
  }
  for (scope in c("selection", "audit", "row")) {
    contract <- make_contract()
    selection <- jsonlite::read_json(file.path(root, "component_selection.json"), simplifyVector = FALSE)
    audit <- jsonlite::read_json(file.path(root, "component_selection_audit.json"), simplifyVector = FALSE)
    if (scope == "selection") selection$resolution_policy <- NULL
    if (scope == "audit") audit$resolution_policy <- "other"
    if (scope == "row") audit$images$one$resolution_policy <- NULL
    write_json(selection, "component_selection.json")
    audit$manifest_sha256 <- builder$sha256_file(file.path(root, "component_selection.json"))
    write_json(audit, "component_selection_audit.json")
    contract$component_selection$manifest_sha256 <- audit$manifest_sha256
    contract$component_selection$audit_sha256 <- builder$sha256_file(file.path(root, "component_selection_audit.json"))
    write_json(contract, "uniform_release.json")
    expect_error(builder$validate_release_label_groups(root, app_members), "resolution (policy|invariant proof) differs")
  }
  for (field in c("resolution_marker_state_invariants_passed", "untargeted_identity_invariants_passed")) {
    for (value in list(NULL, FALSE)) {
      contract <- make_contract()
      audit <- jsonlite::read_json(file.path(root, "component_selection_audit.json"), simplifyVector = FALSE)
      audit$images$one[[field]] <- value
      write_json(audit, "component_selection_audit.json")
      contract$component_selection$audit_sha256 <- builder$sha256_file(file.path(root, "component_selection_audit.json"))
      write_json(contract, "uniform_release.json")
      expect_error(builder$validate_release_label_groups(root, app_members), "resolution invariant proof differs")
    }
  }
  contract <- make_contract()
  contract$label_groups$endocrine <- c(named, "Unclassified")
  write_json(contract, "uniform_release.json")
  expect_error(builder$validate_release_label_groups(root, app_members), "exactly the four")
  for (defect in c("missing", "failed", "geometry", "reference_geometry", "source", "mode", "count")) {
    contract <- make_contract()
    proof_path <- file.path(root, "endocrine_object_audit.json")
    if (defect == "missing") unlink(proof_path) else {
      proof <- jsonlite::read_json(proof_path, simplifyVector = FALSE)
      if (defect == "failed") proof$passes <- FALSE
      if (defect == "geometry") proof$classifier_lineage$images[[1]]$final_islets_sha256 <- paste(rep("b", 64), collapse = "")
      if (defect == "reference_geometry") proof$classifier_lineage$images[[1]]$reference_islets_sha256 <- paste(rep("b", 64), collapse = "")
      if (defect == "source") proof$source_sha256[["/processing/typing/context/one.parquet"]] <- NULL
      if (defect == "mode") proof$audit_mode <- "corrected_cell"
      if (defect == "count") proof$classifier_lineage$totals$objects <- 3
      write_json(proof, "endocrine_object_audit.json")
      contract$endocrine_object_audit$sha256 <- builder$sha256_file(proof_path)
      write_json(contract, "uniform_release.json")
    }
    expect_error(builder$validate_release_label_groups(root, app_members), "Invalid endocrine object proof")
  }
})

test_that("releases reject unresolved endocrine calls and inconsistent aggregate definitions", {
  builder <- new.env(parent = globalenv())
  sys.source("data/generation/build_release_data.R", envir = builder)
  root <- tempfile("endocrine-group-contract-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  named <- c("Beta cell", "Alpha cell", "Delta cell", "CHGA+ hormone-negative")
  app_members <- function(aggregate, labels) intersect(named, labels)
  write_contract <- function(labels, endocrine) {
    jsonlite::write_json(list(labels = labels, label_groups = list(endocrine = endocrine)),
                         file.path(root, "uniform_release.json"), auto_unbox = FALSE)
  }
  # The v20 failure remains a failure even if someone removes the unnamed cells
  # from the denominator without resolving their identities.
  write_contract(c(named, "EndocrineCluster", "EndocrineSingle", "Islet", "Tissue"),
                  c(named, "EndocrineCluster", "EndocrineSingle"))
  expect_error(builder$validate_release_label_groups(root, app_members), "Unresolved endocrine identities")
  write_contract(c(named, "EndocrineSingle"), named)
  expect_error(builder$validate_release_label_groups(root, app_members), "Unresolved endocrine identities")
  # Islet/Tissue are locations, not endocrine identities. Their unresolved cells
  # must not silently enter the endocrine denominator.
  write_contract(c(named, "Islet", "Tissue"), c(named, "Islet"))
  expect_error(builder$validate_release_label_groups(root, app_members), "Unresolved endocrine identities")
  write_contract(c(named, "Islet", "Tissue"), named[-1])
  expect_error(builder$validate_release_label_groups(root, app_members), "Endocrine group mismatch")
  write_contract(c(named, "Islet", "Tissue"), named)
  result <- builder$validate_release_label_groups(root, app_members)
  expect_true(result$applicable)
  expect_setequal(result$endocrine, named)
  write_contract(named, c(named, "Unknown"))
  expect_error(builder$validate_release_label_groups(root, app_members), "Invalid declared endocrine group")
  jsonlite::write_json(list(review_schema = "uniform.terminal_typing/27"), auto_unbox = TRUE,
                       file.path(root, "uniform_release.json"))
  expect_error(builder$validate_release_label_groups(root, app_members), "missing its phenotype groups")
})

test_that("donor Parquet preserves blank identifiers and numeric missingness", {
  # These are required CI dependencies: missing packages must fail, not skip.
  builder <- new.env(parent = globalenv())
  sys.source("data/generation/build_release_data.R", envir = builder)
  runtime <- new.env(parent = globalenv())
  sys.source("pubapp/R/01_runtime_data_backend.R", envir = runtime)
  root <- tempfile("donor-csv-parity-")
  dir.create(root)
  source_path <- file.path(root, "source.csv")
  writeLines(c("X_centroid,Y_centroid,phenotype,cell_region,islet_name",
               "1.25,2,Beta,core,Islet_1", ",3,Beta,peri,",
               '4,,Delta,tissue,""', '5,6,Alpha,core,"NA"'), source_path)
  target <- file.path(root, "case_id=0112", "tissue.parquet")
  con <- runtime$islet_duckdb_connection()
  on.exit({ runtime$islet_disconnect_backend(); unlink(root, recursive = TRUE) }, add = TRUE)
  expected <- data.table::fread(source_path, data.table = FALSE)
  builder$csv_to_parquet(con, source_path, target, preserve_blank_islet_name = TRUE)
  actual <- parity_read_stored_parquet(runtime, target)
  expect_setequal(names(actual), names(expected))
  expect_true("case_id" %in% names(runtime$islet_read_parquet(target)))
  expect_identical(actual$islet_name, expected$islet_name)
  expect_identical(sum(actual$islet_name == "", na.rm = TRUE), 2L)
  expect_identical(is.na(actual$X_centroid), is.na(expected$X_centroid))
  expect_identical(is.na(actual$Y_centroid), is.na(expected$Y_centroid))
  result <- parity_compare_frames(expected, actual, c("phenotype", "cell_region", "islet_name"))
  expect_identical(result$rows, 4L)
  expect_equal(result$max_absolute_difference, 0)
})

test_that("cell states tolerate decimal-parser distance rounding but retain exact states and multiplicity", {
  builder <- new.env(parent = globalenv())
  sys.source("data/generation/build_release_data.R", envir = builder)
  runtime <- new.env(parent = globalenv())
  sys.source("pubapp/R/01_runtime_data_backend.R", envir = runtime)
  root <- tempfile("cell-state-decimal-parity-")
  source_root <- file.path(root, "source")
  release_root <- file.path(root, "release")
  for (path in c(file.path(source_root, "donors"), file.path(source_root, "cells"),
                 file.path(release_root, "cells"))) dir.create(path, recursive = TRUE)
  con <- runtime$islet_duckdb_connection()
  on.exit({ runtime$islet_disconnect_backend(); unlink(root, recursive = TRUE) }, add = TRUE)
  jsonlite::write_json(list(cell_states = list(schema = "uniform.cell_states/1",
    identity_and_embedding_inputs = FALSE, flags = list(Ki67_pos = list(
      role = "state", marker = "Ki67", values = c(0, 1), by_image = list(control = list()))))),
    file.path(source_root, "uniform_release.json"), auto_unbox = TRUE)
  # This exact decimal from the real release exposed a one-ULP fread/DuckDB
  # disagreement. The rows exercise storage/association only, not typing rules.
  distance_source <- file.path(source_root, "cell_distance.csv")
  writeLines(c("case_id,donor_status,cell_region,phenotype,signed_dist,Ki67_pos",
               "control,control,core,control,41.347607,0",
               "control,control,core,control,41.347607,1"), distance_source)
  distance_target <- file.path(release_root, "spatial", "cell_distance.parquet")
  builder$csv_to_parquet(con, distance_source, distance_target, character_case_id = TRUE)
  donor_source <- file.path(source_root, "donors", "control.csv")
  writeLines(c("Ki67_pos", "0", "1"), donor_source)
  builder$csv_to_parquet(con, donor_source,
    file.path(release_root, "spatial", "tissue", "case_id=control", "control.parquet"))
  object_source <- file.path(source_root, "cells", "control.csv")
  file.copy(donor_source, object_source)
  file.copy(object_source, file.path(release_root, "cells", "control.csv"))
  expected <- data.table::fread(distance_source, data.table = FALSE)
  actual <- runtime$islet_read_parquet(distance_target)
  difference <- max(abs(expected$signed_dist - actual$signed_dist))
  expect_lte(difference, 1e-12)
  result <- parity_cell_states(source_root, release_root, runtime)
  expect_identical(result$distance_rows, 2L)
  expect_identical(result$donor_rows, 2L)
  expect_identical(result$object_rows, 2L)
  replace_distance <- function(frame) {
    unlink(distance_target)
    builder$write_frame_parquet(con, frame, distance_target, "state_distance_control")
  }
  # Some parser versions agree on the decimal above. Exercise both sides of
  # the tolerance explicitly. At a distance in [32, 64), one ULP is 2^-47.
  altered <- actual
  altered$signed_dist <- expected$signed_dist + 2^-47
  expect_gt(min(altered$signed_dist - expected$signed_dist), 0)
  replace_distance(altered)
  expect_identical(parity_cell_states(source_root, release_root, runtime)$distance_rows, 2L)
  altered$signed_dist <- expected$signed_dist + 2e-12
  replace_distance(altered)
  expect_error(parity_cell_states(source_root, release_root, runtime), "numeric_mismatch")
  altered <- actual
  altered$Ki67_pos[2] <- 0
  replace_distance(altered)
  expect_error(parity_cell_states(source_root, release_root, runtime), "numeric_mismatch")
  altered <- actual
  altered$Ki67_pos[1] <- 1e-13
  replace_distance(altered)
  expect_error(parity_cell_states(source_root, release_root, runtime), "cell_state_not_binary")
  replace_distance(actual[1, , drop = FALSE])
  expect_error(parity_cell_states(source_root, release_root, runtime), "row_count_mismatch")
  altered <- actual
  altered$signed_dist[1] <- altered$signed_dist[1] + 1e-6
  replace_distance(altered)
  expect_error(parity_cell_states(source_root, release_root, runtime), "numeric_mismatch")
})

test_that("row order and duplicate-key order do not change scientific parity", {
  expected <- data.frame(id = c("a", "a", "b"), category = factor(c("x", "y", "x")),
                          n = c(2L, 3L, 4L), value = c(0.1, NA_real_, Inf))
  actual <- expected[c(3, 2, 1), ]
  actual$category <- as.character(actual$category)
  actual$n <- as.numeric(actual$n)
  result <- parity_compare_frames(expected, actual, "id")
  expect_identical(result$rows, 3L)
  expect_equal(result$max_absolute_difference, 0)
  expected$n <- array(expected$n)
  expected$value <- array(expected$value)
  expect_no_error(parity_compare_frames(expected, actual, "id"))
})

test_that("categorical, count, missingness and infinity corruption fail", {
  expected <- data.frame(id = c("a", "b"), category = c("x", "y"), n = c(1, 2), value = c(NA_real_, Inf))
  altered <- expected; altered$category[1] <- "z"
  expect_error(parity_compare_frames(expected, altered, "id"), "categorical_mismatch")
  altered <- expected; altered$n[1] <- altered$n[1] + 1e-13
  expect_error(parity_compare_frames(expected, altered, "id"), "numeric_mismatch")
  altered <- expected; altered$value[1] <- 0
  expect_error(parity_compare_frames(expected, altered, "id"), "missing_value_mismatch")
  altered <- expected; altered$value[1] <- NaN
  expect_error(parity_compare_frames(expected, altered, "id"), "nan_mismatch")
  altered <- expected; altered$value[2] <- -Inf
  expect_error(parity_compare_frames(expected, altered, "id"), "infinity_mismatch")
})

test_that("numeric tolerance is absolute while numerical keys remain exact", {
  expected <- data.frame(id = 1, value = 0.2)
  altered <- expected; altered$value <- altered$value + 5e-13
  expect_no_error(parity_compare_frames(expected, altered, "id"))
  altered$value <- expected$value + 2e-12
  expect_error(parity_compare_frames(expected, altered, "id"), "numeric_mismatch")
  altered <- expected; altered$id <- altered$id + 1e-13
  expect_error(parity_compare_frames(expected, altered, "id"), "numeric_mismatch")
})

test_that("schema and row multiplicity mismatches cannot pass", {
  frame <- data.frame(id = c("a", "a"), value = c(1, 2))
  expect_error(parity_compare_frames(frame, frame[1, ], "id"), "row_count_mismatch")
  expect_error(parity_compare_frames(frame, data.frame(id = c("a", "a")), "id"), "column_mismatch")
  expect_error(parity_compare_frames(frame, frame, "missing"), "stable_key_missing")
})

test_that("the image bundle adds the sidecars beside a linked TIFF and keeps a complete tree as it is", {
  builder <- new.env(parent = globalenv())
  sys.source("data/generation/build_release_data.R", envir = builder)
  src <- tempfile("tiff-source-")
  dir.create(src)
  names <- c("ND_0001.ome.tiff", "ND_0001.ome.xml", "ND_0001.ome.tiff.offsets.json", "ND_0001.offsets.json")
  for (name in names) writeLines(name, file.path(src, name))
  linked <- tempfile("image-root-linked-")
  dir.create(linked)
  file.symlink(file.path(src, "ND_0001.ome.tiff"), file.path(linked, "ND_0001.ome.tiff"))
  on.exit(unlink(c(src, linked), recursive = TRUE), add = TRUE)
  bundle <- builder$release_image_files(linked)
  expect_identical(bundle$relative_path, c("ND_0001.offsets.json", "ND_0001.ome.tiff",
                                           "ND_0001.ome.tiff.offsets.json", "ND_0001.ome.xml"))
  expect_identical(normalizePath(bundle$source), normalizePath(file.path(src, bundle$relative_path)))
  # The same files as the source directory itself, with the same digest as its plain tree.
  expect_identical(builder$release_image_files(src)$relative_path, bundle$relative_path)
  expect_identical(builder$sha256_image_bundle(linked), builder$sha256_image_bundle(src))
  expect_identical(builder$sha256_image_bundle(src), builder$sha256_tree(src))
  # A TIFF without sidecars is released alone.
  bare <- tempfile("image-root-bare-")
  dir.create(bare)
  writeLines("x", file.path(bare, "T1D_0002.ome.tiff"))
  expect_identical(builder$release_image_files(bare)$relative_path, "T1D_0002.ome.tiff")
})

test_that("the passthrough list follows the schema and refuses the wrong schema for a root", {
  builder <- new.env(parent = globalenv())
  sys.source("data/generation/build_release_data.R", envir = builder)
  frozen <- tempfile("frozen-root-")
  uniform <- tempfile("uniform-root-")
  dir.create(frozen)
  dir.create(uniform)
  writeLines("{}", file.path(uniform, "uniform_release.json"))
  on.exit(unlink(c(frozen, uniform), recursive = TRUE), add = TRUE)
  one <- builder$release_passthrough_files("1", frozen)
  expect_true("phenotype_rules.csv" %in% one$required)
  expect_length(one$optional, 0)
  five <- builder$release_passthrough_files("5", uniform)
  expect_true(all(c("uniform_release.json", "endocrine_objects_by_donor.csv", "protein_phenotype_rules.csv",
                    "donor_metadata.csv", "adata_ins_root.h5ad") %in% five$required))
  expect_identical(five$optional, c("macrophage_intra_reportability.csv", "phenotype_rules.csv", "component_selection.json", "component_selection_audit.json",
                                    "endocrine_object_audit.json", "endocrine_object_classes.csv"))
  expect_error(builder$release_passthrough_files("1", uniform), "--schema 5")
  expect_error(builder$release_passthrough_files("5", frozen), "uniform root")
  expect_error(builder$release_passthrough_files("4", frozen), "Unsupported --schema 4")
})

test_that("embedding metadata survives the JSON round trip with its arrays flattened and doubles exact", {
  builder <- new.env(parent = globalenv())
  sys.source("data/generation/build_release_data.R", envir = builder)
  runtime <- new.env(parent = globalenv())
  sys.source("pubapp/R/01_runtime_data_backend.R", envir = runtime)
  root <- tempfile("embedding-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  master <- list(composition_embedding = list(objects = 1215L, features = array(c("Beta", "Alpha"), 2),
                                              excluded = array("Endocrine", 1), scaling_mean = array(c(0.39927629123456789, 0), 2),
                                              software = list(scanpy = "1.11.5"), shared = TRUE),
                 protein_embedding = NULL)
  target <- file.path(root, "summary", "embedding_metadata.json")
  builder$write_embedding_metadata(master, target)
  manifest <- list(artifacts = list(embedding_metadata = list(relative_path = "summary/embedding_metadata.json")))
  meta <- runtime$islet_read_embedding_metadata(manifest, root)
  expect_identical(meta$composition_embedding$objects, 1215L)
  expect_identical(meta$composition_embedding$features, c("Beta", "Alpha"))
  expect_identical(meta$composition_embedding$excluded, "Endocrine")
  expect_identical(meta$composition_embedding$scaling_mean, c(0.39927629123456789, 0))
  expect_identical(meta$composition_embedding$software$scanpy, "1.11.5")
  expect_true(meta$composition_embedding$shared)
  expect_null(meta$protein_embedding)
})

test_that("compressed GeoJSON is read through GDAL's gzip file system", {
  skip_if_not_installed("sf")
  builder <- new.env(parent = globalenv())
  sys.source("data/generation/build_release_data.R", envir = builder)
  root <- tempfile("gz-geometry-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  path <- file.path(root, "0112.geojson.gz")
  con <- gzfile(path, "wt")
  writeLines(paste0('{"type":"FeatureCollection","features":[{"type":"Feature","properties":{"name":"Islet_1"},',
                    '"geometry":{"type":"Polygon","coordinates":[[[0,0],[2,0],[2,2],[0,2],[0,0]]]}}]}'), con)
  close(con)
  expect_match(builder$release_geometry_dsn(path), "^/vsigzip/")
  geometry <- sf::st_read(builder$release_geometry_dsn(path), quiet = TRUE, options = "ARRAY_AS_STRING=YES")
  expect_equal(nrow(geometry), 1L)
  expect_identical(geometry$name, "Islet_1")
  plain <- file.path(root, "0112.geojson")
  writeLines("{}", plain)
  expect_identical(builder$release_geometry_dsn(plain), normalizePath(plain))
})

test_that("reviewed publication preserves every outline across different cell counts", {
  builder <- new.env(parent = globalenv())
  sys.source("data/generation/build_release_data.R", envir = builder)
  sys.source("pubapp/R/object_class_rule.R", envir = builder)
  root <- tempfile("reviewed-objects-")
  dir.create(file.path(root, "cells"), recursive = TRUE)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  geom <- data.frame(name = c("Cluster_1", "Cluster_1_exp20um", "Islet_2", "Cluster_3", "Single_4", NA),
                     object_class = c("EndocrineCluster", "EndocrineCluster", "Islet", "EndocrineCluster",
                                      "EndocrineSingle", NA),
                     qupath_object_id = c("c1", NA, "i2", "c3", "s4", NA),
                     assigned_instanseg_cells = c(2L, NA, 2L, 3L, 1L, NA))
  empty <- data.frame(classification = '{ "name": "Tissue" }')
  expect_equal(nrow(builder$reviewed_endocrine_geometry(empty, "0042")), 0L)
  stale <- data.frame(classification = '{ "name": "EndocrineSingle" }', name = "Single_5", object_class = NA)
  expect_error(builder$reviewed_endocrine_geometry(stale, "0042"), "Missing reviewed endocrine object class")
  stale <- geom
  stale$assigned_instanseg_cells[5] <- 0
  expect_error(builder$reviewed_endocrine_geometry(stale, "0042"), "Invalid whole-cell fit")
  stale$assigned_instanseg_cells <- NULL
  expect_error(builder$reviewed_endocrine_geometry(stale, "0042"), "Missing verified whole-cell counts")
  stale <- geom
  stale$name[2] <- "Cluster_99_exp20um"
  expect_error(builder$reviewed_endocrine_geometry(stale, "0042"), "expansion references an absent")
  stale$name[2] <- "Single_4_exp20um"
  expect_error(builder$reviewed_endocrine_geometry(stale, "0042"), "expansion references an absent")
  outlines <- builder$reviewed_endocrine_geometry(geom, "0042")
  expect_equal(outlines$islet_key, c("Cluster_1", "Islet_2", "Cluster_3", "Single_4"))
  lookup <- outlines[1:3, ]
  data.table::fwrite(lookup[3:1, ], file.path(root, "islet_spatial_lookup.csv"))
  census <- data.frame(case_id = 42L, islets = 1L, clusters = 2L, singles = 1L, singles_Beta_cell = 1L,
                       singles_Alpha_cell = 0L, singles_Delta_cell = 0L, `singles_CHGAplus_hormone-negative` = 0L,
                       check.names = FALSE)
  data.table::fwrite(census, file.path(root, "endocrine_objects_by_donor.csv"))
  # Classes under the owner's rule of 2026-12-07: QC-passing endocrine intra cells and core area.
  ledger <- data.frame(case_id = 42L, object_uuid = c("c1", "i2", "c3", "s4"),
                       object_name = c("Cluster_1", "Islet_2", "Cluster_3", "Single_4"),
                       object_class = c("EndocrineCluster", "Islet", "EndocrineCluster", "EndocrineSingle"),
                       core_area_um2 = c(500, 1000, 300, 50), intra_cells = c(2L, 3L, 3L, 1L),
                       qc_endocrine_core_cells = c(2L, 2L, 3L, 1L),
                       qc_endocrine_Beta_cell = c(0L, 2L, 0L, 1L), qc_endocrine_Alpha_cell = c(2L, 0L, 0L, 0L),
                       qc_endocrine_Delta_cell = c(0L, 0L, 3L, 0L), `qc_endocrine_CHGAplus_hormone-negative` = 0L,
                       check.names = FALSE)
  write_release <- function(ledger, schema = "pancfloyd.single_object_membership/2") {
    path <- file.path(root, "endocrine_object_classes.csv")
    utils::write.csv(ledger, path, row.names = FALSE)
    jsonlite::write_json(list(objects = 3L, single_object_census = list(schema = schema),
                              object_call = list(rule = "qc-endocrine", schema = "pancfloyd.endocrine_object_classes/1",
                                                 file = basename(path), classified = nrow(ledger),
                                                 sha256 = builder$sha256_file(path))),
                         file.path(root, "uniform_release.json"), auto_unbox = TRUE)
  }
  write_release(ledger)
  ids <- paste(lookup$case_id, lookup$islet_key, sep = "_")
  files <- file.path(root, "cells", paste0(ids, ".csv"))
  cells <- data.frame(cell_region = c("core", "peri"), phenotype = c("Macrophage", "Alpha cell"))
  data.table::fwrite(cells, files[1])
  data.table::fwrite(cells[1, ], files[2])
  data.table::fwrite(cells[FALSE, ], files[3])
  features <- data.frame(islet_id = ids, n_endocrine_core = 0L, total_cells_core = c(1L, 1L, 0L),
                         total_cells_peri = c(1L, 0L, 0L))
  feature_path <- file.path(root, "barlow_islet_features.csv")
  data.table::fwrite(features[3:1, ], feature_path)
  comp <- data.frame(`Case ID` = lookup$case_id, islet_key = lookup$islet_key,
                     total_cells_core = features$total_cells_core, total_cells_peri = features$total_cells_peri,
                     `prop_All endocrine cells` = c(0, 0, NA_real_), check.names = FALSE)
  prepared <- list(comp = comp, targets_all = comp, markers_all = comp, core_area = comp)
  parents <- data.frame(case_id = 42L, islet_key = "Islet_2")
  check <- function() builder$validate_reviewed_object_cohort(root, prepared, "Alpha cell", outlines, parents)
  expect_equal(check(), 3L)
  wrong <- ledger
  wrong$qc_endocrine_core_cells[2] <- wrong$qc_endocrine_Beta_cell[2] <- 1L  # one qualifying cell: a Single
  write_release(wrong)
  expect_error(check(), "class rule")
  write_release(ledger, schema = "pancfloyd.single_object_membership/1")
  expect_error(check(), "superseded object class rule")
  write_release(ledger)
  parents$islet_key <- "Single_99"
  expect_error(check(), "tissue cell associations reference absent cores: 42_Single_99")
  parents$islet_key <- "Islet_2"
  old_outlines <- outlines
  outlines <- outlines[-4, ]
  expect_error(check(), "singles census")
  outlines <- old_outlines
  lookup$qupath_object_id[1] <- "wrong"
  data.table::fwrite(lookup, file.path(root, "islet_spatial_lookup.csv"))
  expect_error(check(), "QuPath UUIDs differ")
  lookup$qupath_object_id[1] <- "c1"
  data.table::fwrite(lookup, file.path(root, "islet_spatial_lookup.csv"))
  prepared$comp[["prop_All endocrine cells"]][3] <- 0
  expect_error(check(), "counts disagree for 42_Cluster_3")
  prepared$comp[["prop_All endocrine cells"]][3] <- NA_real_
  data.table::fwrite(features[-1, ], feature_path)
  expect_error(check(), "feature object IDs disagree: 42_Cluster_1")
  # Removing a footprint from all scientific exports must still fail against the original inventory.
  unlink(files[1])
  prepared <- lapply(prepared, function(t) t[-1, , drop = FALSE])
  expect_error(check(), "drill-down object IDs disagree: 42_Cluster_1")
})

test_that("the release validator applies the endocrine object class rule", {
  validator <- new.env(parent = globalenv())
  sys.source("data/generation/verify_release_data.R", envir = validator)
  root <- tempfile("validated-objects-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  sha <- function(path) digest::digest(file = path, algo = "sha256", serialize = FALSE)
  census_path <- file.path(root, "endocrine_objects_by_donor.csv")
  class_path <- file.path(root, "endocrine_object_classes.csv")
  census <- data.frame(case_id = 42L, islets = 1L, clusters = 1L, singles = 1L, singles_Beta_cell = 1L,
                       singles_Alpha_cell = 0L, singles_Delta_cell = 0L, `singles_CHGAplus_hormone-negative` = 0L,
                       check.names = FALSE)
  ledger <- data.frame(case_id = 42L, object_uuid = c("c1", "i2", "s3"),
                       object_name = c("Cluster_1", "Islet_2", "Single_3"),
                       object_class = c("EndocrineCluster", "Islet", "EndocrineSingle"),
                       core_area_um2 = c(500, 1000, 50), intra_cells = c(4L, 2L, 1L), qc_endocrine_core_cells = c(2L, 2L, 1L),
                       qc_endocrine_Beta_cell = c(0L, 2L, 1L), qc_endocrine_Alpha_cell = c(2L, 0L, 0L),
                       qc_endocrine_Delta_cell = 0L, `qc_endocrine_CHGAplus_hormone-negative` = 0L,
                       check.names = FALSE)
  dir.create(file.path(root, "geometry"))
  geometry_path <- file.path(root, "geometry", "0042.gpkg")
  geometry <- function(owners, empty_peri = FALSE) {
    outlines <- data.frame(
      classification = sprintf('{"name":"%s"}', c("Islet", "Islet", "EndocrineSingle", rep("IsletExpanded", 2))),
      object_class = ledger$object_class[c(1:3, 1:2)],
      name = c(ledger$object_name, paste0(ledger$object_name[1:2], "_exp20um")),
      qupath_object_id = c(ledger$object_uuid, NA, NA),
      parent_core_uuid = c(NA, NA, NA, owners))
    box <- function(x, r) sf::st_polygon(list(rbind(c(x - r, -r), c(x + r, -r), c(x + r, r), c(x - r, r), c(x - r, -r))))
    shapes <- sf::st_sfc(box(0, 2), box(20, 2), box(40, 2), box(0, if (empty_peri) 2 else 4), box(20, 4))
    sf::st_write(sf::st_sf(outlines, geometry = shapes),
                 geometry_path, layer = "segmentation", delete_layer = TRUE, quiet = TRUE)
  }
  # Writes the release's census, class table and uniform_release.json, and returns the manifest as read back.
  write_release <- function(ledger, census, schema = "pancfloyd.single_object_membership/2", object_call = TRUE) {
    utils::write.csv(census, census_path, row.names = FALSE)
    utils::write.csv(ledger, class_path, row.names = FALSE)
    uniform <- list(objects = 2L,
                    single_object_census = list(schema = schema, file = basename(census_path), sha256 = sha(census_path)))
    if (object_call) {
      uniform$object_call <- list(rule = "qc-endocrine", schema = "pancfloyd.endocrine_object_classes/1",
                                  file = basename(class_path), classified = nrow(ledger), sha256 = sha(class_path))
    }
    path <- file.path(root, "uniform_release.json")
    jsonlite::write_json(uniform, path, auto_unbox = TRUE)
    jsonlite::read_json(path, simplifyVector = TRUE)
  }
  check <- function(uniform) validator$check_release_object_classes(root, uniform, "pubapp/R/object_class_rule.R")
  geometry(c("c1", "i2"))
  expect_true(check(write_release(ledger, census)))
  geometry(c("c1", "s3"))
  expect_error(check(write_release(ledger, census)), "exactly one band per Islet or Cluster UUID")
  geometry(c("c1", "c1"))
  expect_error(check(write_release(ledger, census)), "exactly one band per Islet or Cluster UUID")
  geometry(c("c1", "i2"), empty_peri = TRUE)
  expect_error(check(write_release(ledger, census)), "has no positive peri area")
  geometry(c("c1", "i2"))
  # A large object with one qualifying cell is a Single, whatever its area.
  wrong <- ledger
  wrong$qc_endocrine_core_cells[2] <- wrong$qc_endocrine_Beta_cell[2] <- 1L
  expect_error(check(write_release(wrong, census)), "disagree with the class rule")
  # An object without a QC-passing endocrine intra cell has no class and is not served.
  wrong <- ledger
  wrong$qc_endocrine_core_cells[1] <- wrong$qc_endocrine_Alpha_cell[1] <- 0L
  expect_error(check(write_release(wrong, census)), "no qualifying endocrine cell")
  # A Single holds one cell (owner, 2026-12-07).
  wrong <- ledger
  wrong$intra_cells[3] <- 7L
  expect_error(check(write_release(wrong, census)), "Singles hold more than one cell")
  wrong <- census
  wrong$clusters <- 2L
  expect_error(check(write_release(ledger, wrong)), "census of clusters disagrees")
  wrong <- census
  wrong$singles_Beta_cell <- 0L
  wrong$singles_Alpha_cell <- 1L
  expect_error(check(write_release(ledger, wrong)), "census of Beta cell Singles disagrees")
  expect_error(check(write_release(ledger, census, schema = "pancfloyd.single_object_membership/1")),
               "predates the object class rule")
  expect_error(check(write_release(ledger, census, object_call = FALSE)), "under the current rule")
  uniform <- write_release(ledger, census)
  utils::write.csv(transform(census, islets = 2L), census_path, row.names = FALSE)
  expect_error(check(uniform), "differs from the release")
  uniform <- write_release(ledger, census)
  utils::write.csv(ledger[-3, ], class_path, row.names = FALSE)
  expect_error(check(uniform), "class table is missing or differs")
})
