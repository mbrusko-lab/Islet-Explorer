#!/usr/bin/env Rscript
# Build an immutable, self-contained Islet Explorer runtime-data release.
#
# Usage:
#   Rscript scripts/build_release_data.R \
#     --source-root data \
#     --image-root app/shiny_app/www/local_images \
#     --output /path/to/islet-data-v1 \
#     --materialize copy
#
# The output path must not already exist. "copy" is the production default;
# "hardlink" is for space-saving local tests and falls back to copying across
# filesystems. Do not mutate canonical inputs after making a hard-linked build.
# A dirty worktree is rejected; --allow-dirty true exists only for test builds.

`%||%` <- function(x, y) if (is.null(x)) y else x

# Data-release schemas (app/shiny_app/R/01_runtime_data_backend.R has the runtime side). "1" is the frozen
# 15-donor contract (2026-09). "5" (2026-10-22) is the uniform 20-donor contract: the same summaries and
# spatial tables, plus the uniform root's own files and the H5AD's embedding metadata as JSON. Ids 2-4
# belonged to the retired all-donor experiments and are never reused.
RELEASE_SCHEMAS <- c("1", "5")

#' Validate component provenance and unresolved assignments independently of
#' historical review-status flags.
validate_release_components <- function(source_root, uniform) {
  files <- c(manifest = "component_selection.json", audit = "component_selection_audit.json")
  paths <- file.path(source_root, files)
  meta <- uniform$component_selection
  if (is.null(meta) && !any(file.exists(paths))) return(invisible(NULL))
  fail <- function(message) stop("Invalid component evidence: ", message, call. = FALSE)
  if (is.null(meta) || !all(file.exists(paths))) fail("selection metadata and both evidence files are required")
  versions <- c("uniform.component_selection/1", "uniform.component_selection/2")
  if (!is.character(meta$schema) || length(meta$schema) != 1L || !(meta$schema %in% versions)) {
    fail("unsupported selection schema")
  }
  resolved <- identical(meta$schema, "uniform.component_selection/2")
  for (kind in names(files)) {
    if (!identical(meta[[paste0(kind, "_file")]], unname(files[[kind]])) ||
        !identical(meta[[paste0(kind, "_sha256")]], sha256_file(file.path(source_root, files[[kind]])))) {
      fail(paste(kind, "path/hash mismatch"))
    }
  }
  selection <- jsonlite::read_json(paths[[1]], simplifyVector = FALSE)
  audit <- jsonlite::read_json(paths[[2]], simplifyVector = FALSE)
  if (!identical(selection$schema, meta$schema) ||
      !identical(audit$schema, if (resolved) "uniform.component_selection_audit/2" else "uniform.component_selection_audit/1") ||
      !identical(audit$manifest_sha256, meta$manifest_sha256)) fail("audit does not bind the selected manifest")
  if (resolved && (!identical(selection$status, "assignments_resolved") ||
                   !identical(audit$status, "assignments_resolved") ||
                   !identical(meta$status, "assignments_resolved") ||
                   !identical(selection$release_ready, FALSE) ||
                   !identical(audit$release_ready, FALSE) || !identical(meta$release_ready, FALSE))) {
    fail("resolved assignment contract or acceptance status differs")
  }
  policy <- "exact_v19_named_membership_existing_nonendocrine_rules"
  if (resolved && (!identical(selection$resolution_policy, policy) || !identical(audit$resolution_policy, policy))) {
    fail("resolution policy differs")
  }
  tags <- names(selection$images)
  if (!length(tags) || anyDuplicated(tags) || !setequal(tags, names(audit$images)) ||
      !setequal(tags, names(uniform$identity_sha256)) ||
      !identical(as.numeric(uniform$donors), as.numeric(length(tags)))) fail("donor inventory differs")
  count <- function(value) {
    if (!is.numeric(value) || length(value) != 1L || is.na(value) || !is.finite(value) ||
        value < 0 || value != floor(value)) fail("missing or invalid count")
    as.numeric(value)
  }
  source_unresolved_field <- if (resolved) "source_unresolved_endocrine_cells" else "preserved_unresolved_endocrine_cells"
  fields <- c("cells", "preserved_named_endocrine_cells", source_unresolved_field,
              "unresolved_endocrine_cells", "boundary_conflicts",
              if (resolved) c("resolved_nonselected_cells", "unclassified_cells"))
  for (field in fields) {
    total <- sum(vapply(audit$images, function(row) count(row[[field]]), numeric(1)))
    if (count(audit[[field]]) != total) fail(paste(field, "does not equal per-image counts"))
    if (field != "cells" && count(meta[[field]]) != total) fail(paste(field, "differs from assembly"))
  }
  for (tag in tags) {
    row <- audit$images[[tag]]; source <- selection$images[[tag]]
    identity_hash <- row$identity$sha256
    if (!identical(row$image, tag) || !is.character(identity_hash) ||
        length(identity_hash) != 1L || is.na(identity_hash) ||
        !grepl("^[0-9a-f]{64}$", identity_hash) ||
        !identical(identity_hash, uniform$identity_sha256[[tag]])) {
      fail(paste(tag, "identity evidence differs from assembly"))
    }
    if (!identical(row$selected_endocrine_hormone_evidence_replayed, TRUE) ||
        count(row$cells) != count(source$cells) ||
        count(row$preserved_named_endocrine_cells) != count(source$named_endocrine_cells) ||
        count(row[[source_unresolved_field]]) != count(source$unresolved_endocrine_cells)) {
      fail(paste(tag, "does not preserve the selected endocrine source"))
    }
    if ((!resolved && row$unresolved_endocrine_cells < row$preserved_unresolved_endocrine_cells) ||
        row$preserved_named_endocrine_cells + row[[source_unresolved_field]] > row$cells ||
        row$preserved_named_endocrine_cells + row$unresolved_endocrine_cells +
          row$boundary_conflicts > row$cells ||
        (resolved && (row$resolved_nonselected_cells > row$cells - row$preserved_named_endocrine_cells ||
                      row$unclassified_cells > row$cells - row$preserved_named_endocrine_cells))) {
      fail(paste(tag, "component counts contradict the eligible cell census"))
    }
    if (resolved && (!identical(row$status, "assignments_resolved") || !identical(row$release_ready, FALSE))) {
      fail(paste(tag, "resolved assignment status differs"))
    }
    if (resolved && (!identical(row$resolution_policy, policy) ||
                     !identical(row$resolution_marker_state_invariants_passed, TRUE) ||
                     !identical(row$untargeted_identity_invariants_passed, TRUE))) {
      fail(paste(tag, "resolution invariant proof differs"))
    }
  }
  if (count(audit$cells) != count(uniform$cells_analysed) + count(uniform$cells_excluded)) {
    fail("eligible cell count differs from assembly census")
  }
  if (audit$unresolved_endocrine_cells > 0 || audit$boundary_conflicts > 0) {
    stop("Unresolved component assignments prevent release: ", audit$unresolved_endocrine_cells,
         " unresolved object-class cell labels; ", audit$boundary_conflicts,
         " endocrine component boundary conflicts. Resolve the assignments upstream and regenerate the data.",
         call. = FALSE)
  }
  if (resolved) validate_release_endocrine_objects(source_root, uniform, tags)
  invisible(audit)
}

#' A resolved cell assignment does not by itself validate its source objects.
validate_release_endocrine_objects <- function(source_root, uniform, tags) {
  fail <- function(message) stop("Invalid endocrine object proof: ", message, call. = FALSE)
  meta <- uniform$endocrine_object_audit
  path <- file.path(source_root, "endocrine_object_audit.json")
  if (is.null(meta) || !file.exists(path) || !identical(meta$file, basename(path)) ||
      !identical(meta$sha256, sha256_file(path))) fail("missing report or path/hash mismatch")
  proof <- jsonlite::read_json(path, simplifyVector = FALSE)
  if (!identical(meta$schema, "uniform.endocrine_object_audit/2") ||
      !identical(proof$schema, meta$schema) || !identical(proof$audit_mode, "classifier_lineage") ||
      !identical(meta$audit_mode, proof$audit_mode) || !identical(proof$passes, TRUE) ||
      !identical(meta$passes, TRUE) || !identical(proof$classifier_lineage$passes, TRUE) ||
      !identical(proof$run, uniform$run) ||
      !identical(proof$corrected_cell_diagnostic_passes, meta$corrected_cell_diagnostic_passes) ||
      !is.logical(proof$corrected_cell_diagnostic_passes) || length(proof$corrected_cell_diagnostic_passes) != 1L) {
    fail("classifier-lineage result or assembly binding differs")
  }
  images <- proof$classifier_lineage$images
  image_tags <- vapply(images, function(x) x$image %||% "", character(1))
  if (length(image_tags) != length(tags) || anyDuplicated(image_tags) || !setequal(image_tags, tags) ||
      !setequal(unlist(proof$images), tags) || !setequal(names(meta$geometry_sha256), tags)) {
    fail("donor inventory differs")
  }
  valid_hash <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && grepl("^[0-9a-f]{64}$", x)
  expected_inputs <- c(file.path(uniform$run, "typing/levels.csv"),
    unlist(lapply(tags, function(tag) c(file.path(uniform$run, "typing/redsea", paste0(tag, ".parquet")),
      file.path(uniform$run, "typing/context", paste0(tag, ".parquet")),
      file.path(uniform$run, "islets", paste0(tag, ".geojson"))))))
  if (!setequal(names(meta$input_sha256), expected_inputs)) fail("audited input inventory differs")
  for (input in expected_inputs) {
    if (!valid_hash(meta$input_sha256[[input]]) ||
        !identical(meta$input_sha256[[input]], proof$source_sha256[[input]])) fail("audited input hash differs")
  }
  if (!identical(meta$input_sha256[[file.path(uniform$run, "typing/levels.csv")]], uniform$levels_sha256)) {
    fail("positivity levels differ from assembly")
  }
  for (row in images) {
    expected <- meta$input_sha256[[file.path(uniform$run, "islets", paste0(row$image, ".geojson"))]]
    if (length(row$failures) || !identical(row$final_islets_sha256, expected) ||
        !identical(row$reference_islets_sha256, expected) ||
        !identical(meta$geometry_sha256[[row$image]], expected)) fail("final geometry differs")
    for (field in c("reference_islets_sha256", "cell_geometry_sha256", "original_outlines_sha256", "fit_sha256", "mask_sha256")) {
      if (!valid_hash(row[[field]])) fail("missing classifier/geometry provenance hash")
    }
  }
  count_fields <- c("objects", "objects_with_classifier_support", "singles", "singles_with_exact_cell_association",
                    "singles_with_centroid_membership_difference", "split_descendants",
                    "split_descendants_with_multiple_parent_candidates")
  count <- function(x) {
    if (!is.numeric(x) || length(x) != 1L || is.na(x) || !is.finite(x) || x < 0 || x != floor(x)) {
      fail("missing or invalid classifier-lineage count")
    }
    as.numeric(x)
  }
  for (field in count_fields) {
    total <- sum(vapply(images, function(row) count(row[[field]]), numeric(1)))
    if (count(proof$classifier_lineage$totals[[field]]) != total) fail("classifier-lineage counts do not sum")
  }
  for (row in images) {
    if (row$objects != row$objects_with_classifier_support || row$singles != row$singles_with_exact_cell_association ||
        row$singles > row$objects || row$singles_with_centroid_membership_difference > row$singles ||
        row$split_descendants_with_multiple_parent_candidates > row$split_descendants || row$split_descendants > row$objects) {
      fail("classifier-lineage census contradicts a passing result")
    }
  }
  if (count(proof$classifier_lineage$totals$failures) != 0 ||
      count(proof$totals$objects) != count(proof$classifier_lineage$totals$objects)) fail("object census differs")
  for (name in c("classifier_replay", "geometry_provenance")) {
    item <- proof$classifier_lineage[[name]]
    if (!is.character(item$path) || length(item$path) != 1L || !nzchar(item$path) || !valid_hash(item$sha256) ||
        !identical(item$sha256, proof$source_sha256[[item$path]])) fail("missing classifier/geometry proof binding")
  }
  invisible(proof)
}

#' Check final-typing group definitions before materializing a release. Equality
#' of source and release tables cannot detect a shared scientific-definition error.
#' Earlier roots did not declare label_groups; their historical contract is unchanged.
validate_release_label_groups <- function(source_root, aggregate_members,
  vocabulary_path = "app/shiny_app/config/v33_cell_labels.json") {
  diagnostic_files <- c("component_selection.json", "component_selection_audit.json")
  has_component_diagnostic <- any(file.exists(file.path(source_root, diagnostic_files)))
  path <- file.path(source_root, "uniform_release.json")
  if (!file.exists(path)) {
    if (has_component_diagnostic) {
      stop("Invalid component evidence: its uniform manifest is missing.",
           call. = FALSE)
    }
    return(invisible(list(applicable = FALSE)))
  }
  uniform <- jsonlite::read_json(path, simplifyVector = TRUE)
  public_labels <- new.env(parent = baseenv())
  sys.source(file.path(dirname(dirname(vocabulary_path)), "R/public_cell_labels.R"), envir = public_labels)
  if (public_labels$uses_current_cell_vocabulary(uniform))
    public_labels$validate_v33_cell_labels(uniform, source_root, vocabulary_path)
  reviewed <- isTRUE(uniform$review_schema %in% c("uniform.terminal_typing/27", "uniform.terminal_typing/33")) ||
    identical(uniform$status, "reviewed_terminal_typing")
  validate_release_components(source_root, uniform)
  if (is.null(uniform$label_groups)) {
    if (reviewed) stop("Reviewed typing manifest is missing its phenotype groups.", call. = FALSE)
    if (!is.null(uniform$component_selection)) {
      stop("Invalid component evidence: assembly label groups are missing.", call. = FALSE)
    }
    return(invisible(list(applicable = FALSE)))
  }
  labels <- uniform$labels
  if (!is.character(labels) || !length(labels) || anyNA(labels) || any(!nzchar(labels)) || anyDuplicated(labels)) {
    stop("Invalid declared phenotype labels in uniform_release.json", call. = FALSE)
  }
  if (any(grepl("component.boundary", labels, ignore.case = TRUE))) {
    stop("Unresolved component boundary conflicts prevent release.", call. = FALSE)
  }
  endocrine <- uniform$label_groups$endocrine
  if (!is.character(endocrine) || !length(endocrine) || anyNA(endocrine) || anyDuplicated(endocrine) ||
      !all(endocrine %in% labels)) {
    stop("Invalid declared endocrine group in uniform_release.json", call. = FALSE)
  }
  # Owner 2026-11-02: proper endocrine typing must not leave unnamed definitions.
  named_endocrine <- endocrine
  legacy_unnamed <- c("EndocrineCluster", "EndocrineSingle", "Endocrine")
  if (public_labels$uses_current_cell_vocabulary(uniform) && "Endocrine" %in% labels) {
    named_endocrine <- uniform$label_groups$named_endocrine
    expected <- c("Beta cell", "Alpha cell", "Delta cell", "CHGA+ hormone-negative")
    if (!setequal(named_endocrine, expected) || !setequal(endocrine, c(named_endocrine, "Endocrine")))
      stop("v33 broad endocrine membership and named endocrine subtypes must be declared separately.", call. = FALSE)
    legacy_unnamed <- setdiff(legacy_unnamed, "Endocrine")
  }
  unresolved <- union(intersect(labels, legacy_unnamed),
                      intersect(endocrine, c("Islet", "Tissue")))
  if (length(unresolved)) {
    stop("Unresolved endocrine identities prevent release: ", paste(unresolved, collapse = ", "),
         ". Resolve upstream typing and regenerate the candidate; changing aggregate membership is insufficient.",
         call. = FALSE)
  }
  if (identical(uniform$component_selection$schema, "uniform.component_selection/2")) {
    named <- c("Beta cell", "Alpha cell", "Delta cell", "CHGA+ hormone-negative")
    if (!setequal(endocrine, named) || !all(named %in% labels) || "Islet" %in% labels) {
      stop("Resolved component endocrine group must contain exactly the four named types, with no unnamed object labels.",
           call. = FALSE)
    }
  }
  app_members <- aggregate_members("All endocrine cells", labels)
  if (!setequal(endocrine, app_members)) {
    stop("Endocrine group mismatch between upstream data and app aggregate. Upstream only: ",
         paste(setdiff(endocrine, app_members), collapse = ", "), "; app only: ",
         paste(setdiff(app_members, endocrine), collapse = ", "), call. = FALSE)
  }
  invisible(list(applicable = TRUE, endocrine = endocrine, named_endocrine = named_endocrine, reviewed_typing = reviewed))
}

# The same object_class is stored on a core and its derived expansion. Keep
# only the original cores, including Singles, for the anatomical inventory.
reviewed_endocrine_geometry <- function(geom, donor) {
  classes <- c("Islet", "EndocrineCluster", "EndocrineSingle")
  type <- rep(NA_character_, nrow(geom))
  if ("classification" %in% names(geom)) {
    raw <- as.character(geom$classification)
    values <- unique(raw[!is.na(raw)])
    labels <- vapply(values, function(x) as.character(jsonlite::fromJSON(x)$name), character(1))
    type <- unname(labels[raw])
  }
  declared <- type %in% c(classes, "IsletExpanded")
  # A donor may have only Tissue and structural contours after whole-cell fitting.
  if (!any(declared) && all(!geom$object_class %in% classes) &&
      "classification" %in% names(geom) && !anyNA(type) &&
      !any(endsWith(as.character(geom$name), "_exp20um"), na.rm = TRUE)) {
    return(data.frame(case_id = integer(), islet_key = character(), object_class = character(),
                      qupath_object_id = character(), assigned_instanseg_cells = integer()))
  }
  if (!all(c("name", "object_class") %in% names(geom))) {
    stop("Missing reviewed outline identity for donor ", donor, ".", call. = FALSE)
  }
  has_class <- geom$object_class %in% classes
  if (any(declared & !has_class)) {
    stop("Missing reviewed endocrine object class for donor ", donor, ".", call. = FALSE)
  }
  if (any(has_class & (is.na(geom$name) | !nzchar(geom$name)))) {
    stop("Unnamed reviewed endocrine outline for donor ", donor, ".", call. = FALSE)
  }
  expanded <- !is.na(geom$name) & endsWith(as.character(geom$name), "_exp20um")
  if (any(type %in% "IsletExpanded" & !expanded)) {
    stop("Unnamed or invalid reviewed expansion for donor ", donor, ".", call. = FALSE)
  }
  core <- has_class & !expanded
  core_classes <- setNames(geom$object_class[core], geom$name[core])
  parent_class <- unname(core_classes[sub("_exp20um$", "", geom$name[expanded])])
  if (anyNA(parent_class) || any(!parent_class %in% c("Islet", "EndocrineCluster")) ||
      !identical(as.character(parent_class), as.character(geom$object_class[expanded]))) {
    stop("Reviewed expansion references an absent or mismatched core for donor ", donor, ".", call. = FALSE)
  }
  if (!"assigned_instanseg_cells" %in% names(geom)) {
    stop("Missing verified whole-cell counts on reviewed physical outlines for donor ", donor,
         ". Reassemble from the post-fit QuPath export.", call. = FALSE)
  }
  assigned <- geom$assigned_instanseg_cells[core]
  if (!is.numeric(assigned) || any(!is.finite(assigned) | assigned < 1 | assigned != floor(assigned))) {
    stop("Invalid whole-cell fit on reviewed physical outlines for donor ", donor, ".", call. = FALSE)
  }
  uuid <- if ("qupath_object_id" %in% names(geom)) as.character(geom$qupath_object_id) else rep(NA_character_, nrow(geom))
  data.frame(case_id = rep(as.integer(donor), sum(core)), islet_key = geom$name[core],
             object_class = geom$object_class[core], qupath_object_id = uuid[core], assigned_instanseg_cells = assigned)
}

# Anchor all scientific object IDs to the saved outlines, independently of the
# per-cell and feature writers. A disagreement in typing is itself a valid result.
validate_reviewed_object_cohort <- function(source_root, prepared, endocrine, outlines, spatial_parents, named_endocrine = endocrine) {
  key <- function(donor, name) paste(donor, name, sep = "_", recycle0 = TRUE)
  outline_ids <- key(outlines$case_id, outlines$islet_key)
  has_uuid <- !is.na(outlines$qupath_object_id) & nzchar(outlines$qupath_object_id)
  if (anyNA(outlines$case_id) || anyDuplicated(outline_ids) ||
      anyDuplicated(key(outlines$case_id[has_uuid], outlines$qupath_object_id[has_uuid]))) {
    stop("Duplicate or invalid reviewed endocrine outline identity.", call. = FALSE)
  }
  census <- data.table::fread(file.path(source_root, "endocrine_objects_by_donor.csv"))
  classes <- c(islets = "Islet", clusters = "EndocrineCluster", singles = "EndocrineSingle")
  if (anyDuplicated(census$case_id) || !all(outlines$case_id %in% census$case_id)) {
    stop("Reviewed donor census and endocrine outlines disagree.", call. = FALSE)
  }
  for (column in names(classes)) {
    donors <- outlines$case_id[outlines$object_class == classes[[column]]]
    observed <- tabulate(match(donors, census$case_id), nbins = nrow(census))
    if (!identical(as.numeric(observed), as.numeric(census[[column]]))) {
      stop("Reviewed ", column, " census disagrees with saved outlines.", call. = FALSE)
    }
  }
  # The object class rule (owner, 2026-12-07; app/shiny_app/R/object_class_rule.R): every served object, Singles
  # included, agrees with its QC-passing endocrine intra cells and core area, and no object without one is served.
  release <- jsonlite::read_json(file.path(source_root, "uniform_release.json"), simplifyVector = TRUE)
  if (!identical(release$single_object_census$schema, SINGLE_CENSUS_SCHEMA)) {
    stop("The reviewed root was built under a superseded object class rule (Single census ",
         release$single_object_census$schema %||% "absent", ").", call. = FALSE)
  }
  check_object_classes(read_object_classes(source_root, release), census, release, outlines)
  # Singles are inventoried individually in the geometry and donor census.
  # The object plots and per-object cell exports cover Islets and Clusters.
  measured_classes <- outlines$object_class != "EndocrineSingle"
  ids <- outline_ids[measured_classes]
  orphan <- setdiff(key(spatial_parents$case_id, spatial_parents$islet_key), ids)
  if (length(orphan)) {
    stop("Reviewed tissue cell associations reference absent cores: ", paste(head(orphan, 5L), collapse = ", "),
         call. = FALSE)
  }
  compare_ids <- function(actual, source, unique_ids = TRUE) {
    if ((unique_ids && anyDuplicated(actual)) || !setequal(ids, actual)) {
      difference <- union(setdiff(ids, actual), setdiff(actual, ids))
      stop("Reviewed endocrine outline and ", source, " object IDs disagree: ",
           paste(head(difference, 5L), collapse = ", "), call. = FALSE)
    }
  }
  lookup <- data.table::fread(file.path(source_root, "islet_spatial_lookup.csv"), data.table = FALSE)
  lookup_ids <- key(lookup$case_id, lookup$islet_key)
  compare_ids(lookup_ids, "spatial lookup")
  lookup <- lookup[match(ids, lookup_ids), , drop = FALSE]
  if (!identical(as.character(lookup$object_class), as.character(outlines$object_class[measured_classes]))) {
    stop("Reviewed endocrine outline and spatial lookup classes disagree.", call. = FALSE)
  }
  if (!identical(as.numeric(lookup$assigned_instanseg_cells), as.numeric(outlines$assigned_instanseg_cells[measured_classes]))) {
    stop("Reviewed whole-cell fits differ between outlines and spatial lookup.", call. = FALSE)
  }
  expected_uuid <- outlines$qupath_object_id[measured_classes]
  if (any(has_uuid[measured_classes]) &&
      !identical(as.character(lookup$qupath_object_id), as.character(expected_uuid))) {
    stop("Reviewed QuPath UUIDs differ between outlines and spatial lookup.", call. = FALSE)
  }
  files <- list.files(file.path(source_root, "cells"), pattern = "[.]csv$", full.names = TRUE)
  file_ids <- tools::file_path_sans_ext(basename(files))
  compare_ids(file_ids, "drill-down")
  files <- files[match(ids, file_ids)]
  features <- data.table::fread(file.path(source_root, "barlow_islet_features.csv"),
    select = c("islet_id", "total_cells_core", "total_cells_peri", "n_endocrine_core"))
  compare_ids(features$islet_id, "feature")
  features <- features[match(ids, features$islet_id), ]
  for (name in c("comp", "targets_all", "markers_all", "core_area")) {
    table <- prepared[[name]]
    compare_ids(key(table[["Case ID"]], table$islet_key), name, unique_ids = name %in% c("comp", "core_area"))
  }
  comp <- prepared$comp
  comp <- comp[match(ids, key(comp[["Case ID"]], comp$islet_key)), , drop = FALSE]
  for (i in seq_along(files)) {
    cells <- data.table::fread(files[i], select = c("cell_region", "phenotype"))
    if (!all(c("cell_region", "phenotype") %in% names(cells)) ||
        anyNA(cells$phenotype) || any(!cells$cell_region %in% c("core", "peri"))) {
      stop("Invalid reviewed cell records for ", ids[i], ".", call. = FALSE)
    }
    core <- cells$cell_region == "core"
    n_core <- sum(core)
    n_peri <- sum(cells$cell_region == "peri")
    n_endocrine <- sum(core & cells$phenotype %in% endocrine)
    n_named_endocrine <- sum(core & cells$phenotype %in% named_endocrine)
    expected <- if (n_core > 0) n_endocrine / n_core else NA_real_
    if (!isTRUE(nrow(cells) == n_core + n_peri &&
                features$n_endocrine_core[i] == n_named_endocrine &&
                features$total_cells_core[i] == n_core && features$total_cells_peri[i] == n_peri &&
                comp$total_cells_core[i] == n_core && comp$total_cells_peri[i] == n_peri &&
                isTRUE(all.equal(comp[["prop_All endocrine cells"]][i], expected,
                                 tolerance = 1e-7, check.attributes = FALSE)))) {
      stop("Reviewed summary and drill-down counts disagree for ", ids[i], ".", call. = FALSE)
    }
  }
  invisible(length(ids))
}

#' Files copied as they are, by schema: `required` must exist, `optional` are taken when present. A uniform
#' root (uniform_release.json present) must be released as schema 5: under schema 1 the app would run with
#' the frozen 15-donor behaviour (no uniform typing text, no object-count card, no composition-embedding
#' method text) and never say so.
release_workbook_files <- function(source_root) {
  tables <- paste0("workbook_", c("object_scores", "donor_scores", "model", "leiden_stability",
                                 "endpoints", "contrasts", "cluster_composition", "marker_profiles"), ".csv")
  proof <- "workbook_ready.json"
  present <- list.files(source_root, pattern = "^workbook_.*[.]csv$")
  if (!length(present) && !file.exists(file.path(source_root, proof))) return(character())
  if (!setequal(present, tables) || !file.exists(file.path(source_root, proof))) {
    stop("Incomplete cohort workbook tables or missing provenance receipt.", call. = FALSE)
  }
  receipt <- jsonlite::read_json(file.path(source_root, proof), simplifyVector = FALSE)
  if (anyDuplicated(names(receipt$files)) || !setequal(names(receipt$files), tables)) {
    stop("Cohort workbook receipt does not identify all eight tables.", call. = FALSE)
  }
  for (filename in tables) {
    if (!identical(sha256_file(file.path(source_root, filename)), receipt$files[[filename]])) {
      stop("Cohort workbook table differs from its receipt: ", filename, call. = FALSE)
    }
  }
  c(tables, proof)
}

release_passthrough_files <- function(schema, source_root) {
  schema <- as.character(schema)
  if (!(schema %in% RELEASE_SCHEMAS)) {
    stop("Unsupported --schema ", schema, " (supported: ", paste(RELEASE_SCHEMAS, collapse = ", "), ")",
         call. = FALSE)
  }
  uniform <- file.exists(file.path(source_root, "uniform_release.json"))
  if (identical(schema, "1")) {
    if (uniform) {
      stop("The source root is a uniform 20-donor build (uniform_release.json); release it with --schema 5.",
           call. = FALSE)
    }
    return(list(required = c("adata_ins_root.h5ad", "barlow_islet_features.csv", "islet_spatial_lookup.csv",
                             "phenotype_rules.csv", "donor_metadata.csv"),
                optional = character(0)))
  }
  if (!uniform) {
    stop("--schema 5 needs a uniform root: uniform_release.json is missing under ", source_root, call. = FALSE)
  }
  list(required = c("adata_ins_root.h5ad", "barlow_islet_features.csv", "islet_spatial_lookup.csv",
                    "donor_metadata.csv", "uniform_release.json", "endocrine_objects_by_donor.csv",
                    "protein_phenotype_rules.csv", release_workbook_files(source_root)),
       optional = c("macrophage_intra_reportability.csv", "phenotype_rules.csv", "component_selection.json", "component_selection_audit.json",
                    "endocrine_object_audit.json", "endocrine_object_classes.csv"))
}

# The image bundle: every file of the image tree plus, for each OME-TIFF that is a symlink, the XML and
# offsets sidecars beside its target (a uniform root links its TIFFs from other roots and carries no sidecars;
# the Viewer loads faster with the offsets). One row per released file: its path in the release and the
# file it is copied from. A complete tree (the frozen local_images) comes out as it is.
IMAGE_SIDECAR_SUFFIXES <- c(".ome.xml", ".ome.tiff.offsets.json", ".offsets.json")
release_image_files <- function(image_root) {
  root <- normalizePath(image_root, mustWork = TRUE)
  files <- tree_files(root)
  rel <- substring(files, nchar(root) + 2L)
  out <- data.frame(relative_path = rel, source = files, stringsAsFactors = FALSE)
  for (i in grep("[.]ome[.]tiff?$", rel, ignore.case = TRUE)) {
    target <- normalizePath(files[[i]], mustWork = TRUE)
    source_stem <- sub("[.]ome[.]tiff?$", "", basename(target), ignore.case = TRUE)
    release_stem <- sub("[.]ome[.]tiff?$", "", rel[[i]], ignore.case = TRUE)
    for (suffix in IMAGE_SIDECAR_SUFFIXES) {
      sidecar_rel <- paste0(release_stem, suffix)
      sidecar_src <- file.path(dirname(target), paste0(source_stem, suffix))
      if (!(sidecar_rel %in% out$relative_path) && file.exists(sidecar_src)) {
        out <- rbind(out, data.frame(relative_path = sidecar_rel, source = sidecar_src,
                                     stringsAsFactors = FALSE))
      }
    }
  }
  out <- out[order(out$relative_path, method = "radix"), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' The digest the materialized image tree will have (sha256_tree() of the copy), computed from the sources.
sha256_image_bundle <- function(image_root) {
  bundle <- release_image_files(image_root)
  records <- vapply(seq_len(nrow(bundle)), function(i) {
    paste(bundle$relative_path[[i]], sha256_file(bundle$source[[i]]), sep = "  ")
  }, character(1))
  digest::digest(paste(records, collapse = "\n"), algo = "sha256", serialize = FALSE)
}

#' GDAL data source for a GeoJSON file: the path, or GDAL's gzip virtual file system for a compressed one (a
#' uniform root carries only gson/*.geojson.gz; the app's loader reads them the same way).
release_geometry_dsn <- function(path) {
  path <- normalizePath(path, mustWork = TRUE)
  if (grepl("[.]gz$", path)) paste0("/vsigzip/", path) else path
}
# The sources are read whole, and one feature can exceed GDAL's default single-feature limit for GeoJSON
# (OGR_GEOJSON_MAX_OBJ_SIZE): the v20 root's largest Collagen IV polygon (Aab_6505) is about 25 MB of GeoJSON, and
# the read failed with "GeoJSON object too complex/large". Lift the limit for this process (the parity check
# loads this file too).
Sys.setenv(OGR_GEOJSON_MAX_OBJ_SIZE = "0")

#' The H5AD bridge returns one-dimensional arrays; JSON has plain vectors. Applied before writing and before
#' comparing, so the release's metadata equals the source's after one round trip.
release_plain_list <- function(x) {
  if (is.list(x)) return(lapply(x, release_plain_list))
  if (is.array(x) && length(dim(x)) == 1L) return(as.vector(x))
  x
}

#' summary/embedding_metadata.json: the H5AD `uns` records prep_data() returns (composition_embedding,
#' protein_embedding), which production reads back through islet_read_embedding_metadata().
write_embedding_metadata <- function(master, target) {
  dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
  meta <- release_plain_list(list(composition_embedding = master$composition_embedding,
                                  protein_embedding = master$protein_embedding))
  # 17 significant digits: every double reads back as the value the H5AD holds.
  jsonlite::write_json(meta, target, auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null",
                       digits = I(17))
  invisible(target)
}

parse_args <- function(args) {
  out <- list(materialize = "copy", schema = "1", allow_dirty = "false")
  i <- 1L
  while (i <= length(args)) {
    arg <- args[[i]]
    if (!startsWith(arg, "--")) stop("Unexpected argument: ", arg, call. = FALSE)
    if (grepl("=", arg, fixed = TRUE)) {
      bits <- strsplit(sub("^--", "", arg), "=", fixed = TRUE)[[1]]
      key <- bits[[1]]
      value <- paste(bits[-1], collapse = "=")
    } else {
      key <- sub("^--", "", arg)
      i <- i + 1L
      if (i > length(args)) stop("Missing value for --", key, call. = FALSE)
      value <- args[[i]]
    }
    out[[gsub("-", "_", key, fixed = TRUE)]] <- value
    i <- i + 1L
  }
  out
}

script_path <- function() {
  arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (!length(arg)) return(normalizePath("scripts/build_release_data.R", mustWork = TRUE))
  normalizePath(sub("^--file=", "", arg[[1]]), mustWork = TRUE)
}

require_packages <- function(packages) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop("Missing builder packages: ", paste(missing, collapse = ", "), call. = FALSE)
  }
}

sha256_file <- function(path) {
  digest::digest(file = path, algo = "sha256", serialize = FALSE)
}

tree_files <- function(root) {
  files <- list.files(root, recursive = TRUE, full.names = TRUE,
                      all.files = TRUE, no.. = TRUE)
  files[file.info(files)$isdir %in% FALSE]
}

sha256_tree <- function(root) {
  files <- tree_files(root)
  rel <- substring(files, nchar(normalizePath(root, mustWork = TRUE)) + 2L)
  # Byte order, as the runtime's .islet_sha256_tree(): the digest must not depend on the host's locale.
  ord <- order(rel, method = "radix")
  records <- vapply(ord, function(i) paste(rel[[i]], sha256_file(files[[i]]), sep = "  "),
                    character(1))
  digest::digest(paste(records, collapse = "\n"), algo = "sha256", serialize = FALSE)
}

copy_one <- function(source, target, mode) {
  dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
  source_real <- normalizePath(source, mustWork = TRUE)
  ok <- FALSE
  if (identical(mode, "hardlink")) {
    ok <- isTRUE(file.link(source_real, target))
  }
  if (!ok) ok <- isTRUE(file.copy(source_real, target, overwrite = FALSE, copy.mode = TRUE))
  if (!ok) stop("Could not materialize ", source, " -> ", target, call. = FALSE)
  invisible(target)
}

copy_tree <- function(source, target, mode) {
  if (!dir.exists(source)) stop("Required runtime directory is missing: ", source, call. = FALSE)
  dir.create(target, recursive = TRUE, showWarnings = FALSE)
  files <- tree_files(source)
  root <- normalizePath(source, mustWork = TRUE)
  for (file in files) {
    rel <- substring(file, nchar(root) + 2L)
    copy_one(file, file.path(target, rel), mode)
  }
  invisible(target)
}

sql_string <- function(con, value) as.character(DBI::dbQuoteString(con, value))

write_frame_parquet <- function(con, frame, target, view_name) {
  dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
  duckdb::duckdb_register(con, view_name, as.data.frame(frame))
  on.exit(try(duckdb::duckdb_unregister(con, view_name), silent = TRUE), add = TRUE)
  DBI::dbExecute(con, paste0(
    "COPY (SELECT * FROM ", as.character(DBI::dbQuoteIdentifier(con, view_name)), ") TO ",
    sql_string(con, normalizePath(target, mustWork = FALSE)),
    " (FORMAT PARQUET, COMPRESSION ZSTD)"
  ))
  duckdb::duckdb_unregister(con, view_name)
  on.exit(NULL, add = FALSE)
  invisible(target)
}

csv_to_parquet <- function(con, source, target, character_case_id = FALSE,
                           preserve_blank_islet_name = FALSE) {
  dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
  types <- if (character_case_id) ", types={'case_id':'VARCHAR'}" else ""
  # fread(), used by the legacy donor-tissue path, keeps empty character
  # islet_name values as strings. Do not change numeric-field null handling.
  blank_strings <- if (preserve_blank_islet_name) ", force_not_null=['islet_name']" else ""
  sql <- paste0(
    "COPY (SELECT * FROM read_csv(", sql_string(con, normalizePath(source, mustWork = TRUE)),
    ", header=true, sample_size=-1", types, blank_strings, ")) TO ",
    sql_string(con, normalizePath(target, mustWork = FALSE)),
    " (FORMAT PARQUET, COMPRESSION ZSTD)"
  )
  DBI::dbExecute(con, sql)
  invisible(target)
}

parquet_rows <- function(con, path) {
  as.numeric(DBI::dbGetQuery(con, paste0(
    "SELECT count(*) AS n FROM read_parquet(",
    sql_string(con, normalizePath(path, mustWork = TRUE)), ")"
  ))$n[[1]])
}

file_artifact <- function(path, root, row_count = NULL, columns = NULL,
                          startup_verify = TRUE) {
  rel <- substring(normalizePath(path, mustWork = TRUE),
                   nchar(normalizePath(root, mustWork = TRUE)) + 2L)
  out <- list(
    type = "file", relative_path = rel,
    bytes = unname(file.info(path)$size), sha256 = sha256_file(path),
    startup_verify = startup_verify
  )
  if (!is.null(row_count)) out$row_count <- unname(as.numeric(row_count))
  if (!is.null(columns)) out$columns <- as.list(as.character(columns))
  out
}

tree_artifact <- function(path, root, startup_verify = TRUE) {
  files <- tree_files(path)
  rel <- substring(normalizePath(path, mustWork = TRUE),
                   nchar(normalizePath(root, mustWork = TRUE)) + 2L)
  list(
    type = "tree", relative_path = rel, file_count = length(files),
    bytes = unname(sum(file.info(files)$size)), sha256 = sha256_tree(path),
    startup_verify = startup_verify
  )
}

build_release <- function(options) {
  repo_root <- dirname(dirname(script_path()))
  git_commit <- tryCatch(system2("git", c("-C", repo_root, "rev-parse", "HEAD"),
                                 stdout = TRUE, stderr = FALSE)[[1]],
                         error = function(e) NA_character_)
  git_dirty <- tryCatch(length(system2("git", c("-C", repo_root, "status", "--porcelain"),
                                       stdout = TRUE, stderr = FALSE)) > 0,
                        error = function(e) NA)
  allow_dirty <- tolower(options$allow_dirty %||% "false") %in% c("1", "true", "yes")
  if (isTRUE(git_dirty) && !allow_dirty) {
    stop("Refusing to build a release from a dirty Git worktree. Commit/tag the intended ",
         "reviewer release, or use --allow-dirty true only for a non-production test.",
         call. = FALSE)
  }
  source_root <- normalizePath(options$source_root %||% file.path(repo_root, "data"),
                               mustWork = TRUE)
  image_root <- normalizePath(options$image_root %||%
                                file.path(repo_root, "app", "shiny_app", "www", "local_images"),
                              mustWork = TRUE)
  if (is.null(options$output) || !nzchar(options$output)) {
    stop("--output is required and must name a new versioned release directory.", call. = FALSE)
  }
  output <- normalizePath(options$output, mustWork = FALSE)
  if (file.exists(output) || dir.exists(output)) {
    stop("Output already exists; release builds never overwrite: ", output, call. = FALSE)
  }
  mode <- tolower(options$materialize %||% "copy")
  if (!(mode %in% c("hardlink", "copy"))) {
    stop("--materialize must be hardlink or copy", call. = FALSE)
  }
  schema <- as.character(options$schema %||% "1")
  passthrough <- release_passthrough_files(schema, source_root)

  parent <- dirname(output)
  if (!dir.exists(parent) && !dir.create(parent, recursive = TRUE, showWarnings = FALSE)) {
    stop("Cannot create output parent: ", parent, call. = FALSE)
  }
  staging <- tempfile(pattern = paste0(".", basename(output), ".building-"), tmpdir = parent)
  if (!dir.create(staging, recursive = FALSE)) stop("Cannot create staging directory", call. = FALSE)
  promoted <- FALSE
  on.exit(if (!promoted && dir.exists(staging)) unlink(staging, recursive = TRUE), add = TRUE)

  # Load the canonical H5AD through the same reconstruction and prep code used
  # by the app. Do not source 00_globals.R: it initializes the complete UI stack.
  data_root <<- source_root
  data_path <<- function(...) file.path(data_root, ...)
  master_path <<- data_path("master_results.xlsx")
  h5ad_path <<- data_path("islet_explorer.h5ad")
  project_root <<- repo_root
  if (!exists("%||%", mode = "function")) {
    assign("%||%", function(x, y) if (is.null(x)) y else x, envir = globalenv())
  }
  suppressPackageStartupMessages({
    library(dplyr)
    library(tidyr)
    library(readxl)
  })
  source(file.path(repo_root, "app", "shiny_app", "R", "utils_safe_join.R"), local = globalenv())
  source(file.path(repo_root, "app", "shiny_app", "R", "01_runtime_data_backend.R"), local = globalenv())
  source(file.path(repo_root, "app", "shiny_app", "R", "data_loading.R"), local = globalenv())
  source(file.path(repo_root, "app", "shiny_app", "R", "object_class_rule.R"), local = globalenv())
  # prep_data() adds the phenotype group aggregates ("All endocrine cells", "All T cells", "All macrophages"; app
  # commit 82ce23e), whose root-aware helpers live in 00_globals.R. Evaluate exactly those definitions, as
  # verify_release_parity.R does, rather than the UI stack.
  aggregate_names <- c("MACROPHAGE_LABEL_PATTERN", "MACROPHAGE_KEY_PATTERN", "is_macrophage_label",
                       "root_phenotype_labels", "root_has_marker_profile_labels", "TOP_MARKER_BASE",
                       "CD45_RULE_LABEL", "CD45_TOP_MARKER_LABEL", "root_has_top_marker_labels",
                       "root_cd45_is_rule_label", "top_marker_labels", "PHENOTYPE_GROUP_AGGREGATES",
                       "UNCLASSIFIED_KEYS", "UNCLASSIFIED_PARENT", "UNCLASSIFIED_RAW_TO_KEY",
                       "unclassified_collapse", "phenotype_is_unclassified",
                       "phenotype_group", "phenotype_is_conflict", "is_phenotype_aggregate", "phenotype_aggregate_members",
                       "phenotype_aggregates_for", "add_phenotype_aggregate_columns")
  for (expr in parse(file.path(repo_root, "app", "shiny_app", "R", "00_globals.R"))) {
    if (is.call(expr) && identical(expr[[1]], as.name("<-")) && is.symbol(expr[[2]]) &&
        as.character(expr[[2]]) %in% aggregate_names) eval(expr, globalenv())
  }
  missing <- aggregate_names[!vapply(aggregate_names, exists, logical(1), envir = globalenv(), inherits = FALSE)]
  if (length(missing)) stop("App definitions missing from 00_globals.R: ", paste(missing, collapse = ", "), call. = FALSE)

  label_groups <- validate_release_label_groups(source_root, phenotype_aggregate_members,
    file.path(repo_root, "app/shiny_app/config/v33_cell_labels.json"))
  master <- load_master_h5ad(h5ad_path)
  if (is.null(master)) stop("Canonical H5AD could not be reconstructed", call. = FALSE)
  prepared <- prep_data(master)

  con <- DBI::dbConnect(duckdb::duckdb(), dbdir = ":memory:", bigint = "numeric",
                        config = list(threads = "2", preserve_insertion_order = "false"))
  on.exit(if (!is.null(con)) try(DBI::dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)
  artifacts <- list()

  summary_map <- c(
    core_area = "summary/core_area.parquet",
    targets_all = "summary/targets.parquet",
    markers_all = "summary/markers.parquet",
    comp = "summary/islets.parquet",
    combined_pairs = "summary/combined_pairs.parquet"
  )
  for (name in names(summary_map)) {
    target <- file.path(staging, summary_map[[name]])
    write_frame_parquet(con, prepared[[name]], target, paste0("summary_", name))
    artifacts[[name]] <- file_artifact(target, staging, nrow(prepared[[name]]),
                                       names(prepared[[name]]))
  }
  if (identical(schema, "5")) {
    target <- file.path(staging, "summary", "embedding_metadata.json")
    write_embedding_metadata(master, target)
    artifacts$embedding_metadata <- file_artifact(target, staging)
  }

  conversions <- list(
    cell_distance = c("cell_distance.csv", "spatial/cell_distance.parquet"),
    signed_distance_kde = c("signed_distance_kde.csv", "spatial/signed_distance_kde.parquet")
  )
  for (name in names(conversions)) {
    src <- file.path(source_root, conversions[[name]][[1]])
    if (!file.exists(src)) stop("Required source is missing: ", src, call. = FALSE)
    target <- file.path(staging, conversions[[name]][[2]])
    csv_to_parquet(con, src, target, character_case_id = TRUE)
    artifacts[[name]] <- file_artifact(target, staging, parquet_rows(con, target))
  }

  donor_dir <- file.path(source_root, "donors")
  donor_files <- sort(list.files(donor_dir, pattern = "[.]csv$", full.names = TRUE))
  if (!length(donor_files)) stop("No per-donor tissue CSVs found under ", donor_dir, call. = FALSE)
  tissue_rows <- 0
  spatial_parents <- list()
  for (src in donor_files) {
    donor <- sub("[.]csv$", "", basename(src))
    if (!grepl("^[A-Za-z0-9._-]+$", donor)) stop("Unsafe donor filename: ", basename(src))
    target <- file.path(staging, "spatial", "tissue", paste0("case_id=", donor),
                        paste0(donor, ".parquet"))
    csv_to_parquet(con, src, target, preserve_blank_islet_name = TRUE)
    if (isTRUE(label_groups$reviewed_typing)) {
      parent_names <- DBI::dbGetQuery(con, paste0("SELECT DISTINCT islet_name FROM read_parquet(",
        sql_string(con, target), ") WHERE islet_name IS NOT NULL AND islet_name <> ''"))$islet_name
      spatial_parents[[donor]] <- data.frame(case_id = rep(as.integer(donor), length(parent_names)), islet_key = parent_names)
    }
    tissue_rows <- tissue_rows + parquet_rows(con, target)
  }
  artifacts$donor_tissue <- tree_artifact(file.path(staging, "spatial", "tissue"), staging)
  artifacts$donor_tissue$row_count <- tissue_rows

  json_dir <- file.path(source_root, "json")
  gson_dir <- file.path(source_root, "gson")
  json_sources <- list.files(json_dir, pattern = "[.]geojson$", full.names = TRUE)
  gson_sources <- list.files(gson_dir, pattern = "[.]geojson[.]gz$", full.names = TRUE)
  donor_ids <- sort(unique(sub("[.]geojson([.]gz)?$", "",
                               basename(c(json_sources, gson_sources)))))
  geometry_sources <- vapply(donor_ids, function(donor) {
    plain <- file.path(json_dir, paste0(donor, ".geojson"))
    zipped <- file.path(gson_dir, paste0(donor, ".geojson.gz"))
    if (file.exists(plain)) plain else zipped
  }, character(1))
  if (!length(geometry_sources)) stop("No segmentation GeoJSON sources found", call. = FALSE)
  reuse_geometry <- options$reuse_geometry_root
  verified_geometry <- NULL
  if (!is.null(reuse_geometry)) {
    prior_manifest <- file.path(reuse_geometry,"manifest.json")
    if (is.null(options$reuse_geometry_manifest_sha256) ||
        !identical(sha256_file(prior_manifest),options$reuse_geometry_manifest_sha256))
      stop("Unverified previous data manifest for geometry reuse.",call.=FALSE)
    prior <- jsonlite::read_json(prior_manifest,simplifyVector=FALSE)
    verified_geometry <- prior$artifacts$geometry
    previous_geom <- file.path(reuse_geometry,verified_geometry$relative_path)
    if (!identical(sha256_tree(previous_geom),verified_geometry$sha256))
      stop("Previous GeoPackage tree differs from its manifest.",call.=FALSE)
    inputs <- stats::setNames(vapply(prior$canonical_sources,function(x)x$sha256,character(1)),
                              vapply(prior$canonical_sources,function(x)x$path,character(1)))
    for (src in geometry_sources) {
      relative <- substring(normalizePath(src),nchar(source_root)+2L)
      if (!identical(sha256_file(src),unname(inputs[relative])))
        stop("Geometry source differs from previously materialized input: ",relative,call.=FALSE)
    }
    if (length(geometry_sources)!=verified_geometry$file_count)
      stop("Current and previous geometry donor counts differ.",call.=FALSE)
  }
  geometry_counts <- list()
  reviewed_outlines <- list()
  for (src in geometry_sources) {
    donor <- sub("[.]geojson([.]gz)?$", "", basename(src))
    target <- file.path(staging, "geometry", paste0(donor, ".gpkg"))
    dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
    # Each feature keeps its stored type (no promotion of a POLYGON / MULTIPOLYGON mix), as the app reads it.
    if (is.null(reuse_geometry)) {
      geom <- sf::st_read(release_geometry_dsn(src), quiet = TRUE, options = "ARRAY_AS_STRING=YES",
                          promote_to_multi = FALSE)
      sf::st_crs(geom) <- NA
      sf::st_write(geom, target, layer = "segmentation", driver = "GPKG",
                   layer_options = "SPATIAL_INDEX=YES", quiet = TRUE)
      geometry_counts[[donor]] <- nrow(geom)
    } else {
      copy_one(file.path(previous_geom,basename(target)),target,mode)
      geometry_counts[[donor]] <- verified_geometry$feature_counts[[donor]]
      if (is.null(geometry_counts[[donor]])) stop("Missing verified feature count for ",donor)
      if (isTRUE(label_groups$reviewed_typing)) {
        geom <- sf::st_read(target,layer="segmentation",quiet=TRUE,promote_to_multi=FALSE)
        stopifnot(nrow(geom)==geometry_counts[[donor]])
      }
    }
    if (isTRUE(label_groups$reviewed_typing)) {
      check_v33_band_geometry(geom, donor)
      reviewed_outlines[[donor]] <- reviewed_endocrine_geometry(geom, donor)
    }
  }
  if (isTRUE(label_groups$reviewed_typing)) {
    validate_reviewed_object_cohort(source_root, prepared, label_groups$endocrine,
                                    do.call(rbind, reviewed_outlines), do.call(rbind, spatial_parents),
                                    named_endocrine = label_groups$named_endocrine)
  }
  artifacts$geometry <- tree_artifact(file.path(staging, "geometry"), staging)
  artifacts$geometry$feature_counts <- geometry_counts

  passthrough_files <- c(
    passthrough$required,
    passthrough$optional[file.exists(file.path(source_root, passthrough$optional))]
  )
  for (rel in passthrough_files) {
    src <- file.path(source_root, rel)
    if (!file.exists(src)) stop("Required runtime file is missing: ", src, call. = FALSE)
    target <- file.path(staging, rel)
    copy_one(src, target, mode)
    key <- sub("[.][^.]+$", "", basename(rel))
    artifacts[[key]] <- file_artifact(target, staging)
  }
  copy_tree(file.path(source_root, "cells"), file.path(staging, "cells"), mode)
  artifacts$cells <- tree_artifact(file.path(staging, "cells"), staging)

  # Images are part of the release and are available through data_path("images").
  # Their 100+ GiB tree hash is recorded, but startup does not re-read all TIFFs;
  # the deployment verifier performs that full check before promotion.
  image_bundle <- release_image_files(image_root)
  for (i in seq_len(nrow(image_bundle))) {
    copy_one(image_bundle$source[[i]], file.path(staging, "images", image_bundle$relative_path[[i]]), mode)
  }
  artifacts$images <- tree_artifact(file.path(staging, "images"), staging,
                                    startup_verify = FALSE)
  expected_images <- sum(grepl("[.]ome[.]tiff?$", image_bundle$relative_path, ignore.case = TRUE))
  artifacts$images$ome_tiff_count <- expected_images

  source_files <- c(
    h5ad_path, file.path(source_root, "cell_distance.csv"),
    file.path(source_root, "signed_distance_kde.csv"), donor_files,
    unname(geometry_sources), file.path(source_root, passthrough_files)
  )
  source_files <- unique(source_files[file.exists(source_files)])
  source_hashes <- lapply(source_files, function(path) list(
    path = substring(normalizePath(path), nchar(source_root) + 2L),
    bytes = unname(file.info(path)$size), sha256 = sha256_file(path)
  ))

  manifest <- list(
    schema_version = schema,
    created_at_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
    builder = "scripts/build_release_data.R",
    materialization_mode = mode,
    git_commit = git_commit,
    git_dirty = git_dirty,
    # The OME-TIFF count in images/, which deploy/generate-release-manifest.sh takes as the reviewed
    # EXPECTED_IMAGES and deploy/verify-release.sh checks against the staged files.
    expected_images = expected_images,
    artifacts = artifacts,
    canonical_sources = source_hashes
  )
  jsonlite::write_json(manifest, file.path(staging, "manifest.json"),
                       auto_unbox = TRUE, pretty = TRUE, null = "null", digits = 16)

  DBI::dbDisconnect(con, shutdown = TRUE)
  con <- NULL
  if (!file.rename(staging, output)) stop("Could not promote staging directory to ", output)
  promoted <- TRUE
  message("Release created: ", output)
  message("Schema: ", schema, "; artifacts: ", length(artifacts))
  invisible(output)
}

main <- function() {
  require_packages(c("DBI", "duckdb", "sf", "jsonlite", "digest", "dplyr",
                     "tidyr", "readxl", "anndata"))
  build_release(parse_args(commandArgs(trailingOnly = TRUE)))
}

if (sys.nframe() == 0L) main()
