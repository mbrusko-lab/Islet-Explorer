# ---------- Endocrine object class rule ----------
# Owner rule, 2026-12-07 (the same before and after cell QC): an endocrine object's class counts only its intra whole
# cells that pass cell QC and are Beta, Alpha, Delta or CHGA+ hormone-negative, counted before the 5 µm edge inset.
# No such cell: no class, and the object is not served. One: Single. Two or more: Islet at a calibrated core area of
# at least 962 µm² (the whole core, QC-failed cells included), otherwise Cluster. A Single holds one cell: a Single
# whose outline held other cells takes its one qualifying cell's whole-cell outline, and the other cells leave it. An
# object cut by the acquisition edge is excluded from all counts and not served. The generation applies the rule in
# data/generation/uniform/v33/core_crosswalk.py (classify_object). A release carries one row per served object in
# endocrine_object_classes.csv; the release builder (data/generation/build_release_data.R) and the app loader
# (object_counts.R) check every row, and the census, against the rule.

OBJECT_CLASS_RULE <- "qc-endocrine"
SINGLE_CENSUS_SCHEMA <- "pancfloyd.single_object_membership/2"
OBJECT_CLASS_FILE <- "endocrine_object_classes.csv"
OBJECT_CLASS_SCHEMA <- "pancfloyd.endocrine_object_classes/1"
OBJECT_CLASS_ISLET_AREA_UM2 <- 962
OBJECT_CLASS_PREFIX <- c(Islet = "Islet", EndocrineCluster = "Cluster", EndocrineSingle = "Single")
OBJECT_CLASS_TYPE_COLUMNS <- c("Beta cell" = "qc_endocrine_Beta_cell", "Alpha cell" = "qc_endocrine_Alpha_cell",
                               "Delta cell" = "qc_endocrine_Delta_cell",
                               "CHGA+ hormone-negative" = "qc_endocrine_CHGAplus_hormone-negative")
# The census columns of the Singles of each type (endocrine_objects_by_donor.csv, census schema 2).
OBJECT_CLASS_CENSUS_COLUMNS <- c("Beta cell" = "singles_Beta_cell", "Alpha cell" = "singles_Alpha_cell",
                                 "Delta cell" = "singles_Delta_cell",
                                 "CHGA+ hormone-negative" = "singles_CHGAplus_hormone-negative")
OBJECT_CLASS_FIELDS <- c("case_id", "object_uuid", "object_name", "object_class", "core_area_um2", "intra_cells",
                         "qc_endocrine_core_cells", unname(OBJECT_CLASS_TYPE_COLUMNS))

#' The class the rule gives an object: NA (no class), "EndocrineSingle", "EndocrineCluster" or "Islet".
object_class_rule <- function(qc_endocrine_core_cells, core_area_um2) {
  n <- qc_endocrine_core_cells
  if (!is.numeric(n) || !is.numeric(core_area_um2) || length(n) != length(core_area_um2) || anyNA(n) ||
      any(!is.finite(n) | n < 0 | n != floor(n)) || any(!is.finite(core_area_um2) | core_area_um2 <= 0)) {
    stop("Invalid qualifying cell counts or core areas.", call. = FALSE)
  }
  ifelse(n == 0, NA_character_, ifelse(n == 1, "EndocrineSingle",
         ifelse(core_area_um2 >= OBJECT_CLASS_ISLET_AREA_UM2, "Islet", "EndocrineCluster")))
}

#' Read and verify a release's object class table against its manifest entry (uniform_release.json object_call).
read_object_classes <- function(root, manifest) {
  entry <- manifest$object_call
  if (is.null(entry) || !identical(entry$rule, OBJECT_CLASS_RULE) || !identical(entry$schema, OBJECT_CLASS_SCHEMA) ||
      !identical(entry$file, OBJECT_CLASS_FILE)) {
    stop("The release does not declare its endocrine object classes under the current rule.", call. = FALSE)
  }
  path <- file.path(root, entry$file)
  if (!file.exists(path) ||
      !identical(digest::digest(file = path, algo = "sha256", serialize = FALSE), entry$sha256)) {
    stop("The endocrine object class table is missing or differs from the release.", call. = FALSE)
  }
  utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE, colClasses = c(object_uuid = "character"))
}

#' Check served object classes against the rule, the census and the manifest; stop at the first disagreement.
#' `ledger`: one row per served object (OBJECT_CLASS_FIELDS). `census`: endocrine_objects_by_donor.csv with Singles
#' by type. `outlines` (optional): case_id, islet_key (object name), object_class and qupath_object_id of the
#' released geometry. Returns the ledger invisibly.
check_object_classes <- function(ledger, census, manifest, outlines = NULL) {
  fail <- function(...) stop("Endocrine object classes: ", ..., call. = FALSE)
  if (!all(OBJECT_CLASS_FIELDS %in% names(ledger))) fail("the class table lacks ", paste(
    setdiff(OBJECT_CLASS_FIELDS, names(ledger)), collapse = ", "))
  counts <- ledger[c("intra_cells", "qc_endocrine_core_cells", unname(OBJECT_CLASS_TYPE_COLUMNS))]
  if (nrow(ledger) == 0 || anyNA(ledger[OBJECT_CLASS_FIELDS]) || anyDuplicated(ledger$object_uuid) ||
      !all(vapply(counts, function(x) is.numeric(x) && all(x >= 0 & x == floor(x)), logical(1)))) {
    fail("the class table is empty, incomplete or repeats an object.")
  }
  if (any(rowSums(ledger[unname(OBJECT_CLASS_TYPE_COLUMNS)]) != ledger$qc_endocrine_core_cells)) {
    fail("per-type counts do not add up to the qualifying count.")
  }
  if (any(ledger$intra_cells < ledger$qc_endocrine_core_cells)) fail("an object holds fewer cells than qualify.")
  expected <- object_class_rule(as.numeric(ledger$qc_endocrine_core_cells), as.numeric(ledger$core_area_um2))
  if (anyNA(expected)) fail(sum(is.na(expected)), " served objects have no qualifying endocrine cell.")
  wrong <- expected != ledger$object_class
  if (any(wrong)) fail(sum(wrong), " objects disagree with the class rule, e.g. ", ledger$object_uuid[which(wrong)[1]])
  crowded <- ledger$object_class == "EndocrineSingle" & ledger$intra_cells != 1
  if (any(crowded)) fail(sum(crowded), " Singles hold more than one cell, e.g. ", ledger$object_uuid[which(crowded)[1]])
  prefix <- sub("_[0-9]+$", "", ledger$object_name)
  if (any(prefix != OBJECT_CLASS_PREFIX[ledger$object_class]) || anyDuplicated(paste(ledger$case_id, ledger$object_name))) {
    fail("an object name does not match its class or repeats within a subject.")
  }
  owners <- ledger$object_class != "EndocrineSingle"
  entry <- manifest$object_call
  if (!identical(as.numeric(entry$classified), as.numeric(nrow(ledger))) ||
      !identical(as.numeric(manifest$objects), as.numeric(sum(owners)))) {
    fail("the class table disagrees with the release's object totals.")
  }
  donors <- as.character(census$case_id)
  if (!setequal(as.character(ledger$case_id), donors) || anyDuplicated(donors)) fail("subjects differ from the census.")
  tally <- function(keep) as.numeric(tabulate(match(as.character(ledger$case_id[keep]), donors), nbins = length(donors)))
  singles <- ledger$object_class == "EndocrineSingle"
  classes <- c(islets = "Islet", clusters = "EndocrineCluster", singles = "EndocrineSingle")
  for (column in names(classes)) {
    if (!identical(tally(ledger$object_class == classes[[column]]), as.numeric(census[[column]]))) {
      fail("the census of ", column, " disagrees with the class table.")
    }
  }
  for (type in names(OBJECT_CLASS_TYPE_COLUMNS)) {
    census_column <- OBJECT_CLASS_CENSUS_COLUMNS[[type]]
    if (!identical(tally(singles & ledger[[OBJECT_CLASS_TYPE_COLUMNS[[type]]]] == 1), as.numeric(census[[census_column]]))) {
      fail("the census of ", type, " Singles disagrees with the class table.")
    }
  }
  if (!is.null(outlines)) {
    served <- paste(ledger$case_id, ledger$object_uuid)
    drawn <- paste(outlines$case_id, outlines$qupath_object_id)
    if (anyNA(outlines$qupath_object_id) || anyDuplicated(drawn) || !setequal(served, drawn)) {
      fail("the released outlines and the class table hold different objects.")
    }
    at <- match(served, drawn)
    if (any(outlines$object_class[at] != ledger$object_class) || any(outlines$islet_key[at] != ledger$object_name)) {
      fail("an outline's class or name disagrees with the class table.")
    }
  }
  invisible(ledger)
}

check_v33_band_geometry <- function(geom, donor, ledger = NULL) {
  fail <- function(...) stop("Endocrine bands for subject ", donor, ": ", ..., call. = FALSE)
  fields <- c("classification", "object_class", "name", "qupath_object_id", "parent_core_uuid")
  if (!all(fields %in% names(geom))) fail("missing outline or band UUID fields.")
  raw <- as.character(geom$classification)
  keys <- unique(raw[!is.na(raw) & nzchar(raw)])
  labels <- vapply(keys, function(x) as.character(jsonlite::fromJSON(x)$name), character(1))
  kind <- labels[match(raw, keys)]
  band <- kind %in% "IsletExpanded"
  parent <- as.character(geom$parent_core_uuid)
  named_band <- endsWith(as.character(geom$name), "_exp20um")
  if (any((!is.na(parent) & nzchar(parent) | named_band %in% TRUE) != band)) {
    fail("an expansion is missing its classification or its owner reference.")
  }
  core_classes <- names(OBJECT_CLASS_PREFIX)
  owner_classes <- setdiff(core_classes, "EndocrineSingle")
  core <- !band & geom$object_class %in% core_classes
  core_uuid <- as.character(geom$qupath_object_id[core])
  owner <- core & geom$object_class %in% owner_classes
  owner_uuid <- as.character(geom$qupath_object_id[owner])
  band_owner <- parent[band]
  if (anyNA(core_uuid) || any(!nzchar(core_uuid)) || anyDuplicated(core_uuid)) fail("missing or duplicate core UUID.")
  if (anyNA(band_owner) || any(!nzchar(band_owner)) || anyDuplicated(band_owner) ||
      !setequal(band_owner, owner_uuid)) {
    fail("expected exactly one band per Islet or Cluster UUID and no other bands.")
  }
  at <- match(band_owner, owner_uuid)
  if (anyNA(geom$object_class[band]) || anyNA(geom$name[band]) || anyNA(geom$name[owner]) ||
      any(geom$object_class[band] != geom$object_class[owner][at]) ||
      any(geom$name[band] != paste0(geom$name[owner][at], "_exp20um"))) {
    fail("a band's name or class disagrees with its owner.")
  }
  if (inherits(geom, "sf") && length(band_owner)) {
    shapes <- sf::st_set_crs(sf::st_geometry(geom), NA)
    inner <- shapes[which(owner)[at]]
    combined <- shapes[band]
    valid <- c(sf::st_is_valid(inner), sf::st_is_valid(combined))
    have_area <- c(as.numeric(sf::st_area(inner)), as.numeric(sf::st_area(combined)))
    if (anyNA(valid) || !all(valid) || any(!is.finite(have_area) | have_area <= 0)) {
      fail("a core or band is invalid or has no area.")
    }
    for (i in seq_along(band_owner)) {
      outside <- sf::st_difference(inner[i], combined[i])
      peri <- sf::st_difference(combined[i], inner[i])
      if (sum(as.numeric(sf::st_area(outside))) > 1e-8 || sum(as.numeric(sf::st_area(peri))) <= 0) {
        fail("band for ", band_owner[[i]], " does not contain its core or has no positive peri area.")
      }
    }
  }
  if (!is.null(ledger)) {
    roster <- ledger[as.integer(ledger$case_id) == as.integer(donor), , drop = FALSE]
    at <- match(core_uuid, roster$object_uuid)
    if (!setequal(core_uuid, roster$object_uuid) || anyNA(at) || anyNA(geom$name[core]) ||
        any(geom$object_class[core] != roster$object_class[at]) || any(geom$name[core] != roster$object_name[at])) {
      fail("the geometry and class ledger disagree.")
    }
  }
  invisible(TRUE)
}

check_v33_published_bands <- function(root, ledger, check_area = FALSE) {
  files <- sort(list.files(file.path(root, "geometry"), pattern = "[.]gpkg$", full.names = TRUE))
  donors <- sub("[.]gpkg$", "", basename(files))
  case_ids <- suppressWarnings(as.integer(donors))
  if (anyNA(case_ids) || anyDuplicated(case_ids) || !setequal(case_ids, as.integer(ledger$case_id))) {
    stop("Published endocrine band geometry and class ledger hold different subjects.", call. = FALSE)
  }
  query <- paste("SELECT classification, object_class, name, qupath_object_id, parent_core_uuid",
                 "FROM segmentation")
  for (i in seq_along(files)) {
    outlines <- if (check_area) {
      sf::st_read(files[[i]], layer = "segmentation", quiet = TRUE)
    } else {
      sf::st_read(files[[i]], query = query, quiet = TRUE)
    }
    check_v33_band_geometry(outlines, donors[[i]], ledger)
  }
  invisible(TRUE)
}
