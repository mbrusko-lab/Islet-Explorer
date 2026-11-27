# Shared with the uniform assembly and release packager.
donor_schema_path <- function() {
  candidates <- c("donor_fields.csv", "../../donor_fields.csv", "app/shiny_app/donor_fields.csv")
  if (exists("project_root", inherits = TRUE))
    candidates <- c(file.path(project_root, "app/shiny_app/donor_fields.csv"), candidates)
  path <- candidates[file.exists(candidates)][1]
  if (is.na(path)) stop("Cannot locate the app donor field schema")
  path
}
DONOR_SCHEMA <- utils::read.csv(donor_schema_path(), stringsAsFactors = FALSE)
donor_choices <- function(kinds) {
  rows <- DONOR_SCHEMA[DONOR_SCHEMA$kind %in% kinds, ]
  setNames(rows$field, rows$label)
}
TRAJ_DONOR_FIELDS <- donor_choices(c("numeric", "category", "lab"))

reviewed_object_class <- function(ids, explicit = NULL) {
  ids <- as.character(ids)
  cls <- if (is.null(explicit)) rep(NA_character_, length(ids)) else as.character(explicit)
  missing <- is.na(cls) | !nzchar(trimws(cls))
  prefixes <- c(Single = "EndocrineSingle", Cluster = "EndocrineCluster", Islet = "Islet")
  for (prefix in names(prefixes)) {
    ix <- missing & grepl(paste0("(^|_)", prefix, "_"), ids)
    cls[ix] <- prefixes[[prefix]]
    missing[ix] <- FALSE
  }
  cls
}

project_reviewed_table <- function(table, file) {
  if (is.null(table)) return(NULL)
  table <- as.data.frame(table)
  fields <- names(table)
  id_fields <- c("islet_key", "islet_id", "combined_islet_id", "imageid", "object_class")
  measures <- if (identical(file, "barlow_islet_features.csv")) {
    grepl("^(core_|peri_|n_core_|n_peri_|overlap__|n_endocrine_core$|total_cells_(core|peri)$)", fields)
  } else fields %in% c("centroid_x_um", "centroid_y_um", "area_um2")
  table <- table[, measures | fields %in% c(id_fields, DONOR_SCHEMA$field), drop = FALSE]
  ids <- intersect(c("islet_key", "islet_id", "combined_islet_id"), names(table))
  if (!length(ids)) stop("Object table has no usable ID column")
  table$object_class <- reviewed_object_class(table[[ids[1]]], table$object_class)
  table[table$object_class %in% c("Islet", "EndocrineCluster"), , drop = FALSE]
}

package_reviewed_table <- function(source, file, destination) {
  raw <- utils::read.csv(source, check.names = FALSE, colClasses = "character", stringsAsFactors = FALSE)
  projected <- project_reviewed_table(raw, file)
  if (identical(projected, raw)) return(FALSE)
  utils::write.csv(projected, destination, row.names = FALSE, na = "")
  TRUE
}
