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
