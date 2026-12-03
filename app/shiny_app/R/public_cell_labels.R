uses_current_cell_vocabulary <- function(uniform) {
  schema <- uniform$review_schema
  is.character(schema) && length(schema) == 1L && !is.na(schema) &&
    grepl("^uniform[.]terminal_typing/[0-9]+$", schema) &&
    as.numeric(sub("^.*/", "", schema)) >= 33
}

validate_v33_cell_labels <- function(uniform, source_root, vocabulary_path) {
  policy <- jsonlite::read_json(vocabulary_path, simplifyVector = TRUE)
  allowed <- c(names(policy$terminal_to_native), names(policy$broad_only_to_native), policy$dispositions)
  if (!is.null(uniform$figure_classes) && !identical(unname(uniform$figure_classes), unname(policy$figure_classes)))
    stop("The figure classes differ from the approved public vocabulary.", call. = FALSE)
  if (!is.null(uniform$public_label_schema_sha256) &&
      !identical(uniform$public_label_schema_sha256, digest::digest(vocabulary_path, algo = "sha256", file = TRUE)))
    stop("The release was built against a different public vocabulary.", call. = FALSE)
  groups <- uniform$label_groups
  invalid <- setdiff(c(uniform$labels, unlist(groups, use.names = FALSE)), allowed)
  retired_groups <- intersect(tolower(names(groups)), tolower(policy$retired_compartment_labels))
  if (length(invalid) || length(retired_groups)) {
    stop("Unapproved v33 cell labels in release registry: ", paste(c(invalid, retired_groups), collapse = ", "), call. = FALSE)
  }
  if ("Immune" %in% uniform$labels) {
    named <- names(policy$terminal_to_broad)[policy$terminal_to_broad == "Immune"]
    expected <- intersect(named, uniform$labels)
    if (!setequal(groups$named_immune, expected) || !setequal(groups$immune, c("Immune", expected)))
      stop("Broad immune membership and named immune subtypes must be declared separately.", call. = FALSE)
  }
  rules_path <- file.path(source_root, "protein_phenotype_rules.csv")
  if (file.exists(rules_path)) {
    rules <- utils::read.csv(rules_path, stringsAsFactors = FALSE)
    if (!"label" %in% names(rules) || anyNA(rules$label) || !setequal(rules$label, uniform$labels))
      stop("v33 phenotype definitions differ from the release registry.", call. = FALSE)
  }
  invisible(allowed)
}


check_v33_export_column <- function(values, declared, source) {
  invalid <- setdiff(values[!is.na(values)], declared)
  if (length(invalid))
    stop("Unapproved v33 cell label in ", source, ": ", paste(invalid, collapse = ", "), call. = FALSE)
  invisible(NULL)
}
