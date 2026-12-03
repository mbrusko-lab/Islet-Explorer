# Biological intra macrophage composition and the distinct, directly counted QC endpoint.
intra_macrophage_selector <- function(x) {
  is.character(x) && length(x) == 1L && !is.na(x) &&
    tolower(gsub("_", " ", x, fixed = TRUE)) %in% c("prop macrophage", "prop macrophages", "prop all macrophages")
}

intra_macrophage_measure <- function(x) {
  intra_macrophage_selector(x) || (is.character(x) && length(x) == 1L && !is.na(x) &&
    startsWith(x, "prop_") && is_macrophage_label(sub("^prop_", "", x)))
}

macrophage_review_fields <- c("object_uuid", "qc_measured_intra_macrophages", "qc_eligible_intra_cells",
  "qc_measured_intra_macrophage_ratio", "biological_intra_macrophage_fraction",
  "intra_macrophage_reportability", "intra_macrophage_review_status", "intra_macrophage_review_reason")

read_intra_macrophage_review <- local({
  cache <- new.env(parent = emptyenv())
  function(root) {
    manifest <- file.path(root, "uniform_release.json")
    if (!file.exists(manifest)) return(NULL)
    stamp <- paste(normalizePath(manifest), file.info(manifest)$mtime, file.info(manifest)$size)
    if (identical(cache$stamp, stamp)) return(cache$review)
    spec <- jsonlite::read_json(manifest, simplifyVector = TRUE)
    audit <- spec$macrophage_intra_reportability
    if (is.null(audit)) {
      if (identical(spec$review_schema, "uniform.terminal_typing/33"))
        stop("The current release lacks its signed intra macrophage reportability source.")
      return(NULL)
    }
    stopifnot(identical(audit$schema, "pancfloyd.intra_macrophage_reportability/1"),
              identical(audit$file, "macrophage_intra_reportability.csv"),
              identical(audit$typing_ready_sha256, spec$typing_ready_sha256))
    path <- file.path(root, audit$file)
    stopifnot(file.exists(path), identical(digest::digest(file = path, algo = "sha256"), audit$sha256))
    tab <- utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA"))
    stopifnot(all(c("case_id", "object_name", macrophage_review_fields) %in% names(tab)),
              nrow(tab) == audit$objects, !anyDuplicated(tab$object_uuid),
              !anyDuplicated(paste(tab$case_id, tab$object_name)),
              !any(tab$biological_intra_macrophage_fraction == 1, na.rm = TRUE))
    cache$review <- tab
    cache$stamp <- stamp
    tab
  }
})

attach_intra_macrophage_review <- function(comp, review) {
  if (is.null(review)) return(comp)
  idx <- match(paste(comp[["Case ID"]], comp$islet_key), paste(review$case_id, review$object_name))
  stopifnot(!anyNA(idx), identical(as.numeric(comp$total_cells_core), as.numeric(review$qc_eligible_intra_cells[idx])))
  if ("qupath_object_id" %in% names(comp))
    stopifnot(identical(as.character(comp$qupath_object_id), as.character(review$object_uuid[idx])))
  for (field in macrophage_review_fields) comp[[field]] <- review[[field]][idx]
  comp
}

intra_macrophage_plot_fraction <- function(frame, selection, raw, metric = "Percentage") {
  if (!identical(metric, "Percentage") || !"biological_intra_macrophage_fraction" %in% names(frame) ||
      !intra_macrophage_measure(selection)) return(raw)
  if (intra_macrophage_selector(selection)) return(frame$biological_intra_macrophage_fraction)
  raw[is.na(frame$biological_intra_macrophage_fraction)] <- NA_real_
  raw
}

intra_macrophage_qc_export <- function(plot_data, object_rows) {
  if (is.null(object_rows) || !nrow(object_rows)) return(plot_data)
  fields <- intersect(c("Case ID", "islet_key", "donor_status", macrophage_review_fields), names(object_rows))
  qc <- as.data.frame(object_rows[, fields, drop = FALSE])
  qc$biological_intra_macrophage_percent <- 100 * qc$biological_intra_macrophage_fraction
  if (is.data.frame(plot_data) && all(c("Case ID", "islet_key") %in% names(plot_data))) {
    k <- function(x) paste(x[["Case ID"]], x$islet_key)
    i <- match(k(plot_data), k(qc))
    stopifnot(!anyNA(i))
    for (name in setdiff(names(qc), c("Case ID", "islet_key", "donor_status"))) plot_data[[name]] <- qc[[name]][i]
    qc <- qc[qc$intra_macrophage_reportability == "Source-reviewed unreportable" & !k(qc) %in% k(plot_data), , drop = FALSE]
  }
  if (is.data.frame(plot_data) && nrow(plot_data)) plot_data$record_type <- "Plotted measure"
  if (nrow(qc)) qc$record_type <- "Measured-cell QC by object"
  dplyr::bind_rows(plot_data, qc)
}

intra_macrophage_drilldown <- function(info) {
  if (!exists("data_root", inherits = TRUE)) return(NULL)
  review <- read_intra_macrophage_review(data_root)
  if (is.null(review)) return(NULL)
  row <- review[review$case_id == info$case_id & review$object_name == info$islet_key, , drop = FALSE]
  if (nrow(row) != 1) return(NULL)
  percent <- function(x) if (is.na(x)) "Unavailable" else paste0(format(100 * x, digits = 4), "%")
  shiny::tags$div(shiny::tags$strong("Intra macrophage composition"),
    shiny::tags$p(paste("Biological fraction", percent(row$biological_intra_macrophage_fraction))),
    shiny::tags$p(paste0("Measured-cell QC: ", row$qc_measured_intra_macrophages, if (row$qc_measured_intra_macrophages == 1) " macrophage among " else " macrophages among ",
      row$qc_eligible_intra_cells, if (row$qc_eligible_intra_cells == 1) " eligible intra cell (" else " eligible intra cells (", percent(row$qc_measured_intra_macrophage_ratio), ").")),
    if (!is.na(row$intra_macrophage_review_reason)) shiny::tags$p(row$intra_macrophage_review_reason))
}
