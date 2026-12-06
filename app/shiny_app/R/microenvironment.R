# Source names identify native contours and measurements. Only their presentation changes.
MICROENVIRONMENT_LABELS <- c(
  "Capillary" = "CD31", "CD34 sensitive" = "CD34", "Lymphatic" = "Podoplanin", "Nerve" = "βIII-tubulin"
)

microenvironment_label <- function(source) {
  labels <- as.character(source)
  hit <- match(labels, names(MICROENVIRONMENT_LABELS))
  labels[!is.na(hit)] <- unname(MICROENVIRONMENT_LABELS[hit[!is.na(hit)]])
  labels
}

# These three feature suffixes refer to measured cell-outline overlaps, independent of cell identity.
MICROENVIRONMENT_OVERLAP_CLASSES <- c(nerve = "Nerve", lymphatic = "Lymphatic", vessel = "Capillary")

drilldown_measure_label <- function(columns) {
  labels <- as.character(columns)
  hit <- match(labels, paste0("crossed_frac_", names(MICROENVIRONMENT_OVERLAP_CLASSES)))
  matched <- !is.na(hit)
  labels[matched] <- paste(microenvironment_label(MICROENVIRONMENT_OVERLAP_CLASSES[hit[matched]]), "overlap fraction")
  labels
}

MICROENVIRONMENT_REGIONS <- c(islet_core = "Intra", islet_band = "Peri (0–20 µm)",
                              islet_union = "Intra + peri (0–20 µm)")

microenvironment_selection_choices <- function(pd) {
  sources <- sort(unique(as.character(stats::na.omit(pd$targets_all$class))))
  sources <- sources[nzchar(sources)]
  labels <- microenvironment_label(sources)
  choices <- function(region) {
    if (!length(sources)) return(character())
    stats::setNames(paste(sources, region, sep = "|"), labels)
  }
  stats::setNames(lapply(names(MICROENVIRONMENT_REGIONS), choices), unname(MICROENVIRONMENT_REGIONS))
}
