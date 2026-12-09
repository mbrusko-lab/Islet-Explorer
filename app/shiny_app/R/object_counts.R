# ---------- Endocrine objects per donor ----------
# Counts of every endocrine object class per donor, from a uniform root's endocrine_objects_by_donor.csv
# (scripts/uniform/assemble_uniform.py). This card is the only place Singles enter the app: they are not analysis
# objects (owner, 2026-10-18: "Singles should not be included in any islet-level analysis except for quantifying
# or showing how many there are"). Shown in the Plot tab; absent on a root without the file.

OBJECT_COUNT_MEASURES <- c(
  "Islets per mm² of tissue" = "islets_per_mm2",
  "Clusters per mm² of tissue" = "clusters_per_mm2",
  "Singles per mm² of tissue" = "singles_per_mm2",
  "Islets (count)" = "islets",
  "Clusters (count)" = "clusters",
  "Singles (count)" = "singles",
  "Singles by cell type (proportion)" = "singles_by_type")

# Singles are counted from their analysed cell only, as every other count in the app is: a Single whose cell fails the
# geometry QC (no nucleus, a nucleus filling the cell, a duplicate, too small or not solid) or is Excluded (strongest
# hormone under 2x the next) is in no count, density or type (owner, 2026-11-24). The Singles come from the endocrine
# classifier, so each analysed cell is one of the four endocrine types; the root's singles_analysed must equal their
# sum, and a root that cannot show this has no Singles measures.
SINGLE_TYPE_COLUMNS <- c("Beta cell" = "singles_Beta_cell", "Alpha cell" = "singles_Alpha_cell",
                         "Delta cell" = "singles_Delta_cell",
                         "CHGA+ hormone-negative" = "singles_CHGAplus_hormone-negative")
SINGLE_MEASURES <- c("singles", "singles_per_mm2", "singles_by_type")

#' Restrict the Singles columns to analysed Singles. Returns the rows with `singles` = singles_analysed and its
#' density recomputed, or with every Singles column NA (and attr "singles_unavailable") when the root lacks
#' singles_analysed or its analysed Singles are not all one of the four endocrine types.
analysed_singles <- function(d) {
  typed <- rowSums(d[, intersect(SINGLE_TYPE_COLUMNS, names(d)), drop = FALSE])
  ok <- "singles_analysed" %in% names(d) && all(SINGLE_TYPE_COLUMNS %in% names(d)) &&
    isTRUE(all(d$singles_analysed == typed))
  cols <- intersect(c("singles", "singles_per_mm2", SINGLE_TYPE_COLUMNS, "singles_excluded", "singles_analysed"),
                    names(d))
  if (!ok) {
    d[cols] <- NA_real_
    attr(d, "singles_unavailable") <- if (!("singles_analysed" %in% names(d))) "no_analysed_count"
                                      else "untyped_singles"
    return(d)
  }
  d$singles <- d$singles_analysed
  d$singles_per_mm2 <- d$singles / d$tissue_area_mm2
  d
}

# The v33 census (schema 2) follows the object class rule (object_class_rule.R): each Single holds exactly one intra
# cell that passes cell QC and is one of the four endocrine types, which is the Single's type. An object that reaches
# the image edge (its outline, or one of its cells, within 5 µm of the edge of the image field) is not counted, so
# every counted Single's cell passes the 5 µm edge inset: the edge split's excluded column is zero.
SINGLE_EDGE_COLUMNS <- c("singles_endocrine_cell_edge_eligible", "singles_endocrine_cell_edge_excluded")

current_single_census <- function(d) "single_census_schema" %in% names(d)

single_display_columns <- function(d) {
  SINGLE_TYPE_COLUMNS[SINGLE_TYPE_COLUMNS %in% names(d)]
}

object_counts_export <- function(d) {
  if (is.null(d)) return(NULL)
  columns <- single_display_columns(d)
  hidden <- c("singles_Endocrine", "singles_excluded", "singles_not_analysed")
  d <- d[setdiff(names(d), c(hidden, paste0("proportion_", hidden)))]
  d$singles_classified_endocrine <- rowSums(d[unname(columns)])
  denominator <- d$singles_classified_endocrine
  denominator[!is.finite(denominator) | denominator == 0] <- NA_real_
  for (col in columns) d[[paste0("proportion_", col)]] <- d[[col]] / denominator
  d
}

single_census_header <- function(d) {
  denominator <- "Each cell-type proportion is a fraction of the subject's Singles with a named endocrine type. A blank proportion means there were none."
  if (current_single_census(d)) return(c(
    paste("Object class: the object's intra whole cells that pass cell QC and are Beta, Alpha, Delta or CHGA+",
          "hormone-negative, counted before the edge inset. Single: one such cell. Islet: two or more and a core area",
          ">= 962 um2. Cluster: two or more, smaller. Objects with none are not counted, nor are objects that reach",
          "the image edge (their outline, or one of their cells, within 5 um of the edge of the image field)."),
    "Each Single is counted once, under the type of its one such cell. Only Islets and Clusters enter the endocrine object selector.",
    denominator, "Singles have no peri region.",
    paste("The edge columns count Singles whose cell passes, or lies within, the 5 um edge inset; every counted",
          "Single's cell passes it, so the excluded column is zero.")))
  c("Islet: >= 2 whole cells and >= 35 um; Cluster: >= 2 cells, smaller; Single: one endocrine cell",
    "Single cell types come from the historical single-cell census.", denominator)
}

read_object_counts <- function(path, manifest) {
  current <- uses_current_cell_vocabulary(manifest)
  if (!file.exists(path)) {
    if (current) stop("Current Single object census is missing.")
    return(NULL)
  }
  d <- utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  if (current) {
    entry <- manifest$single_object_census
    schema <- SINGLE_CENSUS_SCHEMA
    if (!identical(entry$schema, schema) || !identical(entry$file, basename(path)) ||
        !identical(entry$sha256, digest::digest(file = path, algo = "sha256", serialize = FALSE)) ||
        !identical(entry$typing_ready_sha256, manifest$typing_ready_sha256) ||
        !identical(entry$scientific_ready_sha256, manifest$scientific_ready_sha256)) {
      stop("Single object census does not match the current release.")
    }
    fields <- c("islets", "clusters", "singles", unname(SINGLE_TYPE_COLUMNS), SINGLE_EDGE_COLUMNS)
    if (!all(c("single_census_schema", "tissue_area_mm2", fields) %in% names(d)) || anyNA(d$single_census_schema) ||
        !all(d$single_census_schema == schema) || anyNA(d$case_id) || anyDuplicated(d$case_id) ||
        nrow(d) != manifest$donors || anyNA(d[fields]) ||
        !all(vapply(d[fields], function(x) is.numeric(x) && all(is.finite(x) & x >= 0 & x == floor(x)), logical(1))) ||
        !is.numeric(d$tissue_area_mm2) || any(!is.finite(d$tissue_area_mm2) | d$tissue_area_mm2 <= 0) ||
        sum(d$singles) != entry$objects ||
        any(rowSums(d[unname(SINGLE_TYPE_COLUMNS)]) != d$singles) ||
        any(rowSums(d[SINGLE_EDGE_COLUMNS]) != d$singles)) {
      stop("Single object census is incomplete or does not reconcile.")
    }
    if (any(d$singles_endocrine_cell_edge_excluded != 0)) {
      stop("A counted Single's cell lies within the 5 um edge inset; an object reaching the image edge is not counted.")
    }
    # Every served object, Singles included, must agree with the class rule and with this census.
    check_object_classes(read_object_classes(dirname(path), manifest), d, manifest)
    for (k in c("islets", "clusters", "singles")) d[[paste0(k, "_per_mm2")]] <- d[[k]] / d$tissue_area_mm2
  } else {
    if (current_single_census(d)) stop("Current Single object census requires a matching release.")
    d <- analysed_singles(d)
    if (!is.null(attr(d, "singles_unavailable")) && exists("islet_log_event", mode = "function"))
      islet_log_event("singles_counts_unavailable")
  }
  d$case_id <- as.character(d$case_id)
  d$donor_status <- factor(d$donor_status, levels = c("ND", "Aab+", "T1D"))
  d
}

load_object_counts <- local({
  checked <- NULL
  function() {
    path <- data_path("endocrine_objects_by_donor.csv")
    manifest <- root_identity_typing_manifest()
    counts <- read_object_counts(path, manifest)
    if (uses_current_cell_vocabulary(manifest) && islet_is_production()) {
      root <- normalizePath(dirname(path), mustWork = TRUE)
      stamp <- list(root, manifest$object_call$sha256)
      if (!identical(checked, stamp)) {
        check_v33_published_bands(root, read_object_classes(root, manifest))
        checked <<- stamp
      }
    }
    counts
  }
})

object_counts_card_ui <- function(ns) {
  div(class = "card",
      style = "margin-bottom: 20px; padding: 15px; border: 1px solid var(--islet-border-strong); border-radius: 8px;",
    div(style = "display: flex; align-items: center; justify-content: space-between; margin-top: 0;",
      card_title_help("Endocrine objects per subject", style = "margin: 0; color: var(--islet-fg);", help = list(
        tags$p("Counts Islets, Clusters and Singles per subject or per mm² of section tissue. The subject status filter applies."),
        tags$p("In the cell-type chart, each bar shows the percentage of a subject’s Singles with a named endocrine type belonging to each type.",
          "A subject with no Singles with a named endocrine type has no bar.",
          if (root_has_v33_review()) "A Single’s type is that of its one intra cell that passes cell QC and is Beta, Alpha, Delta or CHGA+ hormone-negative."
          else "Cell types come from the historical single-cell census."),
        if (root_has_v33_review()) tags$p(
          "An object’s class counts only its intra whole cells that pass cell QC and are Beta, Alpha, Delta or CHGA+ hormone-negative,",
          "before the edge inset: one makes a Single; two or more make an Islet if the core area is at least 962 µm², otherwise a Cluster.",
          "Objects with no qualifying cells, staining artifacts and objects cut by the acquisition edge are not counted.",
          "Eligible interior holes are filled before classification, without covering neighbouring cores or excluded tissue.",
          "Counted Islets and Clusters have a 20 µm peri-object band; Singles do not."))),
      downloadButton(ns("dl_object_counts"), "CSV", class = "btn-sm btn-outline-secondary",
                     style = "font-size: 11px; padding: 2px 8px;")
    ),
    selectInput(ns("object_count_measure"), "Show", choices = OBJECT_COUNT_MEASURES,
                selected = "singles_per_mm2", width = "320px"),
    plotlyOutput(ns("object_counts_plot"), height = "460px")
  )
}

object_counts_plot <- function(d, measure, colors) {
  fonts <- plotly_islet_fonts()
  label <- names(OBJECT_COUNT_MEASURES)[match(measure, OBJECT_COUNT_MEASURES)]
  if (measure %in% SINGLE_MEASURES && !is.null(attr(d, "singles_unavailable")))
    return(plotly_islet_empty("Singles counts are unavailable for this data release"))
  if (identical(measure, "singles_by_type")) {
    d <- d[order(d$donor_status, d$case_id), , drop = FALSE]
    donors <- sprintf("%s (%s)", d$case_id, d$donor_status)
    p <- plotly::plot_ly()
    columns <- single_display_columns(d)
    total <- rowSums(d[unname(columns)])
    shown <- is.finite(total) & total > 0
    if (!any(shown)) return(plotly_islet_empty("No Singles with a named endocrine type for the selected subjects"))
    palette <- stats::setNames(c("#1f77b4", "#d62728", "#2ca02c", "#9467bd"), names(SINGLE_TYPE_COLUMNS))
    for (type in names(columns)) {
      count <- d[[columns[[type]]]][shown]
      if (!any(count > 0)) next
      p <- plotly::add_bars(p, x = donors[shown], y = count / total[shown], name = phenotype_text(type),
                            marker = list(color = palette[[type]]), text = sprintf("%d of %d", count, total[shown]),
                            textposition = "none",
                            hovertemplate = paste0("%{x}<br>", phenotype_text(type),
                              " %{y:.1%}<br>%{text} Singles with a named endocrine type<extra></extra>"))
    }
    p <- plotly::layout(p, barmode = "stack", font = fonts$global,
                        xaxis = list(title = list(text = "Subject (status)", font = fonts$axis_title),
                                     tickfont = fonts$axis_tick, categoryorder = "array", categoryarray = donors,
                                     range = c(-0.5, length(donors) - 0.5),
                                     tickangle = -45, automargin = TRUE),
                        yaxis = list(title = list(text = "Proportion of Singles with a named endocrine type", font = fonts$axis_title),
                                     tickfont = fonts$axis_tick, tickformat = ".0%", range = c(0, 1), automargin = TRUE),
                        legend = list(font = fonts$legend_text))
    return(plotly_islet_config(p, "endocrine_objects_per_donor"))
  } else {
    set.seed(1)
    x <- as.integer(d$donor_status) + stats::runif(nrow(d), -0.12, 0.12)
    med <- as.numeric(tapply(d[[measure]], d$donor_status, stats::median))
    p <- plotly::plot_ly()
    for (s in levels(d$donor_status)) {
      k <- d$donor_status == s
      if (!any(k)) next
      p <- plotly::add_markers(p, x = x[k], y = d[[measure]][k], name = s,
                               marker = list(size = 13, color = colors[[s]] %||% "#777777",
                                             line = list(color = ISLET_THEME_PALETTE[[islet_theme_mode()]]$paper, width = 1)),
                               text = sprintf("Subject %s (%s)<br>%s: %s", d$case_id[k], s, label,
                                              format(signif(d[[measure]][k], 3), big.mark = ",")),
                               hoverinfo = "text")
    }
    lv <- seq_along(levels(d$donor_status))
    has <- is.finite(med)
    p <- plotly::add_segments(p, x = lv[has] - 0.3, xend = lv[has] + 0.3, y = med[has], yend = med[has],
                              name = "Subject median", line = list(color = islet_ink(), width = 3),
                              text = sprintf("%s median of %d subjects: %s", levels(d$donor_status)[has],
                                             as.integer(table(d$donor_status))[has],
                                             format(signif(med[has], 3), big.mark = ",")),
                              hoverinfo = "text", inherit = FALSE)
    p <- plotly::layout(p,
                        xaxis = list(title = list(text = "Subject status", font = fonts$axis_title),
                                     tickmode = "array", tickvals = lv, ticktext = levels(d$donor_status),
                                     tickfont = fonts$axis_tick, range = c(0.4, length(lv) + 0.6)),
                        yaxis = list(title = list(text = label, font = fonts$axis_title),
                                     tickfont = fonts$axis_tick, rangemode = "tozero"),
                        # The disease groups are on the x axis (owner, 2026-12-09: no legend).
                        showlegend = FALSE)
  }
  p %>% plotly::layout(font = fonts$global) %>% plotly_islet_config("endocrine_objects_per_donor")
}
