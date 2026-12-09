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

# These source fields reconcile the full census, including objects without a classified endocrine cell.
V33_SINGLE_TYPE_COLUMNS <- c(SINGLE_TYPE_COLUMNS,
  "Endocrine, subtype undetermined" = "singles_Endocrine_subtype_undetermined",
  "Other supported lineage" = "singles_other_supported_lineage", "Unresolved identity" = "singles_unresolved_identity",
  "Panel undetected" = "singles_panel_undetected", "Missing cell identity" = "singles_missing_identity",
  "Multiple eligible intra cells" = "singles_multiple_eligible_cells", "No eligible intra cells" = "singles_no_eligible_cells")

current_single_census <- function(d) "single_census_schema" %in% names(d)

single_display_columns <- function(d) {
  SINGLE_TYPE_COLUMNS[SINGLE_TYPE_COLUMNS %in% names(d)]
}

object_counts_export <- function(d) {
  if (is.null(d)) return(NULL)
  columns <- single_display_columns(d)
  hidden <- c(setdiff(V33_SINGLE_TYPE_COLUMNS, SINGLE_TYPE_COLUMNS), "singles_Endocrine", "singles_excluded", "singles_not_analysed")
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
    "Each retained Single object is counted once. Only Islets and Clusters enter the endocrine object selector.",
    denominator, "Each Single with a named endocrine type has exactly one eligible intra cell. Singles have no peri region.",
    "Columns for eligible cells and eligible nuclei count objects with that support. Nuclear eligibility is measured independently of cell identity."))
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
    schema <- "pancfloyd.single_object_membership/1"
    if (!identical(entry$schema, schema) || !identical(entry$file, basename(path)) ||
        !identical(entry$sha256, digest::digest(file = path, algo = "sha256", serialize = FALSE)) ||
        !identical(entry$typing_ready_sha256, manifest$typing_ready_sha256) ||
        !identical(entry$scientific_ready_sha256, manifest$scientific_ready_sha256)) {
      stop("Single object census does not match the current release.")
    }
    support <- c("singles_with_eligible_cells", "singles_one_eligible_cell", "singles_with_eligible_nuclei",
                 "singles_with_eligible_cells_without_eligible_nuclei")
    fields <- c("singles", unname(V33_SINGLE_TYPE_COLUMNS), support)
    if (!all(c("single_census_schema", fields) %in% names(d)) || anyNA(d$single_census_schema) ||
        !all(d$single_census_schema == schema) || anyNA(d$case_id) || anyDuplicated(d$case_id) ||
        nrow(d) != manifest$donors || anyNA(d[fields]) ||
        !all(vapply(d[fields], function(x) is.numeric(x) && all(is.finite(x) & x >= 0 & x == floor(x)), logical(1))) ||
        sum(d$singles) != entry$objects ||
        any(rowSums(d[unname(V33_SINGLE_TYPE_COLUMNS)]) != d$singles) ||
        any(d$singles != d$singles_with_eligible_cells + d$singles_no_eligible_cells) ||
        any(d$singles_with_eligible_cells != d$singles_one_eligible_cell + d$singles_multiple_eligible_cells) ||
        any(d$singles_with_eligible_cells != d$singles_with_eligible_nuclei + d$singles_with_eligible_cells_without_eligible_nuclei)) {
      stop("Single object census is incomplete or does not reconcile.")
    }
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

load_object_counts <- function() {
  read_object_counts(data_path("endocrine_objects_by_donor.csv"), root_identity_typing_manifest())
}

object_counts_card_ui <- function(ns) {
  div(class = "card",
      style = "margin-bottom: 20px; padding: 15px; border: 1px solid var(--islet-border-strong); border-radius: 8px;",
    div(style = "display: flex; align-items: center; justify-content: space-between; margin-top: 0;",
      card_title_help("Endocrine objects per subject", style = "margin: 0; color: var(--islet-fg);", help = list(
        tags$p("Counts Islets, Clusters and Singles per subject or per mm² of section tissue. The subject status filter applies."),
        tags$p("In the cell-type chart, each bar shows the percentage of a subject’s Singles with a named endocrine type belonging to each type.",
          "A subject with no Singles with a named endocrine type has no bar.",
          if (root_has_v33_review()) "Exactly one eligible intra cell supplies each displayed Single’s endocrine type."
          else "Cell types come from the historical single-cell census."))),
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
