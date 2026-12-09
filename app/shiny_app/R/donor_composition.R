# ---------- Plot tab: Composition by donor card (owner, 2026-10-21) ----------
# The plot cards show one phenotype at a time; this card shows every donor's whole make-up: the proportion of each
# retained phenotype among all the cells of the donor's selected objects, pooled (cells of the phenotype summed over
# the objects, over all their cells), in the intra region, peri (0–20 µm) or both. Each bar sums to 100% of
# the cells shown. The original total_cells denominator includes all eligible cells,
# except that endocrine cells in the peri region are not counted (owner, 2026-12-08): peri endocrine is a measure of
# proximity to other endocrine objects, not a cell type, so those cells leave the peri numerators and denominators
# and are reported apart (peri_endocrine_cells). It follows the Data controls' object classes, donor status,
# autoantibody, age, sex and
# diameter filters; zero and outlier exclusions are per measure and do not apply.

DONOR_COMPOSITION_REGIONS <- c("Intra" = "core", "Peri (0–20 µm)" = "peri", "Intra + peri (0–20 µm)" = "both")
DONOR_COMPOSITION_ORDERS <- c("Subject status, then beta-cell proportion" = "beta",
                              "Subject status, then subject ID" = "id")

# The Include selector preserves the established region defaults: the abundant endocrine types in the core
# and Exocrine cells in the band start unchecked so the other populations remain visible.
DONOR_COMPOSITION_ENDOCRINE <- c("Beta cell", "Alpha cell", "Delta cell", "CHGA+ hormone-negative")
# Endocrine cells in the peri region: the four types and the cells left without an endocrine subtype.
DONOR_COMPOSITION_PERI_ENDOCRINE_LABELS <- c(DONOR_COMPOSITION_ENDOCRINE, "Endocrine")
donor_composition_default_include <- function(region, choices) {
  omitted <- switch(region, core = DONOR_COMPOSITION_ENDOCRINE, peri = c(DONOR_COMPOSITION_ENDOCRINE, "Exocrine"),
         both = c(DONOR_COMPOSITION_ENDOCRINE, "Exocrine"), character(0))
  setdiff(choices, omitted)
}

#' The Include choices of a region: the peri region has no endocrine categories.
donor_composition_region_choices <- function(region, choices) {
  if (identical(region, "peri")) setdiff(choices, DONOR_COMPOSITION_ENDOCRINE) else choices
}

#' Each object's endocrine fraction in the peri region. The stored "All endocrine cells" aggregate holds the four
#' types and the cells without an endocrine subtype; without it the pairs' own endocrine columns are summed.
donor_composition_peri_endocrine <- function(comp, pairs, num) {
  if ("peri_prop_All_endocrine_cells" %in% names(comp)) return(num("peri_prop_All_endocrine_cells"))
  cols <- pairs$peri_col[pairs$label %in% DONOR_COMPOSITION_PERI_ENDOCRINE_LABELS]
  if (!length(cols)) return(rep(0, nrow(comp)))
  Reduce(`+`, lapply(cols, num))
}

#' Proportions among the selected phenotypes. NULL includes every category; an empty vector includes none.
#' The source count/denominator stays unchanged and `proportion_all` retains the original proportion.
donor_composition_shown <- function(tab, include = NULL) {
  tab <- tab[!phenotype_is_unclassified(tab$phenotype), , drop = FALSE]
  tab$proportion_all <- tab$proportion
  if (!is.null(include)) tab <- tab[tab$phenotype %in% include, , drop = FALSE]
  tab$shown_cells <- numeric(nrow(tab))
  if (!nrow(tab)) return(tab)
  shown <- stats::ave(tab$cells, tab$case_id, FUN = sum)
  tab$shown_cells <- shown
  tab$proportion <- ifelse(shown > 0, 100 * tab$cells / shown, NA_real_)
  tab
}

#' Export the plotted rows while retaining the existing original-denominator `proportion` column.
donor_composition_export <- function(shown) {
  shown$proportion_selected <- shown$proportion
  shown$proportion <- shown$proportion_all
  shown$proportion_all <- NULL
  shown
}

#' Long table, one row per donor and phenotype: cells, the donor's total cells in the region, proportion (%), objects,
#' and the donor's peri endocrine cells, which are left out of the cells and totals (0 in the intra region).
#' `comp` holds one row per object (prop_* and peri_prop_* fractions, total_cells_core / total_cells_peri);
#' `pairs` is prepared()$combined_pairs (label, core_col, peri_col).
donor_composition_table <- function(comp, pairs, region = c("core", "peri", "both")) {
  region <- match.arg(region)
  empty <- data.frame(case_id = character(0), donor_status = character(0), phenotype = character(0),
                      cells = numeric(0), total_cells = numeric(0), proportion = numeric(0), n_objects = integer(0),
                      peri_endocrine_cells = numeric(0))
  if (is.null(comp) || !nrow(comp) || is.null(pairs) || !nrow(pairs)) return(empty)
  leaves <- phenotype_partition_labels(pairs$label)
  if (!length(leaves)) return(empty)
  display_labels <- macrophage_profile(pairs$label)
  keep <- display_labels %in% leaves
  pairs <- pairs[keep, , drop = FALSE]
  display_labels <- display_labels[keep]
  num <- function(col) { v <- if (col %in% names(comp)) suppressWarnings(as.numeric(comp[[col]])) else NA_real_
                         v[!is.finite(v)] <- 0; rep_len(v, nrow(comp)) }
  core_total <- num("total_cells_core")
  peri_total <- num("total_cells_peri")
  use_core <- region %in% c("core", "both")
  use_peri <- region %in% c("peri", "both")
  # Peri endocrine cells are proximity, not a cell type (owner, 2026-12-08): out of the peri cells and totals.
  peri_endo <- if (use_peri) pmin(donor_composition_peri_endocrine(comp, pairs, num), 1) * peri_total else rep(0, nrow(comp))
  total <- (if (use_core) core_total else 0) + (if (use_peri) pmax(peri_total - peri_endo, 0) else 0)
  peri_counted <- !(pairs$label %in% DONOR_COMPOSITION_PERI_ENDOCRINE_LABELS)
  none <- rep(0, nrow(comp))
  cells <- vapply(seq_len(nrow(pairs)), function(k) {
    (if (use_core) num(pairs$core_col[k]) * core_total else none) +
      (if (use_peri && peri_counted[k]) num(pairs$peri_col[k]) * peri_total else none)
  }, numeric(nrow(comp)))
  if (region == "peri") leaves <- setdiff(leaves, DONOR_COMPOSITION_ENDOCRINE)
  if (!length(leaves)) return(empty)
  cells <- matrix(cells, nrow = nrow(comp), dimnames = list(NULL, pairs$label))
  ids <- as.character(comp$`Case ID`)
  status <- as.character(comp$`Donor Status`)
  rows <- lapply(split(seq_len(nrow(comp)), ids), function(i) {
    tot <- sum(total[i])
    n <- colSums(cells[i, , drop = FALSE])
    counts <- vapply(leaves, function(leaf) sum(n[display_labels == leaf]), numeric(1))
    out <- data.frame(phenotype = leaves, cells = unname(counts), stringsAsFactors = FALSE)
    out$case_id <- ids[i[1]]
    out$donor_status <- status[i[1]]
    out$total_cells <- tot
    out$proportion <- if (tot > 0) 100 * out$cells / tot else NA_real_
    out$n_objects <- length(i)
    out$peri_endocrine_cells <- sum(peri_endo[i])
    out
  })
  out <- do.call(rbind, rows)
  out <- out[, names(empty)]
  rownames(out) <- NULL
  out
}

#' Donor order for the bars: by status, then beta-cell proportion (high to low) or donor ID.
donor_composition_order <- function(tab, order = c("beta", "id")) {
  order <- match.arg(order)
  donors <- unique(tab[, c("case_id", "donor_status")])
  beta <- tab$proportion[tab$phenotype == "Beta cell"][match(donors$case_id, tab$case_id[tab$phenotype == "Beta cell"])]
  if (is.null(beta) || !length(beta)) beta <- rep(0, nrow(donors))
  beta[!is.finite(beta)] <- -1
  key2 <- if (order == "beta") -beta else suppressWarnings(as.numeric(donors$case_id))
  donors$case_id[order(match(donors$donor_status, c("ND", "Aab+", "T1D")), key2)]
}

#' Draw the same selected, normalized rows used by the CSV export.
donor_composition_figure <- function(tab, order_ids, palette, status_cols, region_label) {
  if (!nrow(tab)) return(plotly_islet_empty("No phenotypes selected or no subjects match the filters"))
  status <- tab$donor_status[match(order_ids, tab$case_id)]
  labels <- paste0(order_ids, "<br>", status)
  tab$x <- factor(labels[match(tab$case_id, order_ids)], levels = labels)
  # A phenotype with no cells in any donor shown (core Exocrine, band CHGA+ hormone-negative on v9) gets no legend entry.
  cells_by <- tapply(tab$cells, tab$phenotype, sum)
  phenos <- unique(tab$phenotype)
  phenos <- phenos[cells_by[phenos] > 0]
  # Legend entries under their phenotype group (owner, 2026-10-27): a click on a group's title shows or hides it.
  group_of <- get0("phenotype_group", mode = "function", ifnotfound = function(x) rep("Phenotype", length(x)))
  order_groups <- get0("PHENOTYPE_GROUP_ORDER", ifnotfound = "Phenotype")
  phenos <- phenos[order(match(group_of(phenos), order_groups))]
  colors <- phenotype_palette_for(phenos, palette)
  titled <- character(0)
  p <- plotly::plot_ly()
  for (ph in phenos) {
    t <- tab[tab$phenotype == ph, , drop = FALSE]
    g <- group_of(ph)
    col <- unname(colors[ph])
    p <- plotly::add_trace(p, type = "bar", x = t$x, y = t$proportion, name = phenotype_text(ph),
                           legendgroup = g, legendgrouptitle = if (!(g %in% titled)) list(text = g),
                           marker = list(color = col), hoverinfo = "text",
                           text = paste0("Subject ", t$case_id, " (", t$donor_status, ")<br>", phenotype_text(ph), ": ",
                                         sprintf("%.1f", t$proportion), "% of the cells shown (",
                                         format(round(t$cells), big.mark = ","), " of ",
                                         format(round(t$shown_cells), big.mark = ","), ")<br>",
                                         sprintf("%.2f", t$proportion_all), "% of all ",
                                         format(round(t$total_cells), big.mark = ","), " cells<br>Objects: ",
                                         t$n_objects,
                                         ifelse(t$peri_endocrine_cells > 0,
                                                paste0("<br>Peri endocrine cells (proximity, not counted): ",
                                                       format(round(t$peri_endocrine_cells), big.mark = ",")), "")),
                           textposition = "none")
    titled <- union(titled, g)
  }
  # A strip of donor-status squares above the bars.
  p <- plotly::add_trace(p, type = "scatter", mode = "markers", x = factor(labels, levels = labels),
                         y = rep(104, length(labels)), showlegend = FALSE, hoverinfo = "text",
                         text = paste0("Subject ", order_ids, ": ", status),
                         marker = list(symbol = "square", size = 14, color = unname(status_cols[status])))
  fonts <- plotly_islet_fonts()
  p %>%
    plotly::layout(
      barmode = "stack", font = fonts$global, bargap = 0.15,
      title = list(text = paste0("Cell make-up of each subject's objects (", region_label, ")"),
                   font = fonts$title, x = 0.02, xanchor = "left"),
      xaxis = list(title = list(text = "Subject", font = fonts$axis_title), tickfont = list(size = ISLET_FONT_SIZES$dense_min),
                   automargin = TRUE),
      yaxis = list(title = list(text = "Proportion of selected phenotypes", font = fonts$axis_title), tickfont = fonts$axis_tick,
                   range = c(0, 108), tickvals = seq(0, 100, 25)),
      legend = list(font = fonts$legend_text, title = list(text = "Phenotype", font = fonts$legend_title),
                    groupclick = "toggleitem", tracegroupgap = 6),
      margin = list(t = 48, b = 80)) %>%
    plotly_islet_config("composition_by_donor")
}

donor_composition_card_ui <- function(ns) {
  div(class = "card", style = "margin-bottom: 20px; padding: 15px; overflow: visible;",
    div(style = "display: flex; align-items: center; justify-content: space-between; gap: 12px; flex-wrap: wrap;",
      card_title_help("Composition By Subject", style = "margin: 0; color: var(--islet-fg);", help = list(
        tags$p("Each subject's cell make-up: the proportion of each phenotype among all the cells of the subject's",
               " selected endocrine objects, pooled over the objects (a large object counts for more cells), in the",
               " chosen region. The squares above the bars give each subject's status."),
        tags$p(tags$strong("Peri endocrine cells."), " Endocrine cells in the peri region measure proximity to other",
               " endocrine objects; they are not a cell type of the band. They are left out of the peri region's cells",
               " and totals (in the combined region too) and reported apart: in the hover and as the CSV's",
               " peri_endocrine_cells."),
        tags$p("Each bar sums to 100% of the cells with selected identities. Hover shows each identity's",
               " percentage among the selected cells and among all cells in the region."),
        tags$p(tags$strong("Include."), " Open Include Phenotypes and check the populations to compare. Each bar",
               " gives their proportions among the selected phenotypes. Endocrine types in the intra region and Exocrine",
               " cells in the peri region start unchecked because they otherwise obscure the other populations. Changing",
               " the region restores its default. All selects every retained category; None clears the selection.",
               " Phenotype Colors controls the palette and stays synchronized with Spatial and the cell viewer."),
        tags$p(tags$strong("Filters."), " The Data controls' endocrine objects, subject status, autoantibody, age, sex",
               " and diameter filters apply. The Data layer, the measure, zero and outlier exclusions do not: they",
               " concern one measure, and this card shows every phenotype."),
        tags$p("The CSV contains the plotted, included categories. cells and total_cells retain the original",
               " counts; proportion retains the percentage of all original cells, while proportion_selected gives",
               " the plotted percentage of the selected phenotypes and shown_cells its denominator. Original",
               " proportions need not sum to 100%."))),
      downloadButton(ns("dl_composition_csv"), "CSV", class = "btn-sm btn-outline-secondary")
    ),
    div(class = "composition-toolbar", style = "display: flex; align-items: center; gap: 8px 16px; flex-wrap: wrap; margin: 8px 0;",
      div(class = "plot-type-select", style = "flex: 0 0 200px; min-width: 0;",
        selectInput(ns("composition_region"), "Region", choices = DONOR_COMPOSITION_REGIONS,
                    selected = "core", width = "100%")),
      div(class = "plot-type-select", style = "flex: 2 1 360px; min-width: 0;",
        selectInput(ns("composition_order"), "Order Subjects By", choices = DONOR_COMPOSITION_ORDERS,
                    selected = "beta", width = "100%")),
      div(class = "plot-type-select", style = "flex: 1.2 1 280px; min-width: 0;",
        selectInput("composition_palette", "Phenotype Colors", choices = names(PHENOTYPE_PALETTES),
                    selected = "High Contrast", width = "100%"))
    ),
    # The same grouped selection as Spatial, kept collapsed to reserve room for the plot.
    div(class = "composition-include", style = "margin: 0 0 4px;",
        control_panel("Include Phenotypes", uiOutput(ns("composition_include_ui")))),
    plotlyOutput(ns("composition_by_donor"), height = "520px")
  )
}
