# plotlyOutput() returns a tag list, and tagAppendAttributes() on a tag list adds its arguments as children, so
# the class used to print as text under each plot and never reached the widget. Put it on the widget's div.
trajectory_linked_plotly <- function(output_id, height) {
  widget <- plotlyOutput(output_id, height = height)
  widget[[1]] <- tagAppendAttributes(widget[[1]], class = "trajectory-linked-plot")
  widget
}

trajectory_ui <- function(id) {
  ns <- NS(id)
  # The registered analysis of this data root, or NULL. Its provenance record names the tested fractions.
  analysis <- workbook_analysis()
  ready <- analysis$ready
  n_donors <- suppressWarnings(as.integer(ready$n_donors %||% NA)[1])
  donor_share <- if (!is.na(n_donors) && n_donors > 0) sprintf("Every subject is 1/%d of the axis", n_donors)
                 else "Every subject has the same share of the axis"
  # Public names of the nine input classes.
  class_label <- function(class) unname(phenotype_text(class))
  linked_help <- tags$p(tags$strong("Linked plots."),
    " Hover over an object in either UMAP or the pseudotime scatter to highlight it in all three. Click to select it",
    " and open its segmentation map; Clear selection (Data controls) releases it. An object selected on the Plot",
    " tab is ringed",
    " here too.")
  tagList(
    singleton(tags$script(src = islet_asset("trajectory-links.js"))),
    tags$style(HTML(".trajectory-linked-plot.html-widget.plotly { padding-top: 0; margin-top: 28px; }")),
    # Frozen under the page header while the tab scrolls (tab_controls()).
    tab_controls(
      control_panel("Data controls",
      help = list(
        phenotype_rules_button("show_phenotype_rules_traj"),
        tags$p("Data controls choose what is plotted. Click the panel's title to open or close it. The",
               " heatmap and PAGA cards keep their own selectors."),
        tags$p(tags$strong("Fitted objects."),
               " The axis holds complete islets and clusters with at least one typed intra β cell and at least one",
               " measured peri cell. The status line gives the count and each subject's share of the axis."),
        tags$p(tags$strong("Comparing subjects."), paste0(
               " ", donor_share, ", whatever its number of objects. Trend lines and the strips under the scatter",
               " use the same subject weights. Pseudotime by subject shows each subject's distribution and the share of",
               " its eligible objects that are on the axis.")),
        tags$p(tags$strong("Y axis."),
               " Cell-type fraction is the percentage of the stated denominator: typed intra endocrine cells for",
               " the endocrine classes, all intra + peri (0–20 µm) cells for the immune classes, and the region's",
               " cells outside the five immune input classes for the other classes. Cell-type ratio is",
               " log(1 + cells / intra endocrine cells). Marker expression is the mean of the object's intra cells",
               " on the cohort marker scale (0-1). Marker means and ratios are not tested against the score."),
        cell_typing_help(),
        unclassified_help_ui()),
      # The status line reports the eligible objects, the objects on the axis and each donor's share.
      uiOutput(ns("traj_status")),
      control_grid(columns = 3,
        control_group("Measure",
          # Y-axis measure: the fraction a registered feature test is about, the cell-type ratio
          # log(1 + cells / intra endocrine cells), or the mean marker expression of the intra cells.
          selectInput(ns("traj_y_mode"), "Y axis",
                      choices = c("Cell-type fraction (%)" = "fraction",
                                  "Cell-type ratio (log1p per intra endocrine cell)" = "ratio",
                                  "Marker expression" = "marker"),
                      selected = "fraction"),
          conditionalPanel(
            condition = "input.traj_y_mode == 'ratio'", ns = ns,
            selectInput(ns("traj_ratio_region"), "Count cells in",
                        choices = BARLOW_RATIO_REGIONS, selected = "core")
          )
        ),
        control_group("Feature",
          # The tested fractions are part of the page, so the selector exists in every mode. Its region is
          # the heading of each group of choices.
          conditionalPanel(
            condition = "input.traj_y_mode == 'fraction'", ns = ns,
            selectInput(ns("traj_fraction_feature"), "Cell class",
                        choices = balanced_feature_choices(ready),
                        selected = balanced_feature_default(ready))
          ),
          # The cell-type selector of ratio mode or the marker selector of marker mode.
          uiOutput(ns("traj_feature_selector"))
        ),
        # Owner, 2026-10-26: the Clear selection button lives in the Data controls.
        control_group("Selected object", clear_selection_button(ns))
      )
      ),
      control_panel("View controls",
        help = list(
          tags$p("View controls change how the pseudotime scatter and the UMAPs are drawn. Click the panel's title",
                 " to open or close it."),
          tags$p(tags$strong("Pseudotime scale."),
                 " Subject-balanced percentile runs from 0 to 1 with every subject counting equally. Score is the value",
                 " the percentile is taken from; 0 is the ND mean."),
          tags$p(tags$strong("Trend lines."),
                 " LOESS fits, overall or per subject status, weighted so that every subject counts equally, with an",
                 " optional 95% confidence band.")),
        control_grid(columns = 3,
          control_group("Pseudotime and trends",
            selectInput(ns("pt_scale"), "Pseudotime scale",
                       choices = BALANCED_PT_SCALES,
                       selected = "percentile"),
            selectInput(ns("traj_show_trend"), "Trend lines",
                       choices = c("None" = "none",
                                   "Overall" = "overall",
                                   "By Subject Status" = "by_donor"),
                       selected = "by_donor"),
            checkboxInput(ns("traj_trend_ci"), "95% CI band on trends",
                          value = TRUE)
          ),
          control_group("Points",
            checkboxInput(ns("traj_spread_ties"), "Spread tied points (display only)", value = TRUE),
            selectInput(ns("traj_point_size"), "Point size by",
                       choices = c("Cell Count" = "total_cells",
                                   "Islet Diameter" = "islet_diam_um",
                                   "Uniform" = "uniform"),
                       selected = "total_cells"),
            sliderInput(ns("traj_point_size_slider"), "Point size",
                        min = 0.5, max = 5.0, value = 3.7, step = 0.1),
            sliderInput(ns("traj_alpha"), "Point transparency",
                        min = 0, max = 0.95, value = 0.4, step = 0.05)
          ),
          control_group("Color",
            selectInput(ns("traj_color_by"), "Color points by",
                       choices = c("Subject Status" = "donor_status",
                                   "Subject ID" = "donor_id",
                                   "Leiden (res 0.3)" = "leiden_0.3",
                                   "Leiden (res 0.5)" = "leiden_0.5",
                                   "Leiden (res 0.8)" = "leiden_0.8",
                                   "Leiden (res 1.0)" = "leiden_1.0"),
                       selected = "donor_status"),
            selectInput("traj_donor_palette", "Subject status colors",
                        choices = names(DONOR_PALETTES),
                        selected = "Bright"),
            div(style = "border: 1px solid var(--islet-border-strong); padding: 8px 10px; border-radius: 5px; background-color: var(--islet-surface-2);",
              uiOutput(ns("traj_legend"))
            )
          )
        )
      )
    ),
    fluidRow(class = "trajectory-overview-row",
      # Left card: the scatter, the three status strips and the registered test of the selected class.
      column(7,
        div(class = "card trajectory-controls trajectory-main-card", style = "padding: 15px;",
          card_title_help("Pseudotime", help = list(
            tags$p("Each fitted object's selected value against pseudotime. The three strips below use the same 25 bins.",
                   " Each row shows how that disease status's subject weight is spread along the axis, with every subject",
                   " counting equally; hover for the share and the object count in each bin."),
            tags$p(tags$strong("Pseudotime."), paste0(
                   " Each object gets a score from nine cell fractions in two halves. Endocrine half, intra: ",
                   class_label("Beta cell"), " share (lower = higher pseudotime) and ", class_label("Alpha cell"), ", ",
                   class_label("Delta cell"), " and ", class_label("CHGA+ hormone-negative"),
                   " shares (higher = higher pseudotime) of the typed intra endocrine cells. Immune half, intra + peri (0–20 µm): ",
                   class_label("CD8a Tcell"), ", ", class_label("CD4 Tcell"), ", ", class_label("B cell"), ", ",
                   class_label("Macrophage_LGALS3+"), " and ", class_label("Macrophage_LGALS3-"),
                   " as fractions of all cells (higher = higher pseudotime).")),
            tags$p(tags$strong("Comparison set."),
                   " Each fraction is ranked among ND objects of similar size: the 200 ND objects nearest in cell",
                   " count and intra area, taken from the other ND subjects when the object is itself ND. An object",
                   " with one to three intra endocrine cells has its endocrine fractions ranked among ND objects",
                   " with the same endocrine count. Every ND subject carries the same weight."),
            tags$p(tags$strong("Normal score."),
                   " The rank is expressed as a percentile and converted to the matching value of a standard normal",
                   " curve, so the nine fractions share one scale. In each half the signed values are added and",
                   " scaled. The score is the mean of the two halves; 0 is the ND mean."),
            tags$p("Pseudotime is the percentile of the score among the fitted objects with every subject counting",
                   " equally. There is no root object. Diagnosis is used once, to name the ND reference subjects."),
            tags$p(tags$strong("Reading it."), paste0(
                   " The score is a cross-sectional ordering. Each subject contributed tissue at a single time point,",
                   " and chronology is unknown. ", class_label("Beta cell"), " share is half of the score, so its",
                   " trend along the axis is built in. One cell can move a small object far: hover shows each",
                   " object's largest one-cell shift and marks objects with one or two intra endocrine cells and",
                   " objects outside the ND size range. Tied points are spread for visibility; clear Spread tied",
                   " points to see exact positions.")),
            tags$p(tags$strong("Partial correlation."),
                   " For the selected class the line under the plot reports, inside each subject, the correlation",
                   " between the class fraction (ranked against ND objects of the same size) and the score after",
                   " removing what log cell count and log intra area explain. Subjects are the replicates: the median",
                   " over subjects, the number of subjects with the same sign, a Wilcoxon signed-rank p and a",
                   " Benjamini–Hochberg q. An input class is compared with the other half of the score only."),
            linked_help,
            unclassified_help_ui())),
          trajectory_linked_plotly(ns("traj_scatter"), height = 850),
          plotlyOutput(ns("traj_heatmap"), height = 112),
          # The registered test of the selected class, and every registered test as a CSV. The button stays
          # on the page in every Y-axis mode.
          div(style = "display: flex; align-items: flex-start; gap: 12px; margin-top: 8px;",
            div(style = "flex: 1; min-width: 0; font-size: 14px; line-height: 1.4; color: var(--islet-fg);",
              textOutput(ns("traj_feature_stats"))),
            downloadButton(ns("dl_feature_tests_csv"), "Download feature tests CSV",
                           class = "btn-sm btn-outline-secondary"))
        )
      ),
      # Keep the UMAP and pseudotime cards in one row; segmentation gets its own
      # full-width row so it cannot leave an empty column below pseudotime.
      column(5,
        div(class = "card trajectory-main-card", style = "padding: 15px;",
          card_title_help("UMAPs", help = list(
            tags$p(tags$strong("UMAPs and Leiden clusters."),
                   " These panels use the saved layout shown on the Spatial tab. The composition embedding uses",
                   " each object's intra endocrine proportions (Beta, Alpha, Delta and CHGA⁺ hormone-negative).",
                   " Objects with a pseudotime and no saved coordinates still appear in the scatter and PAGA.",
                   if (is.null(analysis)) " The upper UMAP shows subject status and the lower UMAP shows the selected feature." else " Choose disease group, subject ID, final Leiden cluster, calibrated intra area (µm²) or one of the four fitted fractions for each panel. Each fraction uses all four typed intra endocrine populations as its denominator. Hover shows each object's pseudotime and score."),
            linked_help,
            unclassified_help_ui())),
          tags$p(textOutput(ns("traj_umap_coverage"), inline = TRUE)),
          if (is.null(analysis)) h5("UMAP: Subject Status", style = "font-size: 13px; margin-top: 8px;") else
            selectInput(ns("workbook_umap_left"), "Upper UMAP color", SPATIAL_UMAP_COLOR_CHOICES, selected="donor_status"),
          trajectory_linked_plotly(ns("traj_umap_donor"), height = 320),
          div(style = "text-align: right; margin-top: 6px;",
            downloadButton(ns("dl_umap_donor"), "Download PNG",
                           class = "btn-sm btn-outline-primary")),
          hr(style = "margin: 12px 0;"),
          if (is.null(analysis)) h5(textOutput(ns("traj_umap_feature_title"), inline = TRUE),
             style = "font-size: 13px; margin-top: 0;") else
            selectInput(ns("workbook_umap_right"), "Lower UMAP color", SPATIAL_UMAP_COLOR_CHOICES, selected="frac_beta"),
          trajectory_linked_plotly(ns("traj_umap_feature"), height = 320),
          div(style = "text-align: right; margin-top: 6px;",
            downloadButton(ns("dl_umap_csv"), "Download CSV",
                           class = "btn-sm btn-outline-secondary"),
            downloadButton(ns("dl_umap_feature"), "Download PNG",
                           class = "btn-sm btn-outline-primary"))
        )
      )
    ),
    fluidRow(
      column(12,
        div(class = "card trajectory-segmentation-card", style = "padding: 15px; margin-bottom: 20px;",
          h5("Segmentation Map", style = "margin-top: 0;"),
          uiOutput(ns("segmentation_viewer_panel"))
        )
      )
    ),
    fluidRow(
      column(12,
        div(class = "card", style = "padding: 15px; margin-bottom: 20px;",
          card_title_help("Multi-Feature Heatmap", style = "color: var(--islet-heading); margin: 0 0 8px;",
            help = list(tags$p("The pseudotime scale shown is cut into equal bins; each row is a feature's subject-weighted",
                               " bin means, standardized across bins and clipped at ±2.5."),
                        unclassified_help_ui())),
          fluidRow(
            column(8, uiOutput(ns("multi_heatmap_marker_selector"))),
            column(4, sliderInput(ns("multi_heatmap_nbins"), "Number of bins:", min = 10, max = 40, value = 20, step = 5))
          ),
          plotOutput(ns("traj_multi_heatmap"), height = "auto"),
          div(style = "text-align: right; margin-top: 8px;",
            downloadButton(ns("dl_multi_heatmap_csv"), "Download CSV",
                           class = "btn-sm btn-outline-secondary"),
            downloadButton(ns("dl_multi_heatmap"), "Download PNG",
                           class = "btn-sm btn-outline-primary"))
        )
      )
    ),
    # ---- Display graph of the two half-scores (PAGA-initialised force-directed layout) ----
    # Two panels draw the registered layout, each with its own color choice. The layout is read on request.
    fluidRow(
      column(12,
        div(class = "card paga-comparison-card", style = "padding: 15px; margin-bottom: 20px; overflow: visible;",
          card_title_help("PAGA Force-Directed Layout",
            style = "color: var(--islet-heading); margin: 0 0 8px;",
            help = list(tags$p("A PAGA-initialised force-directed layout of a 15-nearest-neighbour graph on the two",
                               " half-scores (Leiden resolution 1). It draws the two halves of the score in two",
                               " dimensions. It does not order the objects and is not evidence for the score. The axes",
                               " have no units."),
                        tags$p("Nearby markers are shifted by up to 2% of the longest fitted axis span for readability. Both panels use the same shifts, and the CSV includes the fitted and displayed positions."),
                        tags$p("Choose a subject characteristic under Color by to see its recorded value across the layout. Each islet inherits its subject’s value. For numeric gradients, gray points have a missing, inapplicable, or censored value; hover for details."),
                        tags$p("Hover over an object to highlight it in both PAGA panels and the other linked plots. Click to open its segmentation map."),
                        unclassified_help_ui())),
          checkboxInput(ns("paga_show_layout"), "Show PAGA layout",
                        value = FALSE),
          conditionalPanel(
            condition = "input.paga_show_layout", ns = ns,
          fluidRow(
            column(3,
              sliderInput(ns("paga_point_size"), "Point size",
                          min = 0.3, max = 4.0, value = 1.0, step = 0.1)
            ),
            column(9, uiOutput(ns("paga_note")))
          ),
          fluidRow(
            column(6,
              selectInput(ns("paga_color_by"), "Color by", choices = PAGA_COLOR_CHOICES,
                          selected = "pseudotime", width = "100%"),
              plotlyOutput(ns("paga_layout"), height = 710)
            ),
            column(6,
              selectInput(ns("paga_color_right"), "Color by", choices = PAGA_COLOR_CHOICES,
                          selected = "donor_status", width = "100%"),
              plotlyOutput(ns("paga_layout_right"), height = 710)
            )
          ),
          div(style = "text-align: right; margin-top: 8px;",
            downloadButton(ns("dl_paga_csv"), "Download CSV",
                           class = "btn-sm btn-outline-secondary"))
          )
        )
      )
    ),
    workbook_view_ui(ns("workbook"), "trajectory")
  )
}
