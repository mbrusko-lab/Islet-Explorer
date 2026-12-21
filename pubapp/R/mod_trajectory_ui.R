# plotlyOutput() returns a tag list, and tagAppendAttributes() on a tag list adds its arguments as children, so
# the class used to print as text under each plot and never reached the widget. Put it on the widget's div.
trajectory_linked_plotly <- function(output_id, height) {
  widget <- plotlyOutput(output_id, height = height)
  widget[[1]] <- tagAppendAttributes(widget[[1]], class = "trajectory-linked-plot")
  widget
}

trajectory_ui <- function(id) {
  ns <- NS(id)
  # The registered cohort tables of this data root, or NULL. They hold the composition UMAP of the fitted objects.
  analysis <- workbook_analysis()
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
        tags$p(tags$strong("Fitted objects."), sprintf(paste0(
               " Every complete islet and cluster with %d or more intra cells and at least one measured peri cell,",
               " whatever its class, as in Barlow et al. 2024. An object does not need a β cell. The Endocrine",
               " objects selector of the other tabs does not change the fit."), TRAJ_MIN_CELLS)),
        tags$p(tags$strong("Y axis."),
               " Cell-type ratio is log(1 + cells / intra endocrine cells), with peri meaning 0–20 µm. Marker",
               " expression is the mean of the object's intra cells on the cohort marker scale (0-1)."),
        cell_typing_help(),
        unclassified_help_ui()),
      # The status line reports the endocrine objects, the fitted objects and the subjects.
      uiOutput(ns("traj_status")),
      control_grid(columns = 3,
        control_group("Measure",
          # Y-axis measure: the cell-type ratio log(1 + cells / intra endocrine cells), or the mean marker
          # expression of the intra cells.
          # No "Cell-type fraction" choice (owner, 2026-12-09); Cell-type ratio is the default.
          selectInput(ns("traj_y_mode"), "Y axis",
                      choices = c("Cell-type ratio (log1p per intra endocrine cell)" = "ratio",
                                  "Marker expression" = "marker"),
                      selected = "ratio"),
          conditionalPanel(
            condition = "input.traj_y_mode == 'ratio'", ns = ns,
            selectInput(ns("traj_ratio_region"), "Count cells in",
                        choices = BARLOW_RATIO_REGIONS, selected = "core")
          )
        ),
        control_group("Feature",
          # Owner, 2026-12-09: the cell-type fraction is no longer a Y-axis choice, so its selector is gone.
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
                 " Rank-normalized spreads the fitted objects evenly from 0 to 1. Raw DPT keeps the diffusion distances."),
          tags$p(tags$strong("Trend lines."),
                 " LOESS fits, overall or per subject status, weighted by log(1 + cells), with an optional 95%",
                 " confidence band. Subjects with more fitted objects have more influence.")),
        control_grid(columns = 3,
          control_group("Pseudotime and trends",
            selectInput(ns("pt_scale"), "Pseudotime scale",
                       choices = TRAJ_PT_SCALES,
                       selected = "rank"),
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
      # Left card: the scatter and the three status strips.
      column(7,
        div(class = "card trajectory-controls trajectory-main-card", style = "padding: 15px;",
          card_title_help("Pseudotime", help = list(
            tags$p("Each fitted object's selected value against pseudotime. The three strips below use the same 25 bins.",
                   " Each row shows how that disease status's fitted objects are spread along the axis; hover for the",
                   " share and the object count in each bin."),
            tags$p(tags$strong("Pseudotime."),
                   " Diffusion pseudotime (scanpy DPT) on each object's cell make-up, after Barlow et al. 2024:",
                   " log(1 + cells / intra endocrine cells) for each cell class, with summed nerve, lymphatic and",
                   " vessel overlaps. Endocrine classes are counted in the intra region only and exocrine cells in",
                   " the peri region (0–20 µm) only; macrophages enter as Gal3⁺ and Gal3⁻. Objects are joined to",
                   " their 15 nearest neighbours by cosine distance."),
            tags$p(tags$strong("Root."),
                   " Pseudotime is the diffusion distance from one ND islet, marked with a star. It is the ND islet",
                   " nearest the end of the diffusion map chosen by its shape and the number of subjects there."),
            tags$p(tags$strong("Reading it."), paste0(
                   " The order is cross-sectional. Each subject contributed tissue at a single time point, and",
                   " chronology is unknown. ", unname(phenotype_text("Beta cell")), " and the other cell classes are",
                   " inputs, so their trends along the axis are partly built in. Tied points are spread for",
                   " visibility; clear Spread tied points to see exact positions.")),
            linked_help,
            unclassified_help_ui())),
          trajectory_linked_plotly(ns("traj_scatter"), height = 850),
          plotlyOutput(ns("traj_heatmap"), height = 112)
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
                   if (is.null(analysis)) " The upper UMAP shows subject status and the lower UMAP shows the selected feature." else " Choose disease group, subject ID, final Leiden cluster, calibrated intra area (µm²) or one of the four endocrine fractions for each panel. Each fraction uses all four typed intra endocrine populations as its denominator. Hover shows each object's pseudotime."),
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
            help = list(tags$p("The pseudotime scale shown is cut into equal bins; each row is a feature's",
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
    # ---- PAGA force-directed layout of the fitted graph ----
    # Two panels draw one fitted layout, each with its own color choice. The layout is drawn on request.
    fluidRow(
      column(12,
        div(class = "card paga-comparison-card", style = "padding: 15px; margin-bottom: 20px; overflow: visible;",
          card_title_help("PAGA Force-Directed Layout",
            style = "color: var(--islet-heading); margin: 0 0 8px;",
            help = list(tags$p("The PAGA-initialised ForceAtlas2 layout of the 15-nearest-neighbour graph the pseudotime is",
                               " fitted on (Leiden resolution 1), after Barlow et al. 2024. Each point is one fitted",
                               " object. The axes have no units."),
                        tags$p("Nearby markers are shifted by up to 2% of the longest fitted axis span for readability. The DPT root is ringed and stays in place. Both panels use the same shifts, and the CSV includes the fitted and displayed positions."),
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
                          selected = "pseudotime_raw", width = "100%"),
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
    if (!is.null(analysis)) workbook_card(
      "Pseudotime by subject",
      p(sprintf(paste0("Each box is one subject's fitted objects and the marker is the subject median. The percentage under each ",
                       "subject is the share of its endocrine objects that are in the fit (%d or more intra cells)."), TRAJ_MIN_CELLS)),
      plotlyOutput(ns("fit_subjects_plot"), height = "470px"),
      downloadButton(ns("dl_fit_objects"), "Download fitted objects", class = "btn-sm btn-outline-secondary"),
      downloadButton(ns("dl_fit_subjects"), "Download subject summaries", class = "btn-sm btn-outline-secondary")
    )
  )
}
