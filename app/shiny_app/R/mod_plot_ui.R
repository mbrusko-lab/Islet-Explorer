# ---------- Plot module UI ----------
# Exports: plot_main_ui(id)
# All Plot-related inputs are namespaced by this module, except the app-wide synced control
# sidebar_donor_palette, whose id keeps its old name. The outlier exclusion (sidebar_remove_outliers,
# sidebar_outlier_z, show_outlier_table) is no longer rendered (owner, 2026-10-26: "remove the outlier removal
# function from the app ... make sure all data is shown by default"); app.R keeps its reactives at their defaults
# (off, z 3), so every object is shown and the server paths that read them are unchanged.
# Controls sit in the tab's Data / View panels (control_panel(), 2026-10-17), as on every tab; the left
# sidebar they used to occupy is gone. The hidden Statistics tab reads the same inputs.

#' Plot tab: Data / View control panels, the two plot cards and the drill-down panel. Each panel and card carries
#' its own help ("?" beside its title).
plot_main_ui <- function(id, extra_panel = NULL) {
  ns <- NS(id)
  tagList(
    singleton(tags$script(src = islet_asset("trajectory-links.js"))),
    # Frozen under the page header while the tab scrolls (tab_controls()); its parent row holds the whole tab.
    column(12, class = "tab-controls",
      # Owner, 2026-12-09: shorter help; controls regrouped into five shorter columns so the panels take less height.
      control_panel("Data controls",
        help = list(
          phenotype_rules_button("show_phenotype_rules_plot"),
          object_classes_help(),
          tags$p(tags$strong("Regions."), " Intra: cells centered inside the object. Peri: cells centered 0–20 µm",
                 " outside it. Density divides a count by the region's area."),
          tags$p(tags$strong("Microenvironment."), " The share of the intra + peri (0–20 µm) area covered by a",
                 " marker-defined structure."),
          tags$p(tags$strong("IAA"), " includes micro-IAA. Measures above zero in fewer than 1% of objects are not offered."),
          unclassified_help_ui()),
        control_grid(columns = 5,
          control_group("Objects",
            # Non-namespaced: synced with the Spatial tab's copy (app.R).
            object_class_selector("object_classes"),
            selectInput(ns("mode"), "Data layer",
                        choices = c("Microenvironment", "Cell Populations"),
                        selected = "Cell Populations")
          ),
          control_group("Measure",
            uiOutput(ns("dynamic_selector")),
            uiOutput(ns("metric_selector")),
            uiOutput(ns("macrophage_reportability_note"))
          ),
          control_group("Subjects",
            checkboxGroupInput(ns("groups"), "Subject status",
                               choices = c("ND", "Aab+", "T1D"),
                               selected = c("ND", "Aab+", "T1D"),
                               inline = TRUE),
            checkboxGroupInput(ns("aab_flags"), "Autoantibodies",
                               choices = AAB_ASSAYS, selected = character(0), inline = TRUE),
            uiOutput(ns("gender_filter_ui")),
            uiOutput(ns("age_filter_ui"))
          ),
          control_group("Object area",
            uiOutput(ns("area_filter_ui")),
            sliderInput(ns("binwidth"), "Area bin width (\u00b5m\u00b2)",
                        min = 100, max = 10000, value = PLOT_AREA_BIN_DEFAULT, step = 100, sep = ",")
          ),
          # The outlier exclusion controls are not rendered since 2026-10-26 (owner): every object is shown.
          control_group("Exclusions and selection",
            checkboxInput(ns("exclude_zero_top"), "Exclude zero values (left plot)", value = FALSE),
            checkboxInput(ns("exclude_zero_dist"), "Exclude zero values (right plot)", value = FALSE),
            # Owner, 2026-10-26: the Clear selection button lives in the Data controls.
            clear_selection_button(ns)
          )
        )
      ),
      control_panel("View controls",
        help = list(
          tags$p("Fit 99% of objects ends an axis just above the 99th percentile and draws the few objects beyond it",
                 " as triangles at its edge (true value in the hover).")),
        control_grid(columns = 5,
          control_group("Color",
            selectInput(ns("plot_color_by"), "Color points by",
                        choices = c("Subject Status" = "donor_status", "Subject ID" = "donor_id"),
                        selected = "donor_status"),
            # Non-namespaced: global donor palette, synced with Trajectory and Spatial (app.R).
            selectInput("sidebar_donor_palette", "Subject status colors",
                        choices = names(DONOR_PALETTES), selected = "Bright")
          ),
          control_group("Points",
            checkboxInput(ns("show_points"), "Show individual points", value = TRUE),
            sliderInput(ns("pt_size"), "Point size", min = 0.3, max = 4.0, value = 3.0, step = 0.1),
            sliderInput(ns("pt_alpha"), "Point transparency", min = 0, max = 0.95, value = 0.4, step = 0.05)
          ),
          control_group("Axes",
            checkboxInput(ns("log_scale"), "Log scale y-axis", value = FALSE),
            checkboxInput(ns("log_scale_x"), "Log scale x-axis (area plots)", value = FALSE),
            # Owner, 2026-10-21: a few extreme objects squeezed the rest of the data into the bottom of the plot.
            radioButtons(ns("axis_range"), "Axis range",
                         choices = c("Fit 99% of objects" = "bulk", "Fit every object" = "all"),
                         selected = "bulk", inline = TRUE)
          ),
          control_group("Against area",
            radioButtons(ns("stat"), "Summary statistic",
                         choices = c("Mean\u00b1SE" = "mean_se",
                                     "Mean\u00b1SD" = "mean_sd",
                                     "Median + IQR" = "median_iqr"),
                         selected = "mean_se", inline = TRUE),
            radioButtons(ns("add_smooth"), "Trend line", choices = c("None", "LOESS"),
                         selected = "None", inline = TRUE)
          ),
          control_group("By subject status",
            radioButtons(ns("dist_type"), "Plot type", choices = c("Violin", "Box"),
                         selected = "Violin", inline = TRUE)
          )
        )
      )
    ),
    # The excluded-outlier table's slot (empty while the outlier controls are not rendered, 2026-10-26).
    column(12, uiOutput(ns("plot_outlier_info"))),
    # The two plot cards: each plots any plot type (R/plot_types.R, owner 2026-10-21), opening on the two it always
    # showed. The right card widens to fill the row when no extra panel (e.g. the AI chat card) is present.
    column(6, plot_card_ui(ns, "left", "plt", "dl_summary")),
    column(if (is.null(extra_panel)) 6 else 4, plot_card_ui(ns, "right", "dist", "dl_distribution_csv")),
    # Extra panel (e.g., AI chat) injected between cards and full-width panels
    extra_panel,
    # Full-width card below both plot cards: segmentation/drill-down viewer
    column(12,
      uiOutput(ns("segmentation_viewer_panel"))
    ),
    # Every donor's whole cell make-up (R/donor_composition.R).
    column(12, donor_composition_card_ui(ns)),
    # Per-donor counts of each endocrine object class (uniform root only): the one place Singles are shown.
    if (!is.null(load_object_counts())) column(12, object_counts_card_ui(ns)),
    workbook_view_ui(ns("workbook"), "plot")
  )
}

#' One plot card: its title is the chosen plot type; the Plot type selector, the CSV button and, for the types that
#' need one, the x measure or clinical value selector sit on the card.
plot_card_ui <- function(ns, card, plot_id, dl_id) {
  type_id <- paste0(card, "_type")
  default <- if (card == "left") "diameter" else "status"
  side <- if (card == "left") "Left" else "Right"
  div(class = "card plot-type-card",
      style = paste0("margin-bottom: 20px; padding: 15px; border: 1px solid var(--islet-border-strong);",
                     " border-radius: 8px; height: clamp(600px, 75vh, 1400px); display: flex; flex-direction: column;",
                     " gap: 8px; overflow: visible;"),
    div(class = "plot-type-header",
      div(style = "display: flex; align-items: center; gap: 4px; min-width: 0;",
        h5(textOutput(ns(paste0(card, "_title")), inline = TRUE), style = "margin: 0; color: var(--islet-fg);"),
        do.call(card_help, c(list(paste(side, "plot help")), list(plot_types_help())))),
      div(class = "plot-type-toolbar",
        div(class = "plot-type-select",
            selectInput(ns(type_id), "Plot type", choices = PLOT_TYPE_CHOICES, selected = default, width = "100%")),
        downloadButton(ns(dl_id), "CSV", class = "btn-sm btn-outline-secondary",
                       style = "font-size: 11px; padding: 2px 8px;"))
    ),
    conditionalPanel(sprintf("input['%s'] == 'xy'", ns(type_id)),
      div(class = "plot-type-select",
          selectInput(ns(paste0(card, "_x_measure")), "X axis", choices = NULL, width = "100%"))),
    conditionalPanel(sprintf("input['%s'] == 'clinical'", ns(type_id)),
      div(class = "plot-type-select",
          selectInput(ns(paste0(card, "_clinical")), "Clinical value", choices = NULL, width = "100%"))),
    div(style = "flex: 1; min-height: 0; display: flex;",
      plotlyOutput(ns(plot_id), height = "calc(100% - 28px)")
    )
  )
}
