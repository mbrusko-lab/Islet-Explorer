# Islet Explorer app architecture

Moved from CLAUDE.md on 2026-12-10; current reference.

## App Architecture (Modular - Feb 2026)

The Shiny app lives in `app/shiny_app/` and uses a modular architecture:

```
app/shiny_app/
  app.R                        # Entrypoint: UI layout, CSS, server wiring, root-level outputs
  R/
    00_globals.R               # Package loads, constants, feature flags, palettes, paths (ISLET_DATA_ROOT)
    data_loading.R             # prep_data(), bin_islet_sizes(); legacy load_master_auto()
    utils_stats.R              # summary_stats(), per_bin_anova(), per_bin_kendall(), cohens_d(), eta_squared(), pairwise_wilcox()
    utils_safe_join.R          # safe_left_join(), add_islet_key(), compute_diameter_um()
    segmentation_helpers.R     # GeoJSON cache, build_segmentation_base_plot(), render_islet_segmentation_plot()
    drilldown_helpers.R        # PHENOTYPE_COLORS, load_islet_cells(), render_islet_drilldown_plot(), render_drilldown_summary()
    viewer_helpers.R           # Avivator URL builders, channel config, environment detection
    ai_helpers.R               # OpenAI credential loading, call_openai_chat() (inert unless ISLET_ENABLE_AI)
    00_audit.R                 # data-audit helpers
    01_runtime_data_backend.R  # release manifest, summary Parquet, embedded DuckDB (production backend)
    workbook_analysis.R        # workbook_* analysis tables
    object_class_rule.R        # endocrine object-class rule check (every served object)
    object_counts.R            # served object counts
    plot_types.R / plot_figures.R / plot_helpers.R  # Plot tab types, figures and helpers
    donor_composition.R        # composition by subject card
    microenvironment.R         # microenvironment densities (intra + peri)
    macrophage_reportability.R # macrophage reportability
    public_cell_labels.R       # public cell labels from the v33 vocabulary
    region_terminology.R       # intra / peri terminology
    spatial_islet_immune.R     # Spatial islet-immune helpers
    trajectory_donor_metadata.R # Trajectory subject metadata
    trajectory_links.R         # linked-plot hover and click
    unclassified_help.R        # Unclassified help text
    mod_plot_ui.R / mod_plot_server.R           # Plot tab (scatter, distribution, outliers, segmentation+drilldown panel)
    mod_trajectory_ui.R / mod_trajectory_server.R  # Trajectory tab (UMAP, heatmap, pseudotime, segmentation+drilldown panel)
    barlow_pseudotime.R        # composition feature table and ratio values (its destiny fit is unused since 2026-12-04)
    paga_layout.R              # registered pseudotime and PAGA layout: trajectory_registered(), paga_result()
    balanced_trajectory.R      # registered balanced pseudotime: donor-weighted bins, feature fractions, labels, provenance
    mod_viewer_ui.R / mod_viewer_server.R       # Viewer tab (OME-TIFF, Avivator iframe)
    mod_statistics_ui.R / mod_statistics_server.R  # Statistics tab (5-section narrative)
                                #   HIDDEN since Aug 2026 — gated on SHOW_STATISTICS_TAB
                                #   (00_globals.R, default 0). Set =1 in .Renviron to restore.
    spatial_helpers.R           # Spatial loaders; Parquet/DuckDB production backend + development CSV cache
    mod_spatial_ui.R / mod_spatial_server.R     # Spatial tab (neighborhood cards, tissue scatter, Leiden UMAPs)
    mod_inflammation_ui.R / mod_inflammation_server.R  # Inflammation tab (edgeR abundance,
                                #   Bodenmiller infiltration score, nPOD donor cohort table)
                                #   HIDDEN since Aug 2026 — gated on SHOW_INFLAMMATION_TAB
                                #   (00_globals.R, default 0). Set =1 in .Renviron to restore.
    mod_ai_assistant_ui.R / mod_ai_assistant_server.R  # AI chat panel
  python/
    paga_pseudotime.py         # retired live scanpy fit; unreachable since 2026-12-04 (the app reads registered values)
  www/                         # Static assets (images, logos)
```

`app.R` is the ONLY entrypoint — it contains no `source()` calls; Shiny auto-sources `R/`.
The superseded `app_original.R` (pre-modularization monolith) and `app_modular.R` (stale
entrypoint snapshot) were moved to `archive/shiny_app/` in Jul 2026: Shiny never loaded
them, but they sat in the deployed directory where 5,400 lines of dead code read as live.
**`www/logo.png` is a symlink to `app/docs/logo.png`** — that file is a live asset, not a
stray doc.

### Data Loading

Production validates the release manifest and loads prepared summary Parquet through
`01_runtime_data_backend.R`; large spatial tables are queried read-only with embedded
DuckDB. It fails closed and never substitutes a development dataset. The release's data
schema must equal `ISLET_DATA_SCHEMA` (`ISLET_RELEASE_SCHEMAS`: "1" the earlier frozen release, "5"
uniform 20-subject, which also carries `summary/embedding_metadata.json` into `prepared()`). `ISLET_RUNTIME_MODE`
defaults to "development" and `ISLET_DATA_SCHEMA` to "1" (`01_runtime_data_backend.R`). In production mode
`load_shared_prepared_data()` calls `load_prepared_release()`, which reads the serialized output of `prep_data()` from the
release's Parquet summaries and never calls `prep_data()`. In development mode it reads the legacy master inputs under
`ISLET_DATA_ROOT` through `load_master_auto()` (H5AD first, then Excel) and calls `prep_data()` on them, whether or not a
manifest is present; those inputs are absent from this checkout. To load a sealed release root as production does, set
`ISLET_RUNTIME_MODE=production`, `ISLET_DATA_SCHEMA=5` and `ISLET_DATA_ROOT=<sealed release root>`.

### Shared Reactive State (wired in app.R server)

- `prepared()` - core data reactive built from the release manifest, consumed by Plot, Trajectory, Statistics, Spatial
- `selected_islet` - reactiveVal with `case_id`, `islet_key`, `centroid_x/y`, `donor_status`, `donor_age`, `donor_gender`
- `forced_image` - reactiveVal, written by Trajectory, read by Viewer
- `active_tab` - `reactive(input$tabs)`, passed to Plot and Trajectory to prevent duplicate output IDs
- `active_donor_colors` - reactive from `donor_palette_name()`, synced across 3 non-namespaced inputs: `sidebar_donor_palette` (Plot View controls), `traj_donor_palette` (Trajectory), `spatial_donor_palette` (Spatial)

### Critical: Root-Level Outputs + Active Tab Guard

The following render outputs are defined in **app.R** at the root level, NOT inside any module:
- `output$islet_segmentation_view` - GeoJSON boundary plot (shared by Plot + Trajectory)
- `output$islet_drilldown_view` - Single-cell spatial overlay plot
- `output$islet_drilldown_summary` - Cell composition bar chart
- `output$islet_drilldown_table` - Core/peri cell counts

Both Plot and Trajectory tabs embed these using non-namespaced `plotOutput("islet_segmentation_view")` etc. **IMPORTANT**: Each module's `segmentation_viewer_panel` renderUI must guard with `if (active_tab() != "Plot") return(NULL)` (or `"Trajectory"` respectively). Without this guard, both renderUIs fire when `selected_islet()` changes, creating duplicate DOM IDs — Shiny can only bind one, causing the other to gray out. Shiny `renderUI` fires based on reactive dependencies, NOT tab visibility.

### Non-Namespaced Inputs for Root-Level Outputs

The segmentation panel `renderUI` in both modules generates non-namespaced inputs:
- `drilldown_view_mode` - "Boundaries" or "Single Cells" toggle
- `drilldown_color_by` - "phenotype" or a marker column name
- `drilldown_show_peri` - Whether to show peri-islet cells

These are read by the root-level `renderPlot` outputs in `app.R`.

### Linked Plots: Hover and Click Selection

- The Trajectory tab's scatter and two UMAPs, (since 2026-10-19) the Plot tab's size scatter and distribution plot, and (since 2026-10-21) the Spatial tab's two UMAPs are linked plots: `trajectory_link_plot(p, ns)` (`R/trajectory_links.R`) marks the keyed marker traces (`trajectory_link_key()`, `"donor|Islet_N"`) and attaches `www/trajectory-links.js`. Hover rings the same object in every plot of the tab in the browser, with no server traffic; a click (plotly_click or native pointer events, so it works on macOS, where plotly_click is suppressed) sends `input$linked_click`, which each module validates and passes to the shared `select_islet_from_key()` (`segmentation_helpers.R`). Plotly's own Shiny events are switched off for these widgets.
- Each module sends `linked_state` (the pinned key and whether its tab is active), so a selection rings in every tab; "Clear selection" releases it. The `islet_click_bridge()` native-click helper that preceded this was removed on 2026-10-19 once no plot used it. The three tabs' segmentation panels are one builder, `segmentation_viewer_panel_ui()` (`segmentation_helpers.R`; "wide" on Plot and Spatial, "stacked" on Trajectory).
