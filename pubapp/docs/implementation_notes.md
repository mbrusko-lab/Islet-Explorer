# Shiny app implementation notes

Current implementation contracts for the deployed app. The scientific method and release state remain in [README.md](../../README.md#current-state), [trajectory.md](trajectory.md), [spatial.md](spatial.md) and [statistics.md](statistics.md). Paths below are relative to `pubapp/` unless stated otherwise. These notes describe the code as it stands; they are not a record of past rulings or superseded runs.

## Reviewer-facing wording

Text a reviewer reads uses **subject**, never donor: labels, titles, help text, hover text, legends, messages and CSV provenance headers. Internal identifiers keep their existing names (`donor_status`, `TRAJ_DONOR_FIELDS`, the release column `Donor Status` and file names). Text loaded from a release file passes through `subject_wording()` in `R/00_globals.R` for display; the release file itself is unchanged. `R/00_globals.R` also provides `phenotype_text()` and the `PHENOTYPE_ALIASES` mapping so historical phenotype names display consistently.

## Registered trajectory: UI and data contract

The method, the registered measurements and the served generation9 registration are in [trajectory.md](trajectory.md), sections 13–15. This section records the contract the running module uses. The app fits nothing: it reads one registered ordering with method id `nd_reference_balanced_percentile` (`BALANCED_METHOD` in `R/balanced_trajectory.R`). The ordering is cross-sectional; chronology is unknown.

### Readers

- `trajectory_registered(layout = FALSE)` in `R/paga_layout.R` is the only route to pseudotime and layout. It returns `workbook_default_graph(1, Inf, NULL, layout = layout)`, or `NULL` when that function or the registered files are absent.
- `workbook_default_graph(min_cells, max_cells, object_classes, layout = FALSE)` in `R/workbook_analysis.R` returns `NULL` unless `min_cells <= 1`, `max_cells` is infinite, no object classes are supplied and a registered workbook exists. Otherwise it returns one row per object on the axis, in file order.
- `workbook_analysis(root)` returns `NULL` without a manifest. It returns the registered tables plus `$trajectory_scores`, `$selected_resolution` and the parsed `$ready` from `workbook_ready.json`.

Columns of `workbook_default_graph()`, with the registered source column in brackets:

| Column | Content |
|---|---|
| `islet_id` | `case_id`, `_`, `object_key` |
| `object_uuid`, `case_id`, `donor_status` | identity; `case_id` is character |
| `pseudotime` | subject-balanced percentile of the score, 0–1 (`pseudotime_rank`) |
| `score` | mean of the two half-scores; 0 is the ND mean (`pseudotime_raw`) |
| `score_endocrine`, `score_immune` | the two half-scores |
| `donor_weight` | the object's share of the axis; one subject's weights total `1 / n_subjects` |
| `one_cell_shift` | largest change in pseudotime when one cell is added, removed or reclassified |
| `few_endocrine_cells`, `outside_nd_size_range` | logical flags |
| `leiden`, `fa_1`, `fa_2`, `total_cells_core` | with `layout = TRUE` only: `paga_cluster` as character, `paga_x`, `paga_y` and the intra cell count |

Attributes are `method`, `engine` ("registered ND-referenced balanced score"), `n_fitted`, `n_donors` and `registered_graph` (TRUE). With `layout = TRUE` they also include `n_clusters`, `layout_key`, `min_cells` and `max_cells`. There is no root attribute and no `is_dpt_root` column.

An object is on the axis when it has at least one typed intra β cell; there is no cell-count minimum or root object. The served registration has 3,713 eligible objects, 1,876 objects on the axis and 19 subjects. `output$traj_status` prints:

`<N> eligible objects | <M> on the axis (at least one typed intra β cell) | <D> subjects, each 1/<D> of the axis`

### Axes, hover and figures

- X axis (`pt_scale`, choices `BALANCED_PT_SCALES`): "Subject-balanced percentile" (`percentile`, default) or "Score" (`score`).
- Y axis (`traj_y_mode`): "Cell-type ratio (log1p per intra endocrine cell)" (`ratio`, default) or "Marker expression" (`marker`). The cell-type-fraction selector was removed; `balanced_feature_choices()` and `balanced_feature_statistics()` remain in `R/balanced_trajectory.R` without a Y-axis caller.
- The fixed line under the scatter reads: "Marker means and cell-type ratios are not tested against the score." `dl_feature_tests_csv` downloads `balanced_feature_table(ready)` under the provenance lines from `balanced_provenance(ready)`.
- `balanced_flag_lines()` appends "Largest one-cell shift: 0.22" when the shift is finite, "1–2 intra endocrine cells" for `few_endocrine_cells` and "Outside the ND size range" for `outside_nd_size_range`. The pseudotime hover line is labelled by `o$x_hover`.
- Trend lines in `trajectory_scatter_figure()` (`R/plot_figures.R`) fit LOESS with weight `df$donor_weight`, falling back to equal weights when the column is missing or not finite. The earlier `log1p(total_cells)` weight is retired. There is no root star.
- The three status strips use 25 bins of the displayed scale. `balanced_weighted_shares()` divides each state's subject-weighted objects in a bin by that state's total subject weight; each row sums to 1.
- The multi-feature heatmap uses `balanced_weighted_bin_means()`, `sum(weight * value) / sum(weight)` per bin, then z-scores rows and clamps them to `[-2.5, 2.5]`.
- "Pseudotime by subject" shows one box per subject with its median. The percentage below each subject is `retained_share`, the share of that subject's eligible objects that are on the axis.
- `traj_point_size` sizes points by cell count (default), islet diameter or uniformly. `traj_spread_ties` displaces tied positions for display only; trend lines and strips use the unmoved values.
- `traj_point_size` and the 95% CI bands default to a point size of 3.7 and bands on. PAGA panels carry no clinical or demographic colourings and no text banner; the description stays in the help popover.

### PAGA display

`paga_result()` takes no arguments. It returns `trajectory_registered(layout = TRUE)` with `base_fa_1` / `base_fa_2` holding the fitted positions and `fa_1` / `fa_2` replaced by the display positions from `paga_display_positions()`. That function pins no row because there is no root. The display graph is a 15-nearest-neighbour Euclidean graph, Leiden at resolution 1, PAGA and a PAGA-initialised ForceAtlas2 layout, fitted by the producer on one thread. Its `leiden` column belongs to the display graph, not the composition Leiden cluster of the Spatial UMAP cards. The two panels share one coordinate table and have independent colour selectors (`paga_layout`, `paga_layout_right`, `paired_plotly_guides()`); both choices appear in the CSV header. The graph draws the two half-scores in two dimensions; it does not order objects and is not evidence for the score.

### Unreachable engine code

These remain in the tree as the live engine without a registered shortcut; nothing reachable from `app.R` or a module may call them.

| File | Unreachable | Still used |
|---|---|---|
| `python/paga_pseudotime.py` | all of it, including `trajectory_inputs()` | nothing |
| `R/paga_layout.R` | `compute_scanpy_pseudotime()`, `compute_paga_layout()` and the reticulate bridge | `trajectory_registered()`, `paga_display_positions()`, `paga_result()` |
| `R/barlow_pseudotime.R` | `compute_barlow_pseudotime()`, the destiny fit and its root helpers | `barlow_features()`, the served feature table and ratio helpers |

`TRAJ_MIN_CELLS` in `R/00_globals.R` is a default argument of those unreachable functions and of `traj_ratio_zero_fraction()`, which has no caller; it is not a minimum of the tab. Legacy `dpt_pseudotime*` H5AD columns are audit artifacts and are not selectable in the reviewer UI.

## Plot tab conventions

- The size measure is object area: `pi * (islet_diam_um / 2)^2` from `object_area_um2()` in `R/plot_types.R`, equal to `core_region_um2`. The x axis, the whole-µm² `area_range` slider, `PLOT_AREA_BIN_DEFAULT` (1000 µm²), the bins and the CSV column all use it.
- Saved plot type ids remain `diameter` and `density` for saved inputs and the browser check; their labels read "Against area" and "Density against area". The intra metric offers percentage of intra cells and cells per mm² of intra area, not cells per object.
- Microenvironment area choices are served only for intra + peri (`MICROENVIRONMENT_SERVED_REGIONS` in `R/microenvironment.R`). The y-axis label has the form `<class> area (% of region area), <region>` and is built in `R/00_globals.R`.
- A positive UMAP continuous measure whose 99th percentile exceeds ten times its median uses a log10 colour scale with ticks in its own units (`umap_colour_is_skewed()`, `umap_log_ticks()`). Fractions keep the fixed linear 0–1 scale. The same skew guard is applied to the Trajectory screen UMAP when no palette or limits are supplied.
- `plot_nonzero_fraction()` and `PLOT_MIN_NONZERO_FRACTION` (0.01) decide which composition columns are available. Values off the displayed axis are clipped at the 99th percentile and marked "N off scale" rather than silently dropped.
- The Plot card's figures use direct `plotly` figures for the large scatters; `plot_pseudo_log_breaks()` builds pseudo-log breaks. `plot_df()` and `dist_data()` are independent so the two cards do not share a reactive dependency.
- Outlier controls are hidden but keep `remove_outliers_global` and `outlier_z_global` at their defaults; re-enable the controls by restoring the inputs in `R/mod_plot_ui.R`.
- Composition-card caches and palette initialisation are easy to trip: `proportion_selected` and `shown_cells` are the CSV columns describing what was shown. `R/donor_composition.R` computes each subject's phenotype proportions among the cells of its selected objects, by region.
- The composition-by-region data are computed on the fly in `raw_df_base()` for intra, peri and intra+peri. There is no hormone-positivity group; the Combined group is the intersection of the component stems.
- `validated_metric()` forces the label "Percentage" for hormone positivity. Inputs are encoded as `className|region`; distance KDEs read Parquet/DuckDB in production and CSV in development through `R/spatial_helpers.R`.

## Drill-down and segmentation helpers

- `data/generation/extract_per_islet_cells.py` reads the single-cell H5AD and writes `data/cells/{imageid}_Islet_{N}.csv` for each object of the extracted cohort. Each file has 37 columns: `X_centroid`, `Y_centroid`, `phenotype`, `cell_region` (core/peri), `Cell Area`, `Nucleus Area` and 31 protein markers. File names match `combined_islet_id` in `islet_spatial_lookup.csv`.
- The panel layout is a left control column (layer toggles, colour-by, phenotype palette, show peri-islet cells), a centre segmentation map (GeoJSON boundaries plus optional single cells) and a right composition bar chart and count table when single cells are enabled. `selected_islet()` carries `case_id`, `islet_key`, `centroid_x/y`, `donor_status`, `donor_age` and `donor_gender`; the title renders subject metadata from `prepared()$comp`.
- Cell centroids are in micrometres and GeoJSON polygons are in pixels. The conversion is `x_px = X_centroid / PIXEL_SIZE_UM`, matching `render_islet_segmentation_plot()`.
- `drilldown_available()` checks for CSVs in `data/cells/`. `load_islet_cells(imageid, islet_key)` caches loaders in a `new.env()`. `render_islet_drilldown_plot()` draws cells over `build_segmentation_base_plot()`, using `fill` with shape 21 for phenotype or marker colour, `alpha` 0.9/0.4 for core/peri and `colour` only for structure boundaries. `render_drilldown_summary()` is the horizontal phenotype-composition bar chart.
- `build_segmentation_base_plot(info)` in `R/segmentation_helpers.R` returns the GeoJSON polygon layers and `coord_sf` without crosshairs or title; both `render_islet_segmentation_plot()` and `render_islet_drilldown_plot()` reuse it. The structure legend combines visible polygons into one `sf` with a `structure_type` column and `scale_colour_manual(name = "Structures", key_glyph = "path")`; display names are Islet, Peri Boundary, Nerve, Capillary and Lymphatic.
- `select_islet_from_key(case_id, islet_key, prepared, selected_islet, notify = TRUE)` in `R/segmentation_helpers.R` is the shared tail of both drill-down paths: guards for the `sf` and lookup, centroid lookup with a zero-padded case-id fallback, subject-metadata join and `selected_islet(...)`. The Spatial and Trajectory modules call it. Click-to-select uses `trajectory_link_plot()` in `www/trajectory-links.js`, which commits on native pointer events so macOS plotly click suppression does not swallow the gesture.

## Viewer iframe persistence

The Viewer embeds a local Avivator build in an `<iframe>` (`R/mod_viewer_server.R`, `R/mod_viewer_ui.R`, `R/viewer_helpers.R`). A single `renderUI` previously emitted the dropdown and iframe together, so any invalidation recreated the WebGL canvas and flickered under Firefox's macOS compositor.

The current split uses `output$image_selector` for the dropdown and `output$viewer_frame` for the iframe. `viewer_frame` depends on `has_image_stable()` and `current_tab()`, and reads the URL with `isolate(viewer_info()$iframe_src)`, so an image URL change does not re-render it. An observer sends `session$sendCustomMessage("islet_update_viewer_src", list(id = ..., src = ...))`; the handler in `R/mod_viewer_ui.R` updates `iframe.src` only when it differs from `data-relsrc`. The same DOM node is preserved across image switches.

`has_image_stable()` is a `reactiveVal` mirrored by `observe({ has_image_stable(isTRUE(has_image_now())) })`. A plain `reactive()` would invalidate dependents whenever its inputs change, even if the boolean value is unchanged, and would recreate the iframe. `probe_viewer_asset()` is a blocking diagnostic call and is gated by `VIEWER_DEBUG_ENABLED`; `session$clientData` URL reads are isolated because the origin is fixed per session.

## Theme, fonts and downloads

- Dark is the default theme, with a light-theme switch remembered in localStorage (`islet-theme`). An inline script in `app.R` sets `<html data-theme>` before first paint. `www/islet-theme.css` defines CSS variables and dark overrides for Bootstrap 3, selectize, sliders, modals and tables; `www/islet-theme.js` switches theme and writes the hidden `app_theme` input.
- Inline styles use the CSS variables, never literal colours. `theme_islet()`, `plotly_islet_config()` and `islet_ink()` read `islet_theme_mode()`, which reads `input$app_theme` from the ROOT session; `getDefaultReactiveDomain()$input` inside a module is namespaced and does not see it. `renderPlot()` uses `bg = "transparent"` so fixed-aspect plots do not get a white surround. The header logo switches between `logo-header-light.png` and `logo-header-dark.png`, generated from `www/logo.png` by `data/generation/app_assets/make_logo_variants.py`; `www/sticky-layout.js` sets `--islet-tabs-h` while the tab list sits in the header.
- Plot typography comes from `ISLET_FONT_SIZES`, `theme_islet()` and `plotly_islet_fonts()` in `R/00_globals.R`. For plotly text use `hoverlabel.font`, `uniformtext` and `automargin`; `plotly_title_with_sub()` preserves a subtitle and `plotly_islet_strip_fonts()` restores faceted strip annotations that `ggplotly()` drops. Annotation sizes are in mm, not points (`ISLET_ANNOTATE_SIZE`). Panel headings use `h5` with at least 15px; legend items are at least 14–15px.
- `islet_ggsave()` keeps ggplot downloads on a white background, and the plotly camera button is replaced by `isletDownloadLightPng` in `www/islet-theme.js`, which redraws off screen in light colours with the same 2800×1800 file name and size. Large scatters over 50K points use `ggplot2::renderPlot()` rather than `plotlyOutput()`, with small size and low alpha.
- Every CSV export consumes its plot's own reactive (for example `infiltration_data()`, `distance_data()`, `dist_data()` or `traj_multi_heatmap_matrix()`) so the file matches what was displayed. `write_islet_csv()` and `islet_csv_header()` add a provenance header naming every row-affecting filter and selection; `get_selection_description()` must stay complete. Exports rename `gender` to `sex`, keep `is_outlier` and `outlier_score`, and do not mix manual font literals into the header.

## Phenotype-rule plumbing

`data/metadata/phenotype_rules.csv` is the tracked source rule input. When a release contains `phenotype_rules.csv`, `R/00_globals.R` parses that release copy once into `PHENOTYPE_RULES_CSV`. `PHENOTYPE_RESIDUALS` composes parent groups (`ECAD+`, APCs, Structural, Unknown) from those rules, `PHENOTYPE_ALIASES` and `PHENOTYPE_ALIASES_REV` reconcile the `PHENOTYPE_COLORS` names with CSV names, and `phenotype_display_label()` gives one canonical label for modals and card titles.

The helper API is `get_phenotype_rule()`, `format_phenotype_rule()`, `extract_phenotype_from_column()`, `phenotype_hint_ui()`, `phenotype_rules_button()` and `phenotype_rules_modal_ui()`. Help lives in `?` popovers, one per card, through `card_title_help()`, `control_panel()` / `CONTROL_PANEL_CSS` and `www/card-help.js`. `root_phenotype_labels()` is for palette selection and is distinct from the display-label map.

## Retained modules that are not reviewer-facing

### Inflammation tab

The Inflammation tab is hidden in production (`SHOW_INFLAMMATION_TAB`). Its current code defines three cards: an edgeR comparison with a fixed seven-phenotype FDR family (`INFLAM_FDR_FAMILY`), an infiltration score defined as `1` inside an islet and `1/d` outside, and an attribution check against the nearest islet. The score used for tests has an islet/peri denominator; the earlier whole-slide denominator undercounted peri cells and is not the default (`isletperi`). `power_ceiling()` reports the resolution available to the fixed family. Pairwise comparisons are deliberately uncorrected within the pre-specified family, so the FDR applies across the seven phenotypes rather than the subset on screen. CSV exports go through `write_islet_csv()` with the same provenance-header convention as the visible tabs.

### AI assistant

The AI assistant is disabled in reviewer production and receives no credentials. The retained helpers in `R/ai_helpers.R` and `R/mod_ai_assistant_server.R` target the UF Navigator endpoint `https://api.ai.it.ufl.edu/v1/chat/completions`, with `gpt-oss-20b` and `gpt-oss-120b` as the requested models. Reasoning-model replies carry `reasoning_content` before `content`; streaming shows "Thinking…" first. `select_openai_models()` falls back from streaming to non-streaming and then to alternate model names on 400/401/404; UF uses 401 for access denied. Credential discovery checks `.Renviron` for `KEY` and `BASE`, `OPENAI_TOKEN_BUDGET` caps a session, and `DEBUG_CREDENTIALS` is development-only.

## Cross-cutting implementation rules

- Cards with `selectInput` menus need `overflow: visible;`, or dropdowns are clipped behind the card.
- Tissue scatters use `coord_fixed() + scale_y_reverse()` to match microscopy convention. Islet-level Leiden assignments map to single cells through `islet_name`; tissue cells and objects outside the embedding use `cluster = "tissue"` in gray.
- The composition embedding on a uniform v6+ root is the endocrine composition of objects with at least ten intra cells (`data/generation/uniform/composition_embedding.py`), stored in H5AD `uns`; from v7 its UMAP uses `min_dist = 3`, `spread = 3` on one thread. The Harmony protein embedding stays in `X_umap_protein` / `protein_leiden_<r>` but is not shown.
- UMAPs are drawn by `islet_umap_plotly()` in `R/00_globals.R` as one marker trace in the fixed `islet_umap_order()`, with an empty trace per group for legend clicks. Drawing one trace per group let later groups paint over earlier ones. The white-background plotly export swaps the outline in `www/islet-theme.js`.
- Subject palettes are synchronised by three non-namespaced selectors in `app.R` through `donor_palette_name()` and `active_donor_colors()`. The default is Bright; the Trajectory legend uses `donor_colors_reactive()`, not hardcoded hex. The Spatial background-cell checkbox applies phenotype colours at alpha 0.25 when phenotype mode is active.
- `ad$uns[[key]]` costs about 221 ms through reticulate. Cache `uns <- ad$uns` as an R list before indexing. `annotations.tsv` is lazy-loaded through the `.seg_lazy` environment in `R/segmentation_helpers.R`.
- Synthesized `islet_union` rows in `prep_data()` must compute `area_um2`, `region_um2` and `area_density = area_um2 / region_um2`; setting them to `NA` drops the Core+Peri microenvironment metric for most subjects.
- A server-side `updateSelectInput()` targeting an input inside a `renderUI` block must share that block's reactive dependency or run after the client mounts it; a naked observer can race the mount and leave the dropdown empty. The `reactiveVal` dedup rule in the Viewer section applies to any `renderUI` boolean that guards a canvas.
- `app.R` sets `shinyOptions(cache = cachem::cache_mem(max_size = 256 * 1024^2))`. The Plot cards, composition card and Spatial tissue-scatter PNG use `bindCache()` keyed on every input and row their builders read, the palette and `islet_theme_mode()`. Any new input read by one of those figures must be added to its key, or one reviewer can see another's stale figure.
