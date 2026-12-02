# Lymph Vizkit Strategy B plan — PHASE_3_to_7 (2026-03-06)

> **Archived from the Panc_Floyd claude.ai project on 2026-11-24.** Content below is reproduced as generated at the time; it is a historical record, not a description of the current app. Current state: repo `README.md`, `CLAUDE.md`, `docs/workflow_user_guide.md`. Index and corrections: [`../../README.md`](../../README.md), [`../../01_facts_and_corrections.md`](../../01_facts_and_corrections.md).

**Provenance.** Chat [57c1e9c9](https://claude.ai/chat/57c1e9c9-0377-48b7-88d6-19c6b13c062a), turn 25 — Claude Code instruction set requested by Justin ("master plan + individual phase files"). **Status 2026-11-24: not started** — no `study_config.yaml`, `configs/` or `feature/lymph-vizkit` work exists in the repo. File paths, function names and line counts describe the March 2026 codebase; `00_globals.R` alone has since grown to ~143 KB and new modules exist (`mod_inflammation_*`, `01_runtime_data_backend.R`, `donor_composition.R`). Re-audit every grep target before executing. Palette in examples is the superseded #2ca02c/#ffcc00/#9467bd; use `DONOR_COLORS` from `00_globals.R`.

**Statistics warning (Phase 5).** The formula templating below generalises the superseded `value ~ Donor Status + islet_diam_um` model. The app's primary test is `lmer(value ~ donor_status + (1 | case_id_f))` plus `size_companion_models()`; template those instead (see [`../../02_statistics_and_methods.md`](../../02_statistics_and_methods.md)).

---

# Phase 3: Data Loading Generalization

## Objective
Make `data_loading.R` read sheet names, column names, and data paths from config instead of hardcoded values.

## Steps

### 3.1: Refactor `load_master()` (Excel path)
- Sheet names from `LVK$data$excel_sheets$markers`, `$targets`, `$composition`, `$extra`
- Replace hardcoded `"Islet_Markers"` etc. with config values
- Column name references (`"Ins_any"`, `"Glu_any"`, `"Stt_any"`) replaced with `LVK$composition$primary` entries

### 3.2: Refactor `load_master_h5ad()` (H5AD path)
- H5AD path from `LVK$data$h5ad_path`
- Phenotype column name from `LVK$composition$phenotype_column`
- Neighborhood metric regex patterns stay generic (they already use `^peri_prop_`, `^enrich_z_` prefixes)

### 3.3: Refactor `prep_data()`
- Replace `"Donor Status"` factor creation with `factor(df[[GROUP_COLUMN]], levels = GROUP_LEVELS)`
- Replace diameter computation call with `compute_structure_size(df)`
- Composition fraction computation: iterate over `LVK$composition$primary` rather than hardcoding `Ins_any`, `Glu_any`, `Stt_any`
- Autoantibody column references from `LVK$subgroup_filters[[1]]$columns` (iterate, don't assume 5 AAb columns)

### 3.4: Refactor `bin_islet_sizes()` → `bin_structure_sizes()`
- Rename function; keep alias
- X-axis label from `LVK$structure$size$display_name` + `LVK$structure$size$unit`

## Validation
1. `load_master_auto()` returns identical list structure with islet config
2. `prep_data()` output has identical columns and row count
3. App renders all tabs; summary stats match pre-refactor values

## Commit: `refactor(data-loading): config-driven sheet names, column names, and composition (Phase 3)`

---

# Phase 4: UI Generalization

## Objective
Make all user-facing labels, filter groups, and sidebar elements config-driven.

## Steps

### 4.1: Sidebar labels in `mod_plot_ui.R`
- Replace "Islet Diameter (µm)" with `paste0(LVK$structure$size$display_name, " (", LVK$structure$size$unit, ")")`
- Replace "Donor Status" checkbox group label with `LVK$groups$display_name`
- Replace individual checkbox labels ("ND", "Aab+", "T1D") with `LVK$groups$levels`
- Autoantibody filter section: generate dynamically from `LVK$subgroup_filters` — if the section is NULL/empty, hide the panel entirely

### 4.2: Composition mode option groups in `mod_plot_server.R`
- "Hormone Fractions" group: built from `LVK$composition$primary` (label + column pairs)
- "Cell Type Proportions", "Peri-Islet Proportions", "Immune Metrics" groups: these are data-driven from H5AD `.obs` columns matching `^prop_`, `^peri_prop_`, and specific immune metric names. Keep the pattern-matching logic but make the group labels configurable or auto-generated.

### 4.3: App title and header in `app.R`
- Replace "Islet Explorer" with `LVK$app$name`
- Replace version string with `LVK$app$version`
- Replace subtitle text with `LVK$app$description`

### 4.4: Color palettes
- All references to `DONOR_COLORS` already point to `LVK$group_colors` from Phase 1
- Verify no orphan color references in plotting code
- `PHENOTYPE_COLORS` in `drilldown_helpers.R`: if `LVK$composition$phenotype_colors` exists, use it; otherwise keep the existing hardcoded palette as the default

### 4.5: Demographics filters
- Age slider: label from `LVK$demographics$age$display_name`, unit from `$unit`
- Gender checkboxes: label from `LVK$demographics$sex$display_name`
- If `LVK$demographics` is NULL, these UI elements are not rendered (already conditional on H5AD, but add config gate too)

### 4.6: Tab labels
- Keep tab names generic (Plot, Trajectory, Viewer, Statistics, Spatial) — these describe function, not domain

## Validation
1. App title shows "Islet Explorer" (from config, not hardcoded)
2. Sidebar shows correct group labels and filter names
3. Composition mode option groups are populated correctly
4. Changing config `app.name` to "Glomerulus Explorer" and restarting shows the new title
5. Removing `subgroup_filters` from config hides the autoantibody panel

## Commit: `refactor(ui): config-driven labels, filters, and color palettes (Phase 4)`

---

# Phase 5: Statistics Generalization

## Objective
Make the statistical model formula, variable names, and interpretive text config-driven.

## Steps

### 5.1: Model formula in `mod_statistics_server.R`
- Replace hardcoded `value ~ Donor_Status + islet_diam_um` with `LVK$statistics$model_formula`
- Actually: the formula is built dynamically. Replace the group and size variable names:
  ```r
  # BEFORE:
  formula_str <- paste0(value_col, " ~ `Donor Status` + islet_diam_um")
  # AFTER:
  formula_str <- paste0(value_col, " ~ `", GROUP_COLUMN, "` + ", SIZE_COLUMN)
  ```

### 5.2: Per-bin analysis in `utils_stats.R`
- `per_bin_anova()`: replace any hardcoded group column references
- `per_bin_kendall()`: same
- `pairwise_wilcox()`: same
- These functions already take `group_col` and `value_col` as arguments — verify they don't have internal hardcoding

### 5.3: Overview banner text
- Replace "N islets" with `paste("N", LVK$structure$plural)`
- Replace "Islet Diameter" axis label in heatmap with config-derived label

### 5.4: Methods & Interpretation card (card 7)
- Dynamic text references "donor status" — replace with `LVK$groups$display_name`
- References "islet diameter" — replace with `LVK$structure$size$display_name`

### 5.5: Default alpha, bin width, outlier threshold
- Read from `LVK$statistics$default_alpha`, `$default_bin_width`, `$outlier_sd_threshold`

## Validation
1. Statistics tab renders correctly with islet config
2. Global model formula in the Methods card shows the correct variable names
3. Changing config group column to `"Condition"` and size column to `"glom_diam_um"` produces a formula `value ~ Condition + glom_diam_um` in the Methods card (doesn't need to run — just verify the string)

## Commit: `refactor(statistics): config-driven model formula and labels (Phase 5)`

---

# Phase 6: Trajectory + Spatial Generalization

## Objective
Make trajectory root selection, default heatmap markers, Leiden display, and spatial phenotype rendering config-driven.

## Steps

### 6.1: Trajectory module (`mod_trajectory_server.R`)
- Default heatmap markers: `LVK$trajectory$default_heatmap_markers` instead of hardcoded list
- Root marker and group for pseudotime: displayed in UI or used for validation only (trajectory is pre-computed)
- Z-score clamping bounds: keep hardcoded at ±2.5 (universal)

### 6.2: Spatial module (`mod_spatial_server.R`)
- Phenotype colors: if `LVK$composition$phenotype_colors` exists, use it as `PHENOTYPE_COLORS`; otherwise derive from data (assign colors to unique levels of the phenotype column)
- Enrichment card documentation banners: replace "peri-islet" with `paste0("peri-", LVK$structure$name)`; replace "20 µm expansion zone" with `paste0(LVK$neighborhood$expansion_um, " µm expansion zone")`
- Leiden resolution options: keep [0.3, 0.5, 0.8, 1.0] as these are standard resolution values
- Donor 6533 special case: generalize — instead of checking for a specific donor ID, check if `n_core_peri_cells == 0` for any donor and show the "tissue background only" message

### 6.3: Spatial helpers (`spatial_helpers.R`)
- `load_donor_tissue()`: file path pattern from `LVK$data$donors_dir`
- Column names (`X_centroid`, `Y_centroid`, `phenotype`, `cell_region`, `islet_name`): the first four are generic spatial columns; `islet_name` → `structure_name` but keep the column name matching from the CSV as-is (it's data, not code)

### 6.4: Segmentation helpers (`segmentation_helpers.R`)
- GeoJSON directory from `LVK$data$geojson_dir`
- Spatial lookup from `LVK$data$spatial_lookup`
- `PIXEL_SIZE_UM` constant: should be in config if it varies by study; currently hardcoded. Add to config under `data.pixel_size_um` with default.

### 6.5: Drilldown helpers (`drilldown_helpers.R`)
- `PHENOTYPE_COLORS`: make overridable from config (see 6.2)
- Cells directory from `LVK$data$cells_dir`
- File naming pattern: currently `{imageid}_Islet_{N}.csv`. Add `data.cell_file_pattern` to config with default `"{imageid}_Islet_{N}.csv"` — or just read whatever CSVs exist in the directory

## Validation
1. Trajectory tab renders UMAP and heatmaps correctly
2. Spatial tab renders tissue scatter, Leiden panel, enrichment, and heatmap
3. Drill-down panel loads single-cell data and renders correctly
4. Changing `trajectory.default_heatmap_markers` in config changes the default heatmap
5. Changing `neighborhood.expansion_um` to 30 updates the documentation banner text

## Commit: `refactor(trajectory+spatial): config-driven markers, phenotypes, and paths (Phase 6)`

---

# Phase 7: AI Assistant + Viewer Generalization

## Objective
Make AI system prompts and default viewer channels config-driven.

## Steps

### 7.1: AI Assistant (`mod_ai_assistant_server.R`, `ai_helpers.R`)
- System prompt from `LVK$ai_assistant$system_prompt`
- Model options from `LVK$ai_assistant$models`
- If `LVK$ai_assistant` is NULL, hide the AI panel entirely (some deployments may not have API access)

### 7.2: Viewer (`mod_viewer_server.R`, `viewer_helpers.R`)
- Default channel highlights from `LVK$viewer$default_channels`
- `build_channel_config_b64()`: iterate over config channels instead of hardcoding INS/GCG/SST/DAPI
- Image directory from `LVK$data` (already uses `LOCAL_IMAGE_ROOT` env var — keep that, but add config as fallback)

### 7.3: Context injection for AI
- The `_get_plot_context()` function that injects current state into the AI prompt: replace domain-specific language with config-derived terms
- Instead of "You are looking at islet data", generate "You are looking at {structure.display_name} data from a {app.description} study"

## Validation
1. AI assistant panel renders and responds (if API credentials configured)
2. Viewer tab loads OME-TIFF with correct default channel colors
3. Changing `viewer.default_channels` in config changes the channel highlights
4. Setting `ai_assistant: null` in config hides the AI panel

## Commit: `refactor(ai+viewer): config-driven prompts and channel defaults (Phase 7)`
