# Lymph Vizkit Strategy B plan — PHASE_1_CONFIG (2026-03-06)

> **Archived from the Panc_Floyd claude.ai project on 2026-11-24.** Content below is reproduced as generated at the time; it is a historical record, not a description of the current app. Current state: repo `README.md`, `CLAUDE.md`, `docs/workflow_user_guide.md`. Index and corrections: [`../../README.md`](../../README.md), [`../../01_facts_and_corrections.md`](../../01_facts_and_corrections.md).

**Provenance.** Chat [57c1e9c9](https://claude.ai/chat/57c1e9c9-0377-48b7-88d6-19c6b13c062a), turn 25 — Claude Code instruction set requested by Justin ("master plan + individual phase files"). **Status 2026-11-24: not started** — no `study_config.yaml`, `configs/` or `feature/lymph-vizkit` work exists in the repo. File paths, function names and line counts describe the March 2026 codebase; `00_globals.R` alone has since grown to ~143 KB and new modules exist (`mod_inflammation_*`, `01_runtime_data_backend.R`, `donor_composition.R`). Re-audit every grep target before executing. Palette in examples is the superseded #2ca02c/#ffcc00/#9467bd; use `DONOR_COLORS` from `00_globals.R`.

---

# Phase 1: Config Schema + Loader

## Objective
Create the YAML configuration schema and an R loader function that makes all config values available to the app at startup. The islet-specific config is the default — the app must still work identically after this phase.

## Step 1.1: Create the islet config file

Create `configs/islet_explorer.yaml`:

```yaml
app:
  name: "Islet Explorer"
  framework: "Lymph Vizkit"
  version: "1.0.0"
  description: "Pancreatic islet CODEX multiplexed imaging analysis"

structure:
  name: "islet"
  display_name: "Islet"
  plural: "islets"
  key_column: "islet_key"
  key_regex: "_(core|band|union)$"   # regex to strip from region to get structure key
  regions:
    - id: "core"
      token: "islet_core"
      display_name: "Islet Core"
      description: "Endocrine parenchyma interior"
    - id: "band"
      token: "islet_band"
      display_name: "Islet Band"
      description: "20 µm peri-islet expansion zone"
    - id: "union"
      token: "islet_union"
      display_name: "Islet Union"
      description: "Core + band combined"
  size:
    column: "islet_diam_um"
    display_name: "Islet Diameter"
    unit: "µm"
    formula: "circular"            # "circular" uses 2*sqrt(area/pi); "sqrt_area" uses sqrt(area); "raw" uses column directly
    area_column: "core_region_um2"  # only used when formula != "raw"
  synthesis:
    union_from_core_band: true
    band_backfill_from_union_core: true

groups:
  column: "Donor Status"
  display_name: "Disease Stage"
  levels: ["ND", "Aab+", "T1D"]
  colors: ["#2ca02c", "#ffcc00", "#9467bd"]
  reference_group: "ND"            # baseline for AUC % change, etc.

subgroup_filters:
  - name: "Autoantibodies"
    display_name: "Autoantibody Filters"
    applies_to: "Aab+"
    columns:
      - { id: "AAb_GADA", label: "GADA" }
      - { id: "AAb_IA2A", label: "IA-2A" }
      - { id: "AAb_ZnT8A", label: "ZnT8A" }
      - { id: "AAb_mIAA", label: "mIAA" }

demographics:
  age:
    column: "Age"
    display_name: "Donor Age"
    unit: "years"
  sex:
    column: "Gender"
    display_name: "Sex"

data:
  h5ad_path: "data/islet_explorer.h5ad"
  excel_path: "data/master_results.xlsx"
  excel_sheets:
    markers: "Islet_Markers"
    targets: "Islet_Targets"
    composition: "Islet_Composition"
    extra: "LGALS3"
  cells_dir: "data/cells"
  donors_dir: "data/donors"
  geojson_dir: "data/json"
  spatial_lookup: "data/islet_spatial_lookup.csv"

composition:
  primary:
    - { column: "Ins_any_frac", label: "Insulin+" }
    - { column: "Glu_any_frac", label: "Glucagon+" }
    - { column: "Stt_any_frac", label: "Somatostatin+" }
  phenotype_column: "phenotype"
  # phenotype_colors: auto-derived from data if not specified

neighborhood:
  expansion_um: 20
  immune_phenotypes: ["CD8a Tcell", "CD4 Tcell", "T cell", "Macrophage", "B cell", "Immune"]

trajectory:
  root_marker: "INS"
  root_group: "ND"
  root_direction: "high"           # select root from group where root_marker is "high" or "low"
  default_heatmap_markers: ["INS", "GCG", "SST", "CD3e", "CD8a", "CD68", "CD45", "HLADR"]
  validation:
    expected_correlation_marker: "INS"
    expected_correlation_sign: "negative"
    expected_group_ordering: ["ND", "Aab+", "T1D"]

viewer:
  default_channels:
    - { marker: "INS", color: "red" }
    - { marker: "GCG", color: "blue" }
    - { marker: "SST", color: "yellow" }
    - { marker: "DAPI", color: "gray" }

ai_assistant:
  system_prompt: |
    You are an expert in pancreatic islet biology and spatial omics analysis.
    You help researchers interpret data from multiplex imaging of human pancreatic tissue.
    You understand islet cell types (alpha, beta, delta), disease progression
    (ND → Aab+ → T1D), spatial relationships within islets, and statistical
    analysis of cell populations and marker expression.
  models:
    fast: { id: "gpt-oss-20b", label: "Navigator Fast (20B)" }
    large: { id: "gpt-oss-120b", label: "Navigator Large (120B)" }

statistics:
  global_model: "value ~ {group} + {size}"     # template; {group} and {size} are replaced
  default_alpha: 0.05
  default_bin_width: 25
  outlier_sd_threshold: 3
```

## Step 1.2: Create the config loader

Create `app/shiny_app/R/config_loader.R`:

```r
# config_loader.R — Load and validate study configuration
# This file is sourced by 00_globals.R before anything else.

library(yaml)

load_study_config <- function(path = NULL) {
  # Try paths in order: explicit arg, env var, default location
  if (is.null(path)) {
    path <- Sys.getenv("LVK_CONFIG", unset = "")
    if (path == "") {
      path <- "study_config.yaml"
    }
  }

  if (!file.exists(path)) {
    # Fall back to configs/islet_explorer.yaml
    fallback <- file.path("configs", "islet_explorer.yaml")
    if (file.exists(fallback)) {
      message("[LVK] Config not found at '", path, "'; using fallback: ", fallback)
      path <- fallback
    } else {
      stop("[LVK] No config file found at '", path, "' or '", fallback, "'")
    }
  }

  message("[LVK] Loading config: ", path)
  cfg <- yaml::read_yaml(path)

  # Validate required sections
  required <- c("app", "structure", "groups", "data")
  missing <- setdiff(required, names(cfg))
  if (length(missing) > 0) {
    stop("[LVK] Config missing required sections: ", paste(missing, collapse = ", "))
  }

  # Build semantic column lookup
  cfg$col <- list(
    group       = cfg$groups$column,
    size        = cfg$structure$size$column,
    structure_key = cfg$structure$key_column
  )
  if (!is.null(cfg$demographics$age)) {
    cfg$col$age <- cfg$demographics$age$column
  }
  if (!is.null(cfg$demographics$sex)) {
    cfg$col$sex <- cfg$demographics$sex$column
  }

  # Build region token lookup
  cfg$region_tokens <- setNames(
    sapply(cfg$structure$regions, `[[`, "token"),
    sapply(cfg$structure$regions, `[[`, "id")
  )

  # Build group colors as named vector
  cfg$group_colors <- setNames(cfg$groups$colors, cfg$groups$levels)

  # Build size formula function
  cfg$compute_size <- switch(
    cfg$structure$size$formula %||% "raw",
    "circular" = function(area) 2 * sqrt(area / pi),
    "sqrt_area" = function(area) sqrt(area),
    "raw" = function(x) x,
    stop("[LVK] Unknown size formula: ", cfg$structure$size$formula)
  )

  # Build global model formula template
  if (!is.null(cfg$statistics$global_model)) {
    cfg$statistics$model_formula <- gsub(
      "\\{size\\}", cfg$col$size,
      gsub("\\{group\\}", cfg$col$group, cfg$statistics$global_model)
    )
  }

  class(cfg) <- c("lvk_config", class(cfg))
  cfg
}
```

## Step 1.3: Wire config into 00_globals.R

Modify `app/shiny_app/R/00_globals.R`:

1. At the top, after package loads, add:
```r
source("R/config_loader.R")
LVK <- load_study_config()
```

2. Replace existing hardcoded constants with config-derived values:
```r
# BEFORE:
# DONOR_COLORS <- c(ND = "#1f77b4", `Aab+` = "#ff7f0e", T1D = "#d62728")

# AFTER:
DONOR_COLORS <- LVK$group_colors
GROUP_LEVELS <- LVK$groups$levels
GROUP_COLUMN <- LVK$col$group
SIZE_COLUMN  <- LVK$col$size
STRUCTURE_KEY <- LVK$col$structure_key
REGION_TOKENS <- LVK$region_tokens
```

3. Keep the old h5ad_path / master_path assignments but source them from config:
```r
h5ad_path   <- LVK$data$h5ad_path
master_path <- LVK$data$excel_path
```

## Step 1.4: Symlink the active config

```bash
cd app/shiny_app
cp ../../configs/islet_explorer.yaml study_config.yaml
```

## Step 1.5: Install yaml dependency

Add `yaml` to the dependency list in `scripts/install_shiny_deps.R` if not already present.

## Validation Criteria

1. `LVK <- load_study_config("configs/islet_explorer.yaml")` returns without error
2. `LVK$col$group` == `"Donor Status"`
3. `LVK$col$size` == `"islet_diam_um"`
4. `LVK$group_colors` is a named character vector with names ND, Aab+, T1D
5. `LVK$region_tokens` == `c(core = "islet_core", band = "islet_band", union = "islet_union")`
6. `LVK$compute_size(10000)` ≈ 112.8 (= 2*sqrt(10000/pi))
7. App starts and all tabs render correctly with the islet config
8. No hardcoded `"Donor Status"`, `"ND"`, `"Aab+"`, or `"T1D"` remain in `00_globals.R`

## Commit Message

```
feat(config): add YAML study config schema and loader (Phase 1)

- Create configs/islet_explorer.yaml with full schema for islet study
- Add R/config_loader.R with load_study_config() and validation
- Wire LVK config object into 00_globals.R replacing hardcoded constants
- All existing functionality preserved via default islet config
```
