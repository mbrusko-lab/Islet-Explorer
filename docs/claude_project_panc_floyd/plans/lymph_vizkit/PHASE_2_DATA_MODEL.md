# Lymph Vizkit Strategy B plan — PHASE_2_DATA_MODEL (2026-03-06)

> **Archived from the Panc_Floyd claude.ai project on 2026-11-24.** Content below is reproduced as generated at the time; it is a historical record, not a description of the current app. Current state: repo `README.md`, `CLAUDE.md`, `docs/workflow_user_guide.md`. Index and corrections: [`../../README.md`](../../README.md), [`../../01_facts_and_corrections.md`](../../01_facts_and_corrections.md).

**Provenance.** Chat [57c1e9c9](https://claude.ai/chat/57c1e9c9-0377-48b7-88d6-19c6b13c062a), turn 25 — Claude Code instruction set requested by Justin ("master plan + individual phase files"). **Status 2026-11-24: not started** — no `study_config.yaml`, `configs/` or `feature/lymph-vizkit` work exists in the repo. File paths, function names and line counts describe the March 2026 codebase; `00_globals.R` alone has since grown to ~143 KB and new modules exist (`mod_inflammation_*`, `01_runtime_data_backend.R`, `donor_composition.R`). Re-audit every grep target before executing. Palette in examples is the superseded #2ca02c/#ffcc00/#9467bd; use `DONOR_COLORS` from `00_globals.R`.

---

# Phase 2: Data Model Abstraction

## Objective
Replace all hardcoded islet keying, region parsing, and diameter computation with config-driven logic. After this phase, `utils_safe_join.R` and the core data model work for any structure type defined in the config.

## Step 2.1: Refactor `utils_safe_join.R`

### `add_islet_key()` → `add_structure_key()`

Replace the function. The old version uses hardcoded regex `_(core|band|union)$`. The new version reads the regex from config.

```r
add_structure_key <- function(df, region_col = "region", config = LVK) {
  key_col <- config$col$structure_key
  regex <- config$structure$key_regex
  if (region_col %in% names(df)) {
    df[[key_col]] <- sub(regex, "", df[[region_col]])
  }
  df
}

# Backward-compatible alias
add_islet_key <- add_structure_key
```

### `compute_diameter_um()` → `compute_structure_size()`

```r
compute_structure_size <- function(df, config = LVK) {
  size_col <- config$col$size
  formula_type <- config$structure$size$formula %||% "raw"

  if (formula_type == "raw") {
    # Size column already exists in data; nothing to compute
    return(df)
  }

  area_col <- config$structure$size$area_column
  if (!area_col %in% names(df)) {
    warning("[LVK] Area column '", area_col, "' not found; cannot compute size")
    return(df)
  }

  df[[size_col]] <- config$compute_size(df[[area_col]])
  df
}

# Backward-compatible alias
compute_diameter_um <- compute_structure_size
```

### Normalize region tokens

```r
normalize_region <- function(region_string, config = LVK) {
  # Match against config region tokens
  tokens <- config$region_tokens
  for (id in names(tokens)) {
    if (grepl(id, region_string, ignore.case = TRUE)) {
      return(tokens[[id]])
    }
  }
  return(region_string)  # pass through if no match
}
```

## Step 2.2: Refactor region synthesis in `data_loading.R`

Find all instances where `"islet_core"`, `"islet_band"`, `"islet_union"` appear as literal strings and replace with `REGION_TOKENS[["core"]]`, `REGION_TOKENS[["band"]]`, `REGION_TOKENS[["union"]]`.

The synthesis rules (union = core + band, band backfill = union − core) should be gated on config:

```r
if (isTRUE(LVK$structure$synthesis$union_from_core_band)) {
  # Synthesize union from core + band
}
if (isTRUE(LVK$structure$synthesis$band_backfill_from_union_core)) {
  # Backfill band from union - core
}
```

## Step 2.3: Replace all literal column name references

Search the entire `R/` directory for these literal strings and replace:

| Literal | Replacement |
|---------|-------------|
| `"Donor Status"` | `GROUP_COLUMN` or `LVK$col$group` |
| `"islet_diam_um"` | `SIZE_COLUMN` or `LVK$col$size` |
| `"islet_key"` | `STRUCTURE_KEY` or `LVK$col$structure_key` |
| `"Case ID"` | `"Case ID"` (keep — this is a specimen ID, generic enough) |
| `"ND"`, `"Aab+"`, `"T1D"` as group level values | `GROUP_LEVELS[1]`, `GROUP_LEVELS[2]`, `GROUP_LEVELS[3]` or iterate over `GROUP_LEVELS` |

**Exception**: String literals inside comments, documentation, and system prompts do not need replacement.

**Method**: Use `grep -rn` to find all occurrences, then replace one file at a time with verification.

```bash
cd app/shiny_app
grep -rn '"Donor Status"' R/ --include="*.R"
grep -rn '"islet_diam_um"' R/ --include="*.R"
grep -rn '"islet_key"' R/ --include="*.R"
grep -rn '"islet_core"\|"islet_band"\|"islet_union"' R/ --include="*.R"
```

## Step 2.4: Refactor factor ordering

Find all instances of:
```r
factor(..., levels = c("ND", "Aab+", "T1D"))
```

Replace with:
```r
factor(..., levels = GROUP_LEVELS)
```

## Validation Criteria

1. `add_structure_key(test_df)` correctly strips region suffixes using the config regex
2. `compute_structure_size(test_df)` produces identical diameters to the old `compute_diameter_um()`
3. `grep -rn '"islet_core"' R/ --include="*.R"` returns zero matches outside of comments and config_loader.R
4. `grep -rn '"Donor Status"' R/ --include="*.R"` returns zero matches outside of comments
5. App starts and renders all tabs correctly
6. Summary statistics table shows identical values to pre-refactor

## Commit Message

```
refactor(data-model): abstract keying, region parsing, and size computation (Phase 2)

- Replace add_islet_key() with config-driven add_structure_key()
- Replace compute_diameter_um() with compute_structure_size()
- Replace all literal column names with config-derived constants
- Gate region synthesis on config flags
- Backward-compatible aliases preserved
```
