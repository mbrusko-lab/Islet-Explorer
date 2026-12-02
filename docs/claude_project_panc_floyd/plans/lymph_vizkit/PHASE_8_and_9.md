# Lymph Vizkit Strategy B plan — PHASE_8_and_9 (2026-03-06)

> **Archived from the Panc_Floyd claude.ai project on 2026-11-24.** Content below is reproduced as generated at the time; it is a historical record, not a description of the current app. Current state: repo `README.md`, `CLAUDE.md`, `docs/workflow_user_guide.md`. Index and corrections: [`../../README.md`](../../README.md), [`../../01_facts_and_corrections.md`](../../01_facts_and_corrections.md).

**Provenance.** Chat [57c1e9c9](https://claude.ai/chat/57c1e9c9-0377-48b7-88d6-19c6b13c062a), turn 25 — Claude Code instruction set requested by Justin ("master plan + individual phase files"). **Status 2026-11-24: not started** — no `study_config.yaml`, `configs/` or `feature/lymph-vizkit` work exists in the repo. File paths, function names and line counts describe the March 2026 codebase; `00_globals.R` alone has since grown to ~143 KB and new modules exist (`mod_inflammation_*`, `01_runtime_data_backend.R`, `donor_composition.R`). Re-audit every grep target before executing. Palette in examples is the superseded #2ca02c/#ffcc00/#9467bd; use `DONOR_COLORS` from `00_globals.R`.

---

# Phase 8: Pipeline Scripts Parameterization

## Objective
Make the Python data processing pipeline accept a study config, so it can produce the correct H5AD for any tissue type.

## Steps

### 8.1: Create `pipeline/config.py` — shared config reader

```python
"""Shared config reader for pipeline scripts."""
import yaml
from pathlib import Path

def load_config(path=None):
    if path is None:
        path = Path("configs/islet_explorer.yaml")
    with open(path) as f:
        return yaml.safe_load(f)
```

All pipeline scripts accept `--config path/to/config.yaml` as a CLI argument.

### 8.2: Parameterize `fixed_islet_aggregation.py`

- `region` parameter: from `config["structure"]["regions"]` — which region IDs to aggregate (currently "islet_only" meaning core)
- `min_cells` threshold: add to config under `data.min_cells` (default 20)
- Structure key derivation: use `config["structure"]["key_regex"]`
- Output variable naming: use `config["structure"]["name"]` prefix

### 8.3: Parameterize `compute_neighborhood_metrics.py`

- Expansion distance: from `config["neighborhood"]["expansion_um"]`
- Immune phenotype list: from `config["neighborhood"]["immune_phenotypes"]`
- Phenotype column: from `config["composition"]["phenotype_column"]`
- Output column prefixes (`peri_prop_`, `enrich_z_`, etc.): keep generic — they describe the metric type, not the tissue type

### 8.4: Parameterize `extract_per_islet_cells.py` → `extract_per_structure_cells.py`

- Rename script (keep old name as symlink)
- Structure key column from config
- Region column identification from config regex
- Output directory from `config["data"]["cells_dir"]`

### 8.5: Parameterize `extract_per_donor_tissue.py`

- Output directory from `config["data"]["donors_dir"]`
- Column selection from config (currently hardcoded 5 columns)

### 8.6: Parameterize `build_h5ad_for_app.py`

- Output path from `config["data"]["h5ad_path"]`
- Groovy export paths: add `data.groovy_dir` to config
- Neighborhood metrics path: derive from config
- Leiden column regex: keep `^leiden_` (generic)

### 8.7: Parameterize `build_master_excel.py`

- Sheet names from `config["data"]["excel_sheets"]`
- Column name mappings from config

### 8.8: Create example configs

Create `configs/example_glomerulus.yaml` and `configs/example_tumor_nest.yaml` as documentation-only examples showing how the config would look for different tissue types. These do not need working data — they demonstrate the schema.

```yaml
# configs/example_glomerulus.yaml
app:
  name: "Glomerulus Explorer"
  framework: "Lymph Vizkit"
  description: "Renal glomerulus CODEX analysis"

structure:
  name: "glomerulus"
  display_name: "Glomerulus"
  plural: "glomeruli"
  key_column: "glomerulus_key"
  key_regex: "_(tuft|capsule|periglomerular)$"
  regions:
    - id: "tuft"
      token: "glomerulus_tuft"
      display_name: "Capillary Tuft"
    - id: "capsule"
      token: "glomerulus_capsule"
      display_name: "Bowman's Capsule"
    - id: "periglomerular"
      token: "glomerulus_periglomerular"
      display_name: "Periglomerular Zone"
  size:
    column: "glomerulus_diam_um"
    display_name: "Glomerular Diameter"
    unit: "µm"
    formula: "circular"
    area_column: "tuft_region_um2"

groups:
  column: "Disease Stage"
  display_name: "Disease Stage"
  levels: ["Healthy", "Early DKD", "Advanced DKD"]
  colors: ["#2ca02c", "#ffcc00", "#d62728"]
  reference_group: "Healthy"
# ... etc
```

## Validation
1. `python scripts/build_h5ad_for_app.py --config configs/islet_explorer.yaml` produces identical H5AD to current version
2. `python scripts/compute_neighborhood_metrics.py --config configs/islet_explorer.yaml` produces identical CSV
3. Example config files parse without error: `python -c "import yaml; yaml.safe_load(open('configs/example_glomerulus.yaml'))"`

## Commit: `refactor(pipeline): parameterize Python scripts with config-driven paths and names (Phase 8)`

---

# Phase 9: Testing + Documentation

## Objective
End-to-end validation, rename branding, update all documentation.

## Steps

### 9.1: End-to-end regression test

Create `tests/test_regression.R`:
```r
# Load config
source("R/config_loader.R")
cfg <- load_study_config("configs/islet_explorer.yaml")

# Load data
source("R/data_loading.R")
master <- load_master_auto()
prepared <- prep_data(master)

# Verify structure
stopifnot(nrow(prepared$comp) > 1000)
stopifnot(all(c("ND", "Aab+", "T1D") %in% prepared$comp[[cfg$col$group]]))
stopifnot(cfg$col$size %in% names(prepared$targets_all))

# Verify statistics
source("R/utils_stats.R")
test_df <- prepared$comp[!is.na(prepared$comp$Ins_any_frac), ]
stats <- summary_stats(test_df, "Ins_any_frac", cfg$col$group)
stopifnot(nrow(stats) == 3)

cat("All regression tests passed.\n")
```

### 9.2: Rename user-facing branding

In `app.R` and module UIs:
- The app title is already config-driven from Phase 4
- HTML page title (`tags$title`): set to `LVK$app$name`
- CSS class names: keep as-is (`.header-gradient` etc. are presentational, not domain-specific)
- Static assets in `www/`: if there are islet-specific logos or images, note them for future replacement but don't block on this

### 9.3: Update README.md

- Opening paragraph describes Lymph Vizkit as the framework, Islet Explorer as the first application
- Add "Configuration" section explaining the YAML schema
- Add "Adapting for Other Tissues" section with pointers to example configs
- Keep all existing installation and usage instructions (they still apply to the islet instance)

### 9.4: Update CLAUDE.md

- Add section on config-driven architecture
- Document the `LVK` global object and `LVK$col` lookup table
- Add guidance: "When adding new features, reference column names through `LVK$col` or `GROUP_COLUMN` / `SIZE_COLUMN` constants — never use literal column name strings"

### 9.5: Update user_guide.md

- Note that the app is an instance of the Lymph Vizkit framework
- All feature descriptions remain accurate (they describe what the app does, not how it's coded)

### 9.6: Create CHANGELOG.md

```markdown
# Changelog

## [2.0.0] - YYYY-MM-DD
### Changed
- Refactored to Lymph Vizkit config-driven architecture
- All domain-specific references externalized to study_config.yaml
- Pipeline scripts accept --config argument
- UI labels, statistical models, and default parameters driven by config

### Added
- configs/islet_explorer.yaml — islet study configuration
- configs/example_glomerulus.yaml — kidney glomerulus example
- configs/example_tumor_nest.yaml — tumor nest example
- R/config_loader.R — YAML config reader with validation
- tests/test_regression.R — end-to-end regression test

### Backward Compatibility
- Default islet config produces identical behavior to v1.x
- All function aliases preserved (add_islet_key → add_structure_key, etc.)
```

## Validation
1. `Rscript tests/test_regression.R` passes
2. App starts with islet config and all 6 tabs render correctly
3. README accurately describes the framework
4. `git diff main --stat` shows the scope of changes

## Commit: `docs(v2): update all documentation for Lymph Vizkit framework (Phase 9)`

## Final merge
```bash
git checkout main
git merge feature/lymph-vizkit
git tag v2.0.0
```
