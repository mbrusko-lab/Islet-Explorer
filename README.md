# Islet Explorer

Interactive R Shiny application for exploring pancreatic islet CODEX multiplexed imaging data from nPOD subjects. Compares ND, autoantibody-positive and T1D subject groups using cross-sectional measurements; autoantibody positivity is not treated as a clinical disease stage.

Current release and state: [CLAUDE.md § Current state](CLAUDE.md#current-state).

## Current state — 2026-12-09

Production is live as **`split-v33-prod-bd4db94dec53-9b9d8ebd`** at
[Islet Explorer](https://islet-explorer.rc.ufl.edu/islet-explorer/) (UFRC proxy, whole-site
Basic Auth), live since 2026-12-09 23:24 UTC. App `9b9d8eb`; data
`v33-data-20261209-bd4db94dec53` (v33 generation9, schema 5); runtime
`split-runtime-20261207-v1`. The rollback release is
`split-v33-prod-bd4db94dec53-f144c8f4`. The dev instance is stopped and masked.
See the [activation receipt](docs/evidence/production_activated_20261209_9b9d8ebd.json)
and the release procedure in [deploy/README.md](deploy/README.md)
(§ "Independent app, runtime, and data releases").

The served data hold 20 subjects. The scientific tables contain 8,556 objects
(1,209 Islets, 2,688 Clusters, 4,659 Singles) and 3,525,894 cell outlines;
8,277 objects are served (1,137 Islets, 2,577 Clusters, 4,563 Singles), and the
other 279 are edge-cut objects. There are 3,713 eligible Islet/Cluster pairs and
3,150,934 physically eligible tissue cells. See the
[v33 endocrine object call](docs/v33_endocrine_object_call_20261207.md) and the
[generation pipeline](scripts/uniform/v33/generation/README.md). The
[app user guide](docs/user_guide.md) describes the tabs. A designated clean
off-campus acceptance run, reviewer credential delivery, and the VM reboot
persistence test have not been recorded since early November.

<div align="center">

[![GitHub](https://img.shields.io/badge/GitHub-Repository-blue.svg)](https://github.com/smith6jt-cop/Islet-Explorer)
[![R Shiny](https://img.shields.io/badge/R-Shiny-blue.svg)](https://shiny.rstudio.com/)

</div>

## Earlier cohort candidates

The offline 21-subject candidate and the frozen 15-subject publication-review
baseline are superseded. Their records are in
[docs/history/CLAUDE_history.md](docs/history/CLAUDE_history.md) and the
[owner directive](docs/owner_directive_20261015.md).

## Overview

Islet Explorer is a non-mutating R Shiny research application for exploring
pancreatic-islet measurements from **20 nPOD subjects** across three subject
groups. It combines marker and cell-population plots, composition-based trajectory
analysis, spatial analysis, single-cell segmentation drill-down, and browser-streamed
OME-TIFF imagery. Reviewers can download generated CSV and PNG files, but cannot upload
data or alter the versioned scientific release.

The publication-review configuration is intentionally narrower than the development
tree: it exposes Plot, Trajectory, Spatial, and Viewer; AI, Statistics, and Inflammation
are disabled. Production loads a manifest-validated release, keeps small summaries in
process-wide memory, queries immutable Parquet with embedded DuckDB, and retains images
and direct-lookup drill-down files in file formats suited to their access patterns.

### Key Capabilities

- **4 reviewer-facing tabs**: Plot, Trajectory, Spatial, and Viewer
- **Single-cell drill-down**: Click any islet to view segmentation boundaries and cell composition
- **Trajectory**: the registered ND-referenced, subject-balanced pseudotime of the 1,876 of 3,713 eligible objects from 19 subjects, with a PAGA/ForceAtlas2 display of its two half-scores; nothing is fitted in the app
- **Spatial neighborhood analysis**: Phenotype composition and enrichment, distance-to-islet profile
- **Leiden clustering**: Islet-level UMAPs and Leiden clusters of the eligible objects
- **Configurable palettes**: Bright (default), Paul Tol, Okabe-Ito, Diverging — synced across all tabs
- **Demographic filters**: Age, sex, autoantibody status
- **Versioned releases**: a software-only runtime image, a read-only app bundle and a checksummed data release bound by a descriptor

### Disease Groups

| Group | Color (default) | Description |
|-------|-----------------|-------------|
| **ND** | Blue (#3366CC) | Non-diabetic control subjects |
| **Aab+** | Orange (#FF6600) | Autoantibody-positive subjects |
| **T1D** | Green (#109618) | Type 1 diabetic subjects |

## Quick Start

> **Hosted production is live** at the URL above. The older
> `islet-explorer-local.service` and the temporary local review preview are stopped.
> Local development needs `ISLET_RUNTIME_MODE=production`, `ISLET_DATA_SCHEMA=5` and `ISLET_DATA_ROOT` pointing at a sealed release root, and
> users see code only through a new split release; use the deployment runbook for
> release operations.

```bash
# Install R dependencies, including the local diffusion-pseudotime fallback
INSTALL_BIOC=1 Rscript scripts/install_shiny_deps.R

# Run the application against a sealed release root
cd app/shiny_app
ISLET_RUNTIME_MODE=production ISLET_DATA_SCHEMA=5 ISLET_DATA_ROOT=<sealed release root> Rscript -e 'shiny::runApp(".", port = 7777)'
```

The development loaders for the H5AD and Excel inputs remain in the code, but their input files are not in this checkout. The release
procedure is in [deploy/README.md](deploy/README.md) (§ "Independent app, runtime,
and data releases"); [the UFRC handoff](PUBAPPS_UFRC_HANDOFF.md) has a historical body; current status is at its top.

## Installation

### Prerequisites

**R Shiny App (R >= 4.2.0):**

| Package | Purpose |
|---------|---------|
| `shiny`, `shinyjs` | App framework |
| `readxl` | Excel fallback data loading |
| `dplyr`, `tidyr`, `stringr` | Data wrangling |
| `ggplot2`, `plotly` | Visualization |
| `broom`, `jsonlite`, `digest` | Stats, JSON, and release-integrity hashes |
| `scales` | Axis formatting |
| `sf` | GeoJSON/GeoPackage segmentation access |
| `DBI`, `duckdb` | Embedded read-only Parquet queries and release loading |
| `anndata`, `reticulate` | Read the release's trajectory H5AD (production and development); the app fits nothing |
| `destiny` | Required by `barlow_features()` to read the composition feature table; its diffusion fit is no longer reachable |
| `httr2` | Dormant AI module only; not used in reviewer production |
| `vitessceR` | Embedded OME-TIFF viewer (optional) |

**Python packages** (the retired trajectory engine and the data producer only; the app fits nothing):
- `anndata`, `scanpy`, `igraph`, `leidenalg`, `fa2-modified`, and their pinned dependencies

The broader offline analysis pipeline also uses `scvi-tools`, scikit-learn,
`scib-metrics`, and SciPy.

### Install

```bash
# Base R dependencies for a minimal/non-trajectory developer setup
Rscript scripts/install_shiny_deps.R

# Complete local app environment, including the destiny trajectory fallback
INSTALL_BIOC=1 Rscript scripts/install_shiny_deps.R

# Optional vitessceR package; the bundled Avivator viewer does not require it
INSTALL_VITESSCER=1 Rscript scripts/install_shiny_deps.R

# Optional: Avivator image viewer static bundle
./scripts/install_avivator.sh
```

## Application Tabs

### Plot Tab

Primary exploration interface. Controls are Data and View panels in a five-column grid; there is no sidebar.

- **Data layers**: Cell Populations (default) and Microenvironment (intra + peri only)
- **Plot types**: eight, including "Against area"; objects are measured by area (µm²)
- **Cell populations**: measured in the intra region, the peri band, and combined intra + peri. Intra metrics are % of intra cells and cells per mm²; peri and intra + peri also offer cells per object. QuPath threshold-based INS/GCG/SST counts are retained in source data for provenance but are not offered as comparable population measures.
- All 20 subjects were retyped uniformly (v33). See the [v33 endocrine object call](docs/v33_endocrine_object_call_20261207.md).
- **Filters**: Subject status, autoantibodies (GADA, IA2A, ZnT8A, IAA; IAA includes mIAA), age range, sex, object area (µm²)
- **Click interaction**: Click any point to open islet segmentation + single-cell drill-down

### Trajectory Tab

The reviewer view shows one registered pseudotime (2026-12-04): the ND-referenced balanced
score of `scripts/uniform/balanced_pseudotime.py`. Each object with a typed intra β cell is
compared with size-matched objects of the seven ND subjects on nine cell fractions in two
equal halves (endocrine composition, intra; immune cells, intra + peri (0–20 µm)), and each
of the 19 subjects is 1/19 of the axis. 1,876 of the 3,713 eligible objects are on the axis.
The app reads the registered values and display graph from the
release and fits nothing. The score is a cross-sectional ordering; chronology is unknown.
See section 13 of `app/shiny_app/docs/trajectory.md`.

- **Pseudotime scatter**: The cell-type ratio (default) or marker expression against the subject-balanced percentile or the score. A line under the plot states that marker means and cell-type ratios are not tested.
- **PAGA layout**: Interactive force-directed embedding colored by Pseudotime, Score, the two half-scores, Subject Status, Leiden Cluster, Subject, or Selected Feature
- **Cell-count-aware display**: Point size can reflect islet cell count or diameter
- **Trend and heatmap views**: Overall/by-status trends and binned multi-feature heatmap
- **Click to drill-down**: Opens the selected islet's segmentation and cell view

### Statistics Tab (disabled in reviewer production)

Five-section narrative layout:

1. **Configure Analysis** — Test type, alpha, outlier handling, bin width, diameter range
2. **Primary Results** — Hypothesis table + forest plot (Cohen's d with CI)
3. **Size-Dependent Patterns** — BH-corrected stratified test heatmap + Kendall τ trend analysis
4. **Confounders & Deeper Analysis** — Demographics + AUC analysis
5. **Methods Reference** — Dynamic statistical methods description

### Spatial Tab

Data and View controls, then the Tissue Scatter Plot and Leiden clusters cards:

- **Tissue scatter** (ggplot2): Foreground/background layering, brush-to-zoom, phenotype filtering
- **Leiden clusters**: Two Islet-Level UMAPs, colored by Disease group, Subject ID, Final Leiden cluster, Intra area, or the α/β/δ/CHGA⁺ fractions
- **Neighborhood Analysis**: two cards, "Phenotype composition & enrichment" and "Distance-to-islet profile"

### Viewer Tab

Embedded OME-TIFF viewer using Avivator/Viv for multiplex image visualization with configurable channel mappings.

### AI Assistant (disabled in reviewer production)

The source tree retains a UF Navigator chat module for development, but the reviewer
container neither mounts an API key nor initializes the module. Enabling it would change
the approved data-flow and requires a new security/privacy review.

### Inflammation Tab (disabled in reviewer production)

The source tree also retains the cohort-level inflammation module. It is not mounted in
the reviewer UI or server wiring.

### Single-Cell Drill-Down

Available from both Plot and Trajectory tabs when clicking an islet:

- **Segmentation view**: GeoJSON boundary polygons from QuPath
- **Single-cell overlay**: per-object CSV files under the release's `cells/` (coordinates, phenotype, 31 markers)
- **Composition summary**: Horizontal bar chart + cell count table (core/peri breakdown)
- **Color by**: Reviewer-facing phenotype or any available protein marker

## Data

### Development sources

The earlier H5AD, Excel, per-islet CSV and GeoJSON development sources are not in
this checkout and are not read by the served app. The trajectory reads the registered
`workbook_*` tables from the release (`trajectory_registered()` in `paga_layout.R`).
Served cell labels come from the v33 vocabulary (`app/shiny_app/config/v33_cell_labels.json`,
`public_cell_labels.R`); `data/phenotype_rules.csv` is only the UI reference.
Current data and receipts: [v33 endocrine object call](docs/v33_endocrine_object_call_20261207.md).

### Publication runtime release

`scripts/build_release_data.R` creates a new, immutable release directory and never
overwrites an existing one. It contains:

- `manifest.json`: schema, Git state, sizes, row counts, and SHA-256 checksums.
- `summary/*.parquet`: prepared Plot/Trajectory summaries loaded once per R worker.
- `spatial/cell_distance.parquet`, `spatial/signed_distance_kde.parquet`, and partitioned
  subject-tissue Parquet queried by embedded DuckDB.
- `geometry/*.gpkg`: indexed per-subject segmentation geometry for bounded reads.
- `cells/`: direct-lookup per-islet CSVs, retained because point lookup is faster than
  consolidating this workload into DuckDB.
- `images/`: native OME-TIFFs and sidecars for HTTP byte-range delivery.
- `workbook_*`: the registered trajectory and analysis tables, plus phenotype, metadata, and lookup artifacts.

Production is fail-closed: `ISLET_RUNTIME_MODE=production` requires a complete release
whose schema and checksums validate. There is no H5AD/Excel or CSV fallback in reviewer
production.

### Supporting Data Files

The earlier `data/` tree (H5AD, per-islet CSVs, GeoJSON) is not in this checkout; see
[docs/history/CLAUDE_history.md](docs/history/CLAUDE_history.md).

### Data Conventions

**Islet keying**: All joins use (`Case ID`, `Donor Status`, `islet_key`). `islet_key` is derived from region names (e.g., `Islet_200` from `Islet_200_core`).

**Region types**: `islet_core`, `islet_band`, `islet_union` — no other spellings.

**Islet diameter**: `islet_diam_um = 2 * sqrt(core_region_um2 / pi)`

**Region synthesis**: If union rows are missing — Targets: synthesize `count` only. Markers: synthesize `n_cells` and `pos_count` as sums, compute `pos_frac`.

**Factor ordering**: ND < Aab+ < T1D (always).

## Data Pipeline

Served data come from the v33 generation, then are sealed as a split data release:

```
scripts/uniform/v33/generation/run_generation.sh
  → scripts/uniform/v33/generation/pseudotime/run_pseudotime.sh
  → scripts/build_release_data.R --schema 5
  → deploy/release-artifacts.py seal-data, then register-data
```

See the [generation README](scripts/uniform/v33/generation/README.md) and
[deploy/README.md](deploy/README.md). After the scientific sources are frozen and
validated, verify the release root:

```bash
Rscript scripts/verify_release_data.R \
  --root /path/to/release-root \
  --mode full
```

## Project Structure

```
Islet-Explorer/
├── app/shiny_app/                 # Modular R Shiny application
│   ├── app.R                      # Entrypoint: UI layout, CSS, server wiring
│   ├── R/
│   │   ├── 00_globals.R           # Package loads, constants, palettes, paths
│   │   ├── 01_runtime_data_backend.R # Manifest validation + embedded DuckDB
│   │   ├── data_loading.R         # load_master_auto(), prep_data(), H5AD loading
│   │   ├── utils_stats.R          # summary_stats(), cohens_d(), pairwise_wilcox()
│   │   ├── utils_safe_join.R      # safe_left_join(), add_islet_key()
│   │   ├── segmentation_helpers.R # GeoJSON cache, segmentation plot builders
│   │   ├── drilldown_helpers.R    # Single-cell overlay, phenotype colors
│   │   ├── spatial_helpers.R      # Per-subject tissue Parquet/DuckDB loader
│   │   ├── viewer_helpers.R       # Avivator URL builders, channel config
│   │   ├── ai_helpers.R           # OpenAI/UF Navigator API, streaming
│   │   ├── balanced_trajectory.R, paga_layout.R, workbook_analysis.R  # Registered trajectory and workbook tables
│   │   ├── plot_types.R, plot_figures.R, microenvironment.R           # Plot tab types, figures, microenvironment
│   │   ├── object_class_rule.R, public_cell_labels.R                  # Object class rule, v33 public labels
│   │   ├── mod_plot_*.R           # Plot tab module (UI + server)
│   │   ├── mod_trajectory_*.R     # Trajectory tab module
│   │   ├── mod_statistics_*.R     # Statistics tab module (hidden)
│   │   ├── mod_inflammation_*.R   # Inflammation tab module (hidden)
│   │   ├── mod_spatial_*.R        # Spatial tab module
│   │   ├── mod_viewer_*.R         # Viewer tab module
│   │   └── mod_ai_assistant_*.R   # AI chat panel module
│   └── www/                       # Static assets (logo, avivator/)
├── data/                          # Reference files; served data come from a release root (see Data section)
├── scripts/                       # Pipeline and utility scripts
│   ├── build_release_data.R        # Build a new immutable runtime-data root
│   └── verify_release_data.R       # Full/core release integrity verifier
├── deploy/                        # Container, Quadlet, release and rollback tooling
├── islet_analysis/                # Python analysis notebooks and modules
├── notebooks/                     # Validation notebooks (scVI QC, trajectory)
├── docs/
│   ├── user_guide.md              # End-user documentation
│   └── competitive_landscape.md
└── CLAUDE.md                      # Developer reference (architecture, conventions)
```

## Development

### Running Locally

```bash
# From command line
cd app/shiny_app
ISLET_RUNTIME_MODE=production ISLET_DATA_SCHEMA=5 ISLET_DATA_ROOT=<sealed release root> Rscript -e 'shiny::runApp(".", port = 7777)'

# Or use the VS Code task: "Run Shiny app (dev, port 7777)"
```

### Deployment

The reviewer deployment is an immutable, rootless Podman service managed by a
user-mode Quadlet unit. Shiny listens on container port 3838; Podman publishes it
to the PubApps VM private address `10.13.41.21:3838` for UFRC's reverse proxy.
UFRC supplies TLS, whole-site Basic Auth, and the public reverse proxy. A release is split into a
software-only runtime image, a versioned read-only app bundle and a data release bound by a
descriptor, with release id `split-v33-prod-<data>-<app>`. The manifest-backed data root and its `images/` subtree are mounted read-only;
only bounded temp and log directories are writable.

Do not deploy by running `git pull` in an active release. Build and scan a clean tagged
image, build and fully verify a new data release, activate the release with
`activate-release.sh --expected-descriptor`, and retain the previous release for rollback. The exact commands and external UFRC steps are
in [deploy/README.md](deploy/README.md) and
[PUBAPPS_UFRC_HANDOFF.md](PUBAPPS_UFRC_HANDOFF.md).

### Testing & Diagnostics

```bash
Rscript scripts/test_shiny_prep.R            # Test data loading
Rscript scripts/diagnose_islets.R            # Islet data quality
Rscript scripts/diagnose_marker_regions.R    # Marker region checks
Rscript scripts/na_audit.R                   # Missing value audit
Rscript app/shiny_app/tests/parse_check.R     # Parse every application R file
Rscript scripts/verify_release_data.R --root /path/to/release --mode full
./scripts/clear_shiny_cache.sh               # Clear Shiny cache
```

### Environment Variables

| Variable | Purpose |
|----------|---------|
| `ISLET_RUNTIME_MODE` | `development` or fail-closed `production` |
| `ISLET_DATA_ROOT` | Manifest-backed release root; production default mount is `/srv/islet-explorer/data` |
| `ISLET_DATA_SCHEMA` | Expected release schema version (production currently uses `5` for the 20-subject bundle) |
| `ISLET_VERIFY_RELEASE_HASHES` | `none`, `core`, or `full`; production defaults to `core` at startup |
| `ISLET_DUCKDB_THREADS` | Embedded DuckDB threads (production default `2`) |
| `ISLET_DUCKDB_MEMORY_LIMIT` | DuckDB memory cap (production default `1GB`) |
| `ISLET_DUCKDB_TEMP_DIR` | Writable bounded DuckDB spill directory |
| `LOCAL_IMAGE_ROOT` | OME-TIFF directory; production points to the release's `images/` subtree |
| `RETICULATE_PYTHON` | Python binary for reticulate/anndata |
| `ISLET_ENABLE_AI` | Dormant AI module; must be `FALSE` in reviewer production |
| `SHOW_STATISTICS_TAB` | Dormant Statistics tab; must be `0` in reviewer production |
| `SHOW_INFLAMMATION_TAB` | Dormant Inflammation tab; must be `0` in reviewer production |
| `DEBUG_CREDENTIALS` | Development only: set to `1` for fixed-code credential setup diagnostics |
| `VIEWER_DEBUG` | Development only: set to `1` for Viewer diagnostics; production rejects it |

`KEY`, `OPENAI_API_KEY`, and external AI endpoint variables are forbidden in the
reviewer container. Its entrypoint fails if an AI credential is supplied.

### Working with Images

```bash
./scripts/convert_to_ometiff.sh input.tiff output.ome.tiff
./scripts/convert_to_omezarr.sh input.tiff output.zarr
python scripts/annotate_ome_tiff_channels.py input.ome.tiff channel_names.txt
python scripts/auto_color_ome_tiff_channels.py input.ome.tiff
```

## Contributing

### Conventions

- **Data keys**: Preserve (`Case ID`, `Donor Status`, `islet_key`) three-key system
- **Region labels**: Only `islet_core`, `islet_band`, `islet_union`
- **Factor ordering**: ND < Aab+ < T1D
- **Statistical models**: Global `value ~ donor_status + islet_diam_um`; pairwise on residuals; BH correction
- **Large scatter plots (>50K points)**: Use `ggplot2::renderPlot()` not plotly
- **Coordinate convention**: `coord_fixed() + scale_y_reverse()` for tissue scatter (microscopy convention)

### Architecture Notes

- Plot controls are Data and View panels in a five-column grid (`mod_plot_ui.R`); there is no sidebar
- Root-level outputs (`islet_segmentation_view`, `islet_drilldown_view`, etc.) are defined in `app.R` and shared by Plot + Trajectory modules with active-tab guards to prevent duplicate DOM IDs
- Subject-status palette is synced across 3 non-namespaced `selectInput`s via `observeEvent` + `updateSelectInput`

See [CLAUDE.md](CLAUDE.md) for full architectural documentation.

## Troubleshooting

**"Package not found" errors:**
```bash
Rscript scripts/install_shiny_deps.R
```

**Development: the app cannot find its data:**
- Set `ISLET_RUNTIME_MODE=production`, `ISLET_DATA_SCHEMA=5` and `ISLET_DATA_ROOT` to a sealed release root (see [Data Pipeline](#data-pipeline)); without the first two the app takes the development loader

**Production: "release manifest is missing/incomplete" or checksum mismatch:**
- Do not enable the development fallback.
- Rebuild with `scripts/build_release_data.R`, run the full verifier, and activate the
  resulting versioned directory. A checksum mismatch means that release must not be used.

**Trajectory/PAGA unavailable:**
- The tab needs the registered `workbook_*` files in the data root, along with the required manifest artifacts.

**Image viewer not loading:**
```bash
./scripts/install_avivator.sh
./scripts/verify_static_images.sh
```

**App performance issues:**
```bash
./scripts/clear_shiny_cache.sh
```

## License

This project is licensed under the [MIT License](LICENSE). Copyright (c) 2026 smith6jt-cop.

## Citation

If you use Islet Explorer in your research, please cite this repository:

```
Islet Explorer: Interactive Shiny application for exploring human pancreatic islet
CODEX multiplexed imaging data
https://github.com/smith6jt-cop/Islet-Explorer
```

## Acknowledgments

- Developed for analysis of human pancreatic islet CODEX multiplexed imaging data from nPOD subjects
- Built with R Shiny, ggplot2, plotly, and sf
- Avivator/Viv viewer for OME-TIFF visualization
- The dormant AI module supports UF Navigator in development; reviewer production makes no AI/API call
- Statistical analysis with R stats and broom

---

**Version**: 3.0 (publication-review deployment architecture)

**Last Updated**: December 2026
