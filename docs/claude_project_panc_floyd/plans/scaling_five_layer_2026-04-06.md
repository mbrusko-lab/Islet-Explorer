# Five-layer scaling plan for PhenoCycler / Xenium-sized data (condensed, 2026-04-06)

> **Archived from the Panc_Floyd claude.ai project on 2026-11-24.** Condensed from the Claude Code instruction document produced in chat [f71be0c9](https://claude.ai/chat/f71be0c9-8e2b-48f5-8ff8-1c14278e85b3) (turn 7), which was itself based on the toolkit survey in [`../research/2026-04_scaling_shiny_toolkit_survey.md`](../research/2026-04_scaling_shiny_toolkit_survey.md). It targeted the April 2026 workstation app (5,214 islets, nginx, `www/local_images`). Re-audit every path before use; status notes are as of 2026-11-24.

## Diagnosis that motivated the plan

Shiny fails at scale for four separable reasons: each session's R process holds its own copy of the data; long computations block that session's single-threaded event loop; Plotly scatter plots degrade beyond roughly 100–500 K points; and multi-GB images on one machine's disk become an I/O bottleneck. Rough thresholds given: ~100 K cells fully viable (Islet Explorer then), 1–5 M cells viable with pre-aggregation, 10–50 M cells needs architectural change, Xenium transcript-level data not viable in-session. The guiding rule: keep Shiny as the UI, query instead of load, serve images as static chunks, and pre-compute anything slower than about 2 s.

## The five layers

| Layer | Replace | With | Effort (Apr 2026 est.) | Status 2026-11-24 |
|---|---|---|---|---|
| Data | in-memory H5AD data frames | DuckDB over Parquet (`dbplyr`, optional `duckplyr`, DuckDB spatial for bounding-box/radius queries) | 15–20 h | **Done differently:** one embedded DuckDB per R worker over immutable Parquet release artifacts (`R/01_runtime_data_backend.R`, release schemas 1 and 5) |
| Images | nginx-served OME-TIFF | OME-Zarr (`bioformats2raw`) on MinIO/S3 with CORS | 10–15 h + infra | **Not adopted**; OME-TIFF + offsets via PubApps Apache aliases |
| Rendering | Plotly scatter (Spatial, UMAP) | `rdeck` (deck.gl htmlwidget with Shiny bindings, `rdeck_proxy`, `get_clicked_object`); Vitessce as a fuller alternative | 20–30 h + 5–8 h | Not present |
| Async | blocking synchronous R | `mirai` daemons + `shiny::ExtendedTask` (+ `bind_task_button`); `crew`/`crew.cluster` for SLURM later | 10–15 h | Not present |
| Overview plots | Plotly | `scattermore::geom_scattermore` server-side rasterisation | small | Not present |

Phases 1 (data) and 2 (images) were independent; rendering depended on the data layer; async was independent but benefits from smaller queried data.

## Key patterns from the instructions

ETL target layout (Python `anndata` + `pyarrow`, column names preserved exactly):

```
data/parquet/
├── islets.parquet          # .obs + obsm coordinates (X_scVI_mean, X_umap)
├── uns_markers.parquet     # was Islet_Markers
├── uns_targets.parquet     # was Islet_Targets
├── uns_composition.parquet # was Islet_Composition
└── tissue/case_id=<id>/part-0.parquet   # per-donor cells, partitioned
```

Shared read-only connection and lazy tables; materialise only filtered subsets before statistics or plotting:

```r
con <- dbConnect(duckdb(), read_only = TRUE)
dbExecute(con, sprintf("CREATE VIEW islets AS SELECT * FROM parquet_scan('%s')", islets_parquet))
dbExecute(con, sprintf("CREATE VIEW tissue AS SELECT * FROM parquet_scan('%s/**/*.parquet')", tissue_dir))
load_master_duckdb <- function(con) tbl(con, "islets")          # lazy
filtered <- master %>% filter(donor_status %in% input$groups) %>% collect()  # before tests
```

Browser access to Zarr on object storage requires CORS (GET/HEAD, expose `Content-Range`, `Content-Length`, `ETag`). Avivator takes the store URL as `?source=<url-encoded .zarr URL>`; `vizarr` is a lighter Viv-based alternative.

Async statistics, with the filtered data collected before it is sent to the worker:

```r
daemons(n = 4L, dispatcher = TRUE); onStop(function() daemons(0))
stats_task <- ExtendedTask$new(function(data, feature) mirai({ ... }, data = data, feature = feature)) |>
  bind_task_button("run_stats_btn")
```

The April worker example ran ANOVA/Kruskal–Wallis and pairwise Wilcoxon; any real implementation must run the current mixed-model functions (`lmer_test_donor()`, `size_companion_models()`) instead, and switch normality testing from Shapiro–Wilk to Anderson–Darling (or skip it) above about 5,000 observations.

## Constraints written into the plan

No regressions at current scale (a `USE_DUCKDB` fallback flag); module boundaries preserved; Parquet column names identical to the H5AD; disease-group colours fixed (ND #4477AA, Aab+ #CC6633, T1D #228833); AI modules untouched; validate every phase on the existing dataset first, including identical p-values between in-memory and DuckDB paths.
