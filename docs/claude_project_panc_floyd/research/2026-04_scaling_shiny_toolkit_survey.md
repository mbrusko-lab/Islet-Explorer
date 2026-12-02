# Research report: scaling R Shiny for spatial omics (toolkit survey)

> **Archived from the Panc_Floyd claude.ai project on 2026-11-24.** Content below is reproduced as generated at the time; it is a historical record, not a description of the current app. Current state: repo `README.md`, `CLAUDE.md`, `docs/workflow_user_guide.md`. Index and corrections: [`../README.md`](../README.md), [`../01_facts_and_corrections.md`](../01_facts_and_corrections.md).

**Provenance.** Chat f71be0c9, turn 5. Basis of the five-layer scaling design summarised in [`../plans/scaling_five_layer_2026-04-06.md`](../plans/scaling_five_layer_2026-04-06.md). Sources: `2026-04_scaling_shiny_toolkit_survey_sources.txt`. Package versions and star counts are as of April 2026.

---

# Scaling R Shiny for spatial omics: a complete toolkit survey

**The R and Python ecosystems now offer production-ready solutions for every layer of a large-scale spatial omics Shiny application**, from DuckDB-backed queries over millions of cells to WebGL rendering of 5M+ points and OME-Zarr image streaming. The critical insight is that no single package solves the full stack — the winning architecture combines DuckDB/Parquet for data, deck.gl or Vitessce for client-side rendering, OME-Zarr on MinIO for images, and mirai/ExtendedTask for async computation. Below is a detailed assessment of every relevant tool, its production readiness, and concrete integration patterns.

---

## 1. DuckDB and Arrow make million-row Shiny queries sub-second

The combination of **DuckDB + Apache Arrow + Parquet** has emerged as the definitive backend for large-data Shiny applications, replacing in-memory dataframes entirely.

### duckdb R package
**CRAN** (v1.4.4, updated 2026-03-14) · [github.com/duckdb/duckdb-r](https://github.com/duckdb/duckdb-r) · Actively maintained with monthly releases.

DuckDB queries Parquet files directly via `parquet_scan()` glob patterns — no data loading required. An [Appsilon tutorial](https://www.appsilon.com/post/r-shiny-duckd) demonstrates a complete Shiny app querying **218 million taxi rows** across 60 Parquet files: DuckDB processes 84.5M rows in ~1.5 seconds vs. ~60 seconds for dplyr. Inside Shiny, DuckDB integrates via standard DBI calls within reactive expressions:

```r
con <- dbConnect(duckdb())
data <- reactive({
  dbGetQuery(con, glue("
    SELECT cell_type, avg(expression) as mean_expr
    FROM parquet_scan('cells/*.parquet')
    WHERE sample_id = '{input$sample}'
    GROUP BY cell_type
  "))
})
```

### arrow R package
**CRAN** (v23.0.1) · [github.com/apache/arrow](https://github.com/apache/arrow) · Part of the Apache Arrow project with 17K+ GitHub stars.

The `open_dataset()` function enables lazy evaluation over partitioned Parquet — only requested columns and partitions touch memory. A [Posit blog walkthrough](https://posit.co/blog/shiny-and-arrow/) and [Ketchbrook Analytics example app](https://github.com/ketchbrookanalytics/shiny_arrow) demonstrate the pattern. Arrow and DuckDB share zero-copy data via `duckdb_register_arrow()`, combining Arrow's columnar reads with DuckDB's SQL engine.

### duckplyr
**CRAN** (~v1.1.x, 2025-11-04) · [github.com/tidyverse/duckplyr](https://github.com/tidyverse/duckplyr) · Part of the tidyverse, maintained by Kirill Müller (cynkra).

A **drop-in replacement for dplyr** that transparently executes operations via DuckDB. Offers `read_parquet_duckdb()` for larger-than-memory data with a "prudence" system to prevent accidental materialization. For Shiny apps already using dplyr pipelines, this is the lowest-friction path to DuckDB performance.

### DuckDB spatial extension
[github.com/duckdb/duckdb-spatial](https://github.com/duckdb/duckdb-spatial) · First-party extension, GEOMETRY became a built-in type in DuckDB v1.5.

The spatial extension provides `ST_Point`, `ST_Within`, `ST_Contains`, `ST_Distance`, `ST_MakeEnvelope`, and **R-tree spatial indexing** — essential for click-to-select on spatial plots. Two R wrapper packages simplify usage: **duckspatial** (CRAN, [github.com/Cidree/duckspatial](https://github.com/Cidree/duckspatial)) provides sf-like syntax with lazy `duckspatial_df` tables, and **duckdbfs** (CRAN, [github.com/cboettig/duckdbfs](https://github.com/cboettig/duckdbfs)) exposes spatial functions through dplyr's `mutate()`. With R-tree indexes, point-in-region queries on millions of cells complete in **~65ms vs. 1.39s** without indexing.

### AnnData/H5AD to Parquet pipeline
No single dedicated package exists, but the standard pipeline uses **anndata** (PyPI, ~v0.12–0.13) + **pyarrow** (PyPI, v23.0.1). The **SpatialData** framework ([github.com/scverse/spatialdata](https://github.com/scverse/spatialdata)) natively stores points as Parquet and images as Zarr, making it the most "native" path from spatial omics to DuckDB-queryable formats. For custom conversion, extract `.obs` + `obsm['spatial']` coordinates into a pandas DataFrame, then write as Hive-partitioned Parquet via `pyarrow.parquet.write_to_dataset()`.

---

## 2. WebGL rendering handles millions of spatial points in the browser

Plotly's `scattergl` trace caps out at **~200K–500K points** with usable interactivity. For spatial omics datasets with 500K–5M cells, three tiers of solutions exist.

### Tier 1: deck.gl wrappers (1M+ points, native Shiny integration)

**rdeck** ([github.com/qfes/rdeck](https://github.com/qfes/rdeck)) is the most capable deck.gl wrapper for R. Not on CRAN (install via `remotes::install_github()`), but mature with full Shiny support: `rdeckOutput()`/`renderRdeck()`, proxy updates via `rdeck_proxy()` for browser-side reactivity, ggplot2-style scale functions, and click/selection events. deck.gl's ScatterplotLayer renders at **60 FPS up to ~1M points** and 10–20 FPS at 10M on modern GPUs.

**deckgl** (CRAN v0.3.0, [github.com/crazycapivara/deckgl](https://github.com/crazycapivara/deckgl)) offers the same deck.gl engine with CRAN availability, `add_scatterplot_layer()` shortcuts, and `deckgl_proxy()` for reactive updates. Maintenance is lower than rdeck.

**mapdeck** (CRAN, [github.com/SymbolixAU/mapdeck](https://github.com/SymbolixAU/mapdeck)) is another deck.gl + Mapbox GL wrapper, map-centric but with `add_scatterplot()` and full Shiny integration.

### Tier 2: Vitessce (millions of cells, full spatial omics workflow)

**vitessceR** ([github.com/vitessce/vitessceR](https://github.com/vitessce/vitessceR), not on CRAN) is an htmlwidget wrapper around the Vitessce viewer (published in Nature Methods, 2024). Vitessce renders millions of cells using deck.gl layers and regl-scatterplot internally, with coordinated multi-view layouts (spatial + embedding + expression). It reads Zarr-backed AnnData, OME-TIFF, and OME-Zarr directly from cloud storage. The R wrapper supports `vitessce_output()`/`render_vitessce()` in Shiny with bidirectional communication via `input$vitessce_on_config_change`.

### Tier 3: Specialized high-performance libraries

**regl-scatterplot** (npm v1.15.0, [github.com/flekschas/regl-scatterplot](https://github.com/flekschas/regl-scatterplot)) handles **up to 20M points** in `performanceMode` with lasso selection — it powers Vitessce's embedding views. No R htmlwidget exists; custom development is required.

**deepscatter** ([github.com/nomic-ai/deepscatter](https://github.com/nomic-ai/deepscatter)) renders **billions of points** by pre-tiling data into Apache Arrow quadtree format, progressively loading only visible tiles. Demonstrated on 1.8B stars from the Gaia dataset. Requires pre-processing with the `quadfeather` Python tool. No R wrapper — would need a custom htmlwidget, but the architecture is ideal for truly massive datasets.

**scattermore** (CRAN v1.2, [github.com/exaexa/scattermore](https://github.com/exaexa/scattermore)) takes the opposite approach: C-based **server-side rasterization** rendering 10M points in ~0.46 seconds as a bitmap. Integrates with ggplot2 via `geom_scattermore()`. No client-side interactivity, but excellent for static overview plots combined with a WebGL viewer for interactive subsets.

### How commercial tools handle scale

**Xenium Explorer** (10x Genomics) is a native desktop application using proprietary rendering with **dynamic level-of-detail (LOD)** — polygons simplify when zoomed out, with progressive loading via spatial indexing (likely quadtree/R-tree). This LOD approach is the key architectural pattern that deepscatter replicates in the browser.

---

## 3. OME-Zarr is the production format for large microscopy images on the web

### Conversion: bioformats2raw
**Conda** (v0.9.4, 2024-10-29) · [github.com/glencoesoftware/bioformats2raw](https://github.com/glencoesoftware/bioformats2raw) · Maintained by Glencoe Software (OME commercial partner).

Converts ~160 input formats (including OME-TIFF, .czi, .ndpi, .svs) to OME-NGFF v0.4 Zarr with **automatic multi-resolution pyramid generation**. Requires Java 11+. For 50+ GB images, tune `--max_workers`, tile size (1024×1024 or 2048×2048), and compression (`--compression blosc --compression-properties cname=zstd`). **BatchConvert** ([github.com/Euro-BioImaging/BatchConvert](https://github.com/Euro-BioImaging/BatchConvert)) provides Nextflow-based parallelized batch conversion.

**ome-zarr-py** (PyPI v0.14.0, [github.com/ome/ome-zarr-py](https://github.com/ome/ome-zarr-py)) reads and writes OME-Zarr programmatically in Python, with lazy loading via Dask arrays and a CLI for inspection (`ome_zarr info`). Default output is now OME-Zarr v0.5 (Zarr v3), though v0.4 (Zarr v2) remains the safest for maximal tool compatibility today.

### Storage and serving: MinIO
[github.com/minio/minio](https://github.com/minio/minio) · Free open-source (AGPL v3) S3-compatible object store.

OME-Zarr directories consist of many small chunk files — MinIO serves these individually over HTTP. The OME community actively uses MinIO: IDR (Image Data Resource) hosts public OME-Zarr at `uk1s3.embassy.ebi.ac.uk`. Critical setup: **CORS headers must be configured** on the bucket for browser-based viewers. Upload via `mc cp -r image.zarr/ myminio/bucket/image.zarr/`.

### Web viewers

**Avivator / Viv** (npm v0.17.2, [github.com/hms-dbmi/viv](https://github.com/hms-dbmi/viv)) — WebGL-based rendering of OME-TIFF and OME-Zarr built on deck.gl layers. Avivator is a purely client-side viewer hosted at `avivator.gehlenborglab.org`. Embed in Shiny via iframe: `tags$iframe(src = paste0("https://avivator.gehlenborglab.org/?source=", zarr_url))`.

**vizarr** (npm v0.3.0, [github.com/hms-dbmi/vizarr](https://github.com/hms-dbmi/vizarr)) — Minimal client-side OME-Zarr viewer built on Viv. Lower maintenance activity but functional. Self-hostable or use the GitHub Pages instance.

**Neuroglancer** ([github.com/google/neuroglancer](https://github.com/google/neuroglancer)) — WebGL volumetric viewer supporting Zarr v2/v3 and OME-Zarr natively. Scales to petabyte datasets. However, **multi-channel OME-Zarr requires manual shader configuration**, making it less convenient than Avivator for typical spatial omics images.

### R packages for Zarr

**Rarr** (Bioconductor, [github.com/grimbough/Rarr](https://github.com/grimbough/Rarr)) provides native R/C Zarr array reading with S3 support via paws. **ezzarr** ([github.com/fmicompbio/ezzarr](https://github.com/fmicompbio/ezzarr), published in JOSS 2025) wraps the `ez-zarr` Python package via reticulate, providing OME-Zarr-aware access to plates, wells, channels, and pyramids — the best R option for reading OME-Zarr metadata and constructing viewer URLs dynamically.

---

## 4. mirai plus ExtendedTask is now the standard for async Shiny

The async landscape has consolidated around a clear recommended stack since Shiny 1.8.1.

### The recommended pattern: mirai + ExtendedTask

**mirai** (CRAN v2.5+, [github.com/r-lib/mirai](https://github.com/r-lib/mirai)) is now the **officially recommended async backend** by Posit. Built on NNG (nanomsg next gen), it provides event-driven (zero-polling) promises, task cancellation, and scales to thousands of connections. The author (Charlie Gao) joined Posit, cementing mirai's position.

**ExtendedTask** (built into Shiny 1.8.1+) is the key innovation — it provides **intra-session non-blocking** (the user who launched the task can keep using the app), unlike traditional promises+future which only unblock other sessions. The canonical pattern:

```r
library(shiny); library(bslib); library(mirai)
daemons(4)  # persistent worker pool
onStop(function() daemons(0))

server <- function(input, output, session) {
  task <- ExtendedTask$new(
    function(data, params) mirai({
      process_spatial_omics(data, params)
    }, data = data, params = params)
  ) |> bind_task_button("run_btn")
  
  observeEvent(input$run_btn, task$invoke(input$dataset, input$params))
  output$results <- renderTable(task$result())
}
```

### crew for distributed workloads

**crew** (CRAN, 2025-09-13, [github.com/wlandau/crew](https://github.com/wlandau/crew)) extends mirai with auto-scaling worker pools and **launcher plugins** for SLURM (`crew.cluster`), AWS Batch (`crew.aws.batch`), and other HPC/cloud backends. Built by Will Landau (targets author). Use crew when spatial omics computations need to scale beyond a single machine.

### Still supported alternatives

**future + promises** (both CRAN) remain functional but mirai is faster (event-driven vs. 100ms polling) and scales better. **callr::r_bg()** (CRAN) spawns one-off background R processes — simpler but without worker pooling. For Redis-based task queues, **rrq** ([github.com/mrc-ide/rrq](https://github.com/mrc-ide/rrq)) provides a full Redis queue with **redux** (CRAN) for R-to-Redis communication, but this adds infrastructure complexity that mirai/crew avoid.

| Feature | future+promises | callr::r_bg | mirai+ExtendedTask | crew |
|---|---|---|---|---|
| Intra-session non-blocking | ❌ | ✅ (manual) | **✅** | **✅** |
| Event-driven (no polling) | ❌ | ❌ | **✅** | **✅** |
| Worker pool management | Basic | None | `daemons()` | Auto-scaling |
| HPC/cloud launchers | Limited | None | SSH, clusters | SLURM, AWS, etc. |

---

## 5. No existing R Shiny app handles millions of spatial cells natively — but frameworks get close

A clear gap exists: **no open-source R Shiny application is proven to interactively handle millions of spatial omics cells in a web browser**. The best current approaches combine analysis frameworks with external viewers.

### Vitessce: the most mature web viewer for spatial omics at scale
[github.com/vitessce/vitessce](https://github.com/vitessce/vitessce) · Nature Methods (2024) · MIT license · Used by the HuBMAP portal.

Vitessce handles **millions of cells** via WebGL (deck.gl + regl-scatterplot), reads data from static cloud stores (S3/HTTP), and supports Zarr, OME-TIFF, OME-Zarr, AnnData, and SpatialData formats. Coordinated multi-view layouts show spatial plots, embeddings, gene expression heatmaps, and cell sets simultaneously. The R wrapper (`vitessceR`) and Python wrapper (`vitessce` on PyPI) generate viewer configurations from Seurat or AnnData objects. **This is the strongest candidate for the spatial visualization layer** of a Shiny application.

### TissUUmaps: lightweight web viewer proven at 2M+ points
[github.com/TissUUmaps/TissUUmaps](https://github.com/TissUUmaps/TissUUmaps) · MIT license · Actively maintained by Uppsala University.

Explicitly designed for millions of data points over tissue images, using OpenSeadragon for pyramidal images and D3.js + WebGL shaders for point data. Demonstrated on **2+ million gene transcripts**. Fully browser-based with plugin architecture. A strong alternative to Vitessce when the primary need is point-over-image visualization without the full multi-modal coordination.

### Giotto Suite: full R pipeline with Shiny components
[github.com/drieslab/Giotto](https://github.com/drieslab/Giotto) · Nature Methods (2025) · v4.0+ · CZI-funded.

Technology-agnostic (CODEX, MERFISH, Xenium, CosMx, Visium HD, Stereo-seq, etc.) with integrated Shiny apps for interactive polygon annotation and 3D exploration. Uses `terra` for out-of-memory image handling. However, **Shiny responsiveness degrades at scale** — the Giotto team recommends exporting to Vitessce for large datasets via `vitessceR`.

### SpatialData (scverse): the data layer of choice
[github.com/scverse/spatialdata](https://github.com/scverse/spatialdata) · Nature Methods (Jan 2025) · BSD-3.

A unified Python framework storing images as OME-Zarr and points as Parquet, with lazy loading via Dask. Supports all major spatial platforms via `spatialdata-io`. Pairs with **napari-spatialdata** (desktop) or **Vitessce** (web) for visualization. The **sopa** pipeline ([github.com/gustaveroussy/sopa](https://github.com/gustaveroussy/sopa), Nature Communications 2024) scales SpatialData processing to 1 TB+ images.

### Other notable frameworks

- **Seurat v5** ([github.com/satijalab/seurat](https://github.com/satijalab/seurat)): Handles millions of cells via sketch-based analysis + BPCells on-disk storage. Supports `LoadAkoya()` for PhenoCycler/CODEX. No web viewer — produces static ggplot2 plots only.
- **Voyager** (Bioconductor, [github.com/pachterlab/voyager](https://github.com/pachterlab/voyager)): Geospatial ESDA (Moran's I, variograms) on SpatialFeatureExperiment objects. Has CODEX-specific tutorials. No web interface.
- **Squidpy** (PyPI v1.8.1, [github.com/scverse/squidpy](https://github.com/scverse/squidpy)): Spatial neighbor graphs and statistics. No built-in web viewer — relies on napari or export to TissUUmaps.
- **Stereopy** ([github.com/STOmics/Stereopy](https://github.com/STOmics/Stereopy), Nature Communications 2025): BGI's Stereo-seq pipeline with GPU acceleration. Jupyter-based visualization only.
- **ShinyCell2** (bioRxiv 2025): Extended Shiny tool for spatial transcriptomics with low memory footprint via pre-processing, but not proven at million-cell scale.

---

## 6. Integration patterns that tie the stack together

### Embedding deck.gl scatter plots in Shiny

Both `rdeck` and `deckgl` provide native Shiny output/render functions. The `rdeck_proxy()` and `deckgl_proxy()` functions enable **browser-side layer updates** without re-rendering the entire widget — critical for responsive interactivity. A spatial omics scatter plot with rdeck:

```r
output$spatial <- renderRdeck({
  rdeck(map_style = NULL, initial_bounds = st_bbox(cell_data)) %>%
    add_scatterplot_layer(
      data = cell_data, get_position = geometry,
      get_fill_color = scale_color_category(cell_type),
      get_radius = 5, pickable = TRUE
    )
})
clicked <- get_clicked_object("spatial")  # reactive
```

### Click-to-select via DuckDB spatial queries

When a user clicks or brushes on a spatial plot, DuckDB's spatial extension resolves the selection against millions of cells in milliseconds:

```r
observeEvent(input$spatial_click, {
  click <- input$spatial_click
  selected <- dbGetQuery(con, "
    SELECT cell_id, cell_type, gene_expression FROM cells
    WHERE ST_Contains(ST_MakeEnvelope(?, ?, ?, ?), geom)
  ", params = list(click$x - 50, click$y - 50, click$x + 50, click$y + 50))
})
```

### Server-side rasterization + tile pyramids

For the overview of millions of points, **datashader** (PyPI v0.19.0, [github.com/holoviz/datashader](https://github.com/holoviz/datashader)) rasterizes **a billion points in ~1 second** with GPU acceleration via cuDF. Its `render_tiles()` function generates standard `{z}/{x}/{y}.png` tile pyramids writable to S3. In R, **scattermore** provides equivalent server-side rasterization (10M points in 0.46s).

The tile pyramid pattern connects to Shiny via Leaflet's custom tile layers:

```r
addResourcePath("tiles", "./prerendered_tiles")
output$map <- renderLeaflet({
  leaflet() %>%
    addTiles(urlTemplate = "/tiles/{z}/{x}/{y}.png",
             options = tileOptions(minZoom = 0, maxZoom = 8))
})
```

A **Plumber API sidecar** can generate tiles dynamically, querying DuckDB for the tile extent and rasterizing with scattermore, served alongside Shiny on a different port.

### Embedding Vitessce or image viewers via iframe

For OME-Zarr images stored on MinIO, construct viewer URLs dynamically in Shiny:

```r
output$image_viewer <- renderUI({
  zarr_url <- paste0("https://minio.internal/bucket/", input$sample, ".zarr")
  tags$iframe(
    src = paste0("https://avivator.gehlenborglab.org/?source=", URLencode(zarr_url)),
    width = "100%", height = "700px", frameborder = "0"
  )
})
```

Vitessce's R wrapper offers deeper integration via the `vitessce_output()`/`render_vitessce()` htmlwidget with bidirectional communication — selections in Vitessce propagate back to Shiny reactive values.

---

## Conclusion: the recommended architecture

The optimal stack for a production spatial omics Shiny application handling millions of Phenocycler/Xenium cells combines five layers:

1. **Data layer**: Convert H5AD → partitioned Parquet (via anndata + pyarrow or SpatialData) and images → OME-Zarr (via bioformats2raw). Store on MinIO with CORS configured.

2. **Query layer**: DuckDB with the spatial extension as the sole query engine in Shiny, querying Parquet files directly with R-tree spatial indexes for sub-second click-to-select on millions of cells. Use `duckplyr` for transparent dplyr-to-DuckDB translation.

3. **Visualization layer**: rdeck (deck.gl ScatterplotLayer) for interactive scatter plots up to ~1–5M points via WebGL. For full spatial omics exploration, embed Vitessce via vitessceR. For overview rasters, scattermore server-side rendering into Leaflet tile layers.

4. **Image layer**: Avivator or vizarr embedded as iframes for streaming OME-Zarr images from MinIO. Use ezzarr to dynamically discover and configure viewer URLs.

5. **Compute layer**: mirai + ExtendedTask for all long-running computations (clustering, differential expression, spatial statistics), with crew for scaling to HPC/cloud. Persist large results to Parquet rather than serializing through IPC.

The most critical gap remains the absence of a single unified R package that handles both the scatter plot and image overlay at million-cell scale — bridging this requires combining rdeck or Vitessce for points with Avivator for images, coordinated through Shiny's reactive framework. The deepscatter library's quadtree-tiled Arrow approach represents the frontier for truly massive (>10M point) browser rendering but requires custom htmlwidget development.