# Islet Explorer — User Guide

Interactive web application for exploring pancreatic islet CODEX multiplexed imaging data from nPOD subjects. Compares endocrine composition, immune cells and spatial microenvironments across ND, Aab+ and T1D subject groups; these cross-sectional observations do not establish disease progression.

Current release and state: [CLAUDE.md § Current state](../CLAUDE.md#current-state).

This guide covers app features. The data pipeline is described in
[the generation README](../scripts/uniform/v33/generation/README.md) and
[the v33 endocrine object call](v33_endocrine_object_call_20261207.md); deployment is described in
[deploy/README.md](../deploy/README.md).

**Live reviewer URL (authentication required)**:
`https://islet-explorer.rc.ufl.edu/islet-explorer/`

> **Publication profile:** The visible tabs are Plot, Trajectory, Spatial and Viewer,
> in that order. Statistics and Inflammation are hidden in the current release, and AI is off.
> The concise access and feature instructions are in [reviewer_guide.md](reviewer_guide.md). The detailed
> measurements and limitations behind the registered ND-referenced balanced pseudotime (trajectory.md section 13; served values in section 15) are recorded in
> [the trajectory accuracy reference](../app/shiny_app/docs/trajectory.md).

---

## Table of Contents

1. [Overview](#overview)
2. [Cell Phenotypes & Marker Rules](#cell-phenotypes--marker-rules)
3. [Outlier Handling](#outlier-handling)
4. [Downloading Figures](#downloading-figures)
5. [Plot Tab](#plot-tab)
6. [Trajectory Tab](#trajectory-tab)
7. [Viewer Tab](#viewer-tab)
8. [Statistics Tab](#statistics-tab)
9. [Spatial Tab](#spatial-tab)
10. [Single-Cell Drill-Down](#single-cell-drill-down)
11. [AI Assistant](#ai-assistant)
12. [Data Pipeline, Administration & Troubleshooting](#data-pipeline-administration--troubleshooting)

---

## Overview

### Data Source

The served data are the v33 generation9 release. Endocrine cell totals use exactly Beta, Alpha,
Delta and CHGA+ hormone-negative. Islet, Cluster and Single are anatomical object classes, not
additional cell identities. Only reported cell identities appear in phenotype controls, plots and
downloads. Regional cell totals include all eligible cells.

An object's class comes from its intra cells that pass cell QC and are typed Beta, Alpha, Delta or
CHGA+ hormone-negative (the 2026-12-07 object-class rule; see [Plot Tab](#plot-tab)). Each served
Islet and Cluster has a record and drill-down, including objects whose measured cells receive other
phenotypes. Singles also retain individual anatomical records.
For example, a core with one measured macrophage and no other measured cell
has a macrophage fraction of 100%. A core with no measured cells has a count
of zero and an undefined macrophage fraction. The `paired_regions_measured`
flag identifies objects with measurements in both regions for paired analysis.

The release validates a checksummed manifest, loads prepared islet summaries from
read-only Parquet, queries large spatial tables through embedded DuckDB, and reads the
trajectory H5AD and composition feature table as separate immutable artifacts. The served data contain:

- **20 nPOD subjects:** 7 ND, 7 Aab+ and 6 T1D. Subject 78 is excluded.
- **8,277 served endocrine objects:** 1,137 Islets, 2,577 Clusters and 4,563 Singles. The scientific
  tables hold 8,556 objects; the 279 objects cut by the image edge are in the source records but are
  not served.
- **3,525,894 cell outlines.**
- **31 exported marker-value channels**, subject demographics, intra/peri composition,
  and spatial structure measurements. Marker availability and measurement definitions
  come from the release; a measured channel is not necessarily a typing marker.

Displayed counts also depend on the current filters and available measurements. Phenotype
choices are derived from the release rather than a fixed list of labels. The counts are stated once,
in [CLAUDE.md § Current state](../CLAUDE.md#current-state).

Local development retains the legacy H5AD/Excel loader for pipeline work. Production fails
closed if a required manifest artifact or hash is missing; it does not silently fall back
to a different scientific dataset.

### Disease Groups

| Group | Color (Bright palette) | Description |
|-------|-------|-------------|
| **ND** | #3366CC | Non-diabetic control subjects |
| **Aab+** | #FF6600 | Autoantibody-positive subjects |
| **T1D** | #109618 | Type 1 diabetic subjects |

Colors are configurable via the **Subject status colors** palette selector (Bright default, Paul Tol, Okabe-Ito, Diverging). The selector is available in the View controls of the Plot, Trajectory and Spatial tabs, and all stay synced.

---

## Cell Phenotypes & Marker Rules

Phenotype choices, group totals and marker-profile names follow the loaded release's identity
tables and label groups. The typing registry is
[`scripts/uniform/typing/registry/`](../scripts/uniform/typing/registry/); the owner's typing
rulings are recorded in [the typing rulings ledger](typing_rulings_ledger.md). Group choices such as
**Endocrine (all)**, **T Cell (all)** and **Macrophage (all)** are aggregates, not additional cell
identities.

### How to read a rule

`+` and `−` describe positivity against the image's recorded marker level. Whole-cell positivity is
used throughout; CD3e, CD68, CD163 and ECAD use separate membrane measurements when comparing
competing identities. `Ki67_pos` carries its nuclear measurement/threshold provenance in the cell,
subject and distance exports; it remains separate from identity and the 31-marker embedding panel.

Endocrine names require endocrine-object membership and marker evidence. A hormone-positive cell is
named by its unique highest scaled INS, GCG or SST value; CHGA-positive cells without a positive
hormone have the explicit **CHGA+ hormone-negative** label. Retained `Islet`, `EndocrineCluster` or
`EndocrineSingle` labels are object classes and are not presented as resolved endocrine types.

Two owner label rules apply everywhere in the app (2026-12-08 and 2026-12-09):

- There is no Vascular class. The 82 broad-vascular cells whose subtype is undetermined are counted
  as Unclassified.
- Endocrine cells in the peri region are not a cell type; they are a separate measure of proximity to
  other endocrine objects.

Under the structure-only rule, **Endothelium Blood Vessel**, **Endothelium Lymphatic**
and **Neural** require the corresponding structure membership, more than half of the cell's
area inside it, a positive defining marker and the qualifying highest fold over level.
Structure area measurements and structure-qualified cell counts are separate endpoints.

### Where the rules appear in the app

- **"?" help icons** (one per card or control panel): a card or Data / View controls panel with something to explain has a "?" beside its title, and its popover explains only that card or panel. Click the icon to open it; click elsewhere or press Escape to close it. Only one is open at a time.
- **"Phenotype rules — marker definitions" button**, at the top of each tab's Data controls help, opens the release's rule reference. The Spatial tab's phenotype choices follow its actual data labels.
- There are no inline hints under the phenotype selectors and no rules list in the drill-down panel; all help text is in the "?" popovers.

---

## Outlier Handling

There is no outlier-exclusion control in the current release: it has not been rendered since
2026-10-26, and every object is retained unless an explicit filter excludes it. The Trajectory tab
has none either, because its cell-count cohort defines the axis.

On the Plot tab, **Axis range** under View controls offers **Fit 99% of objects** (default) and
**Fit every object**. Fitting 99% ends an axis just above the 99th percentile and draws the few
objects beyond it as triangles at the edge of the plot; the hover gives their true values. Trend
lines, subject-level means and summaries use every object either way.

Multiple endocrine objects come from each subject. A single extreme object can influence
a summary without representing an independent subject.

---

## Downloading Figures

Every plot in the app can be downloaded as a publication-ready PNG.

### Interactive plots (plotly — most of the app)

Hover over the plot and a small toolbar appears in the top-right of the plot. The **camera icon** ("Download plot as PNG") exports the current view at **2800 × 1800 px** — high enough resolution for slides, posters, and figure panels. The plotly logo is hidden so it never appears in your exports.

If you have zoomed or panned the plot before clicking the camera, the downloaded PNG reflects that view.

### Static plots (ggplot — large scatters, heatmaps, segmentation)

A few plots are rendered statically because they would overwhelm an interactive viewer (the tissue scatter, the islet segmentation map, the multi-feature pseudotime heatmap, the cell-composition bars). For each of these you'll find a **"Download PNG"** button immediately under the plot:

| Plot | Where | PNG dimensions |
|------|-------|----------------|
| Tissue scatter | Spatial tab | 3600 × 3000 px (12 × 10 in @ 300 dpi) |
| Islet segmentation map | Plot tab + Trajectory tab (when an islet is selected) | 3000 × 2100 px |
| Cell composition bars | Plot tab + Trajectory tab (when an islet is selected) | 3000 × 2100 px |
| Trajectory UMAP (subject status) | Trajectory tab | 3000 × 2100 px |
| Trajectory UMAP (selected feature) | Trajectory tab | 3000 × 2100 px |
| Multi-feature pseudotime heatmap | Trajectory tab | 3600 × variable px (height scales with marker count) |

All PNGs are 300 dpi — sized to drop directly into a manuscript or fit a full-screen slide without resampling. Filenames include a timestamp so repeated downloads don't overwrite.

### CSV downloads

There is no sidebar: each card carries its own CSV button, on the Plot, Trajectory and Spatial tabs. A CSV holds the numeric data of its card with the active filters (subject status, object classes, area range, zero-value exclusions) applied, and its header records them, so the export is self-documenting for a methods section. The Trajectory tab also offers **Download feature tests CSV** (the registered tests) and CSVs of its UMAP, PAGA and heatmap data.

### Font sizes

All plots use a consistent font baseline (16pt body text, 18pt titles, ≥12pt for the densest heatmap labels) so text remains legible whether you read it on screen or at presentation scale.

---

## Plot Tab

The Plot tab is the primary exploration interface. Two collapsed panels, **Data controls** and **View controls**, sit above the cards.

### Data And View Controls

Both panels start collapsed. Open **Data controls** to choose the object classes, data layer
(Microenvironment or Cell Populations), the measure and metric, subject status, autoantibodies,
age, sex and **Object area (µm²)**, with an **Area bin width (µm²)** slider. Objects are measured by
area, not diameter. The two **Exclude zero values** checkboxes
apply independently to the left and right plots.

**Cell Populations** offers, for the intra region, **% of intra cells** and **Cells per mm² of intra
area** only. Counts (**Cells per object**) exist for peri (0–20 µm) and intra + peri (0–20 µm) only.
**Microenvironment** offers the share of the intra + peri (0–20 µm) area covered by a marker-defined
structure; no peri-only or intra-only choice is offered. Islets and Clusters are
analysis objects; Singles are counted in **Endocrine objects per subject** and drawn
on the segmentation map, but do not enter islet-level analyses. An object's class
comes from its intra cells that pass cell QC and are typed Beta, Alpha, Delta or
CHGA+ hormone-negative (2026-12-07): one such cell makes a Single, two or more make
an Islet when the core area is at least 962 µm² and a Cluster otherwise. A Single
is its one cell, drawn with that cell's outline. Objects without such a cell, and
objects that reach the edge of the image (the object's outline comes within one
pixel of the 5 µm inset of the image, or one of its cells crosses that inset), are
kept in the source records but are not counted or served; the cells of edge-cut
objects still count in whole-tissue totals. The Trajectory tab places the Islets and Clusters with at least one typed
intra β cell on its axis.

Open **View controls** to set point coloring, the **Subject status colors** palette, point size,
transparency, axis ranges and plot-specific summaries. Each plot card has its own
**Plot type** selector (the area plots read "Against area" and "Density against area"). Both card headings identify the
selected data layer, and both plot titles identify the selected measure. Count and density titles follow
the chosen metric. Long dropdown labels wrap with space reserved for the arrow.
Click a point to select its object and open the segmentation viewer.

### Composition By Subject

The card pools cell counts across each subject's selected objects. Choose **Region**
(intra, peri (0–20 µm) or both), **Order Subjects By**, and **Phenotype Colors** in
its toolbar. The palette stays synchronized with Spatial and the cell viewer.

Peri endocrine cells measure proximity to other endocrine objects, not a cell type. In the peri and
combined regions they are left out of the numerators and denominators and reported apart
(`peri_endocrine_cells` in the hover and the CSV).

Open **Include Phenotypes** to select populations using the same grouped checkboxes
as Spatial. **All** and **None** apply to a group or the full list. The initial
intra selection omits the four endocrine types. The peri selection omits Exocrine.
The combined selection omits both. Changing the region restores its defaults.

The y-axis is **Proportion of selected phenotypes**. Each bar totals 100% of the
included cells. Hover reports both the percentage among those cells and the
percentage among all eligible cells in the region.

The CSV contains the included categories and matches the plotted selection.
`cells` and `total_cells` retain the original counts; `proportion` uses the original
denominator, while `proportion_selected` gives the plotted percentage and
`shown_cells` gives its denominator. Original-denominator proportions need not sum
to 100%. Details and methods are in the card's **?** help.

### Other Plot Cards

- **Endocrine objects per subject**: Islets, Clusters and Singles per subject or per mm² of tissue; the
  subject status filter applies.
- **Unclassified and CHGA⁺ hormone-negative cells by subject**: each disease group's mean of the subject
  values; the CSV button reads **Download subject values**.

### Macrophage Selection

Under **Macrophage filtering**, check **Split by Gal3 status** to show Gal3-positive and
Gal3-negative macrophages separately. Clear it to pool them into one macrophage category.
The setting is shared across Plot, Trajectory, and Spatial. In grouped phenotype lists,
the **Macrophage** checkbox selects or clears both subtypes together.

### Density terminology

The word *density* is reused in several places with different denominators. Each axis label spells the denominator out, but for reference:

- **Cells per object, peri (0–20 µm)** and **Cells per object, intra + peri (0–20 µm)** — a raw count tallied inside the 20 µm peri-islet zone, or inside intra and peri together. Not divided by area. There is no intra-only count metric.
- **Cells per mm² of intra area**, **Cells per mm², peri (0–20 µm)** and **Cells per mm², intra + peri (0–20 µm)** — phenotype cells divided by the QuPath-measured annotation area in mm². Intra uses `core_region_um2` (the islet boundary annotation), peri uses `peri_region_um2` (the `_exp20um` ring annotation), and intra + peri uses their sum.
- **Microenvironment area (% of region area)** gives the percentage covered by CD31, CD34, Podoplanin, βIII-tubulin or Collagen IV. It uses the measured annotation area divided by the intra + peri (0–20 µm) region area, multiplied by 100. Downloads identify the selected marker and preserve the source selector.
- **Cells per µm of distance (Spatial distance-to-islet profile)** — the signed-distance density curve is rescaled by N, so the y-axis is cells per µm of distance from the islet edge — *not* a per-area density. Useful for comparing distance distributions across disease groups; do not read it as cells/mm².
- Log-scale features (e.g., cell counts) use pseudo-log transformation so zero values remain visible at y=0.

---

## Trajectory Tab

The Trajectory tab shows one registered pseudotime, the ND-referenced balanced score
(method `nd_reference_balanced_percentile`, 2026-12-04; object classes from QC-passing endocrine
cells, 2026-12-07). It orders the 1,876 islets and clusters with at least one typed intra β cell,
from 19 subjects (ND 1,081, Aab+ 718 and T1D 77 objects). The other 1,837 of the 3,713 composition
objects have no value. The app reads the registered values and layout from the release
(`workbook_object_scores.csv`, `workbook_ready.json`); it fits nothing and has no root object.

**How the score is built.** Nine cell fractions in two halves, with fixed directions:

- *Endocrine half, intra:* the Endocrine Beta share (lower = higher pseudotime) and the
  Endocrine Alpha, Endocrine Delta and Endocrine CHGA⁺ hormone-negative shares (higher =
  higher pseudotime) of the typed intra endocrine cells.
- *Immune half, intra + peri (0–20 µm):* T Cell CD8a⁺, T Cell CD4⁺, B Cell, Macrophage
  Gal3⁺ and Macrophage Gal3⁻ as fractions of all cells (higher = higher pseudotime).

Each fraction is ranked among the 200 objects of the seven ND subjects that are nearest in
size (log cell count and log intra area); an ND subject's object is compared with the other
six ND subjects only. Objects with 1–3 intra endocrine cells are ranked against ND objects with the
same endocrine cell count. The rank becomes a normal score centred on the ND mean. Each half is
the signed sum of its normal scores divided by its subject-weighted spread, and the score
is the mean of the two halves (0 = ND mean). Pseudotime is the subject-weighted percentile
of the score: every subject is 1/19 of the axis, whatever its number of objects.

The score is a cross-sectional ordering; chronology is unknown. Objects of one subject are
not independent replicates. Method, guards, measurements and limits are in
[section 13 of the trajectory reference](../app/shiny_app/docs/trajectory.md).

### Components

1. **Pseudotime Scatter** — the selected value against pseudotime. The default Y axis is the
   **Cell-type ratio (log1p per intra endocrine cell)**; **Marker expression** is the other choice.
   There is no cell-type fraction choice. Trend lines are LOESS fits weighted
   by subject weight, with a 95% band (on by default). Hover gives pseudotime, score, value, cell count, the
   object's largest one-cell shift, and flags for objects with 1–2 intra endocrine cells or
   outside the ND size range.
2. **Status strips** — three rows (ND, Aab+, T1D) in 25 pseudotime bins. Each row shows how
   that status's subject weight is spread along the axis, every subject counting equally; hover
   gives the share and the object count.
3. **Statistics line** — always reads "Marker means and cell-type ratios are not tested against the
   score." The registered within-subject tests are only in **Download feature tests CSV**, which gives
   all 30 registered rows.
4. **Multi-Feature Heatmap** — z-scored marker means in pseudotime bins, with bin means
   weighted by subject weight.
5. **UMAP Cards** — the saved composition embedding of the objects on the axis; hover gives
   pseudotime and score.
6. **Pseudotime by subject** — one box per subject over pseudotime with the subject median; the
   percentage under each subject is the share of its eligible objects that are on the axis.
7. **PAGA Force-Directed Layout** — **Show PAGA layout** displays the registered ForceAtlas2
   layout of a 15-neighbour graph on the two half-scores (Leiden resolution 1, 27 clusters)
   in two panels with independent colour choices (pseudotime, score, the two half-scores, subject
   status, Leiden cluster, subject or the selected feature). There are no clinical or demographic
   colourings and no text banner. It displays the score's two components; it is not evidence for the order.
8. **Click Interaction** — click a point in the scatter, a UMAP or a PAGA panel to select the
   object, open the segmentation viewer and link the Viewer tab to its subject.

### Controls

- **Y axis**: Cell-type ratio (log1p per intra endocrine cell) (default) or Marker expression. **Count cells in** defaults to Intra only.
- **Pseudotime scale**: Subject-balanced percentile (default, 0 to 1) or Score (0 = ND mean).
- **Trend lines**: None, Overall, or By Subject Status (default), with **95% CI band on trends** ticked by default.
- **Color points by**, **Point size by** (Cell Count by default), **Point size** (3.7 by default) and point transparency.

### Interpretation Limits

The β share is half of the score by design, so its trend along the axis is built in. One
cell can move a small object far along the axis, and objects with one endocrine cell are
ordered by the immune half alone. Only β-containing objects are on the axis: about 78% of
eligible ND, 59% of Aab+ and 7% of T1D objects. Report trends with their subject context and
the registered test; the app gives measurements, not conclusions.

---

## Viewer Tab

Embedded OME-TIFF viewer (Avivator) for full-resolution multiplexed imaging data.

### Usage

1. Choose a subject's image from the **Select Image:** dropdown, or click an islet in Plot/Trajectory to auto-navigate
2. The viewer loads the corresponding OME-TIFF with configurable channel overlays
3. Channel controls allow toggling individual markers and adjusting intensity ranges

### Requirements

- OME-TIFF files must be accessible at the configured URL
- Avivator runs client-side in the browser (WebGL required)

> **macOS note (fixed Jun 2026):** the Viewer previously flickered/reloaded continuously on macOS because the embedded viewer was recreated on every update. It now loads steadily, and switching images updates the existing viewer in place. See the [Administration & Operations Guide](admin_guide.md#troubleshooting) if flickering recurs.

---

## Statistics Tab

Hidden in the current release; the module's description is in
[`app/shiny_app/docs/statistics.md`](../app/shiny_app/docs/statistics.md).

---

## Spatial Tab

Tissue-wide spatial visualization and peri-islet microenvironment analysis. Combines single-cell tissue scatter plots with Leiden clustering and neighborhood enrichment metrics.

The Leiden clusters and UMAP cover the 3,713 eligible Islet and Cluster objects (a minimum of 1 intra
cell), and subject status colors the saved coordinates. Changing identities requires rebuilding these
derived outputs from a coherent candidate.

### Controls And Cards

**Tissue scatter subject** is always visible above the collapsed
Data and View controls. It selects the subject shown in **Tissue Scatter Plot**. It does not
limit every card to that subject: cohort summaries use the subject statuses selected in Data controls.

Open **Data controls** to choose endocrine object classes, subject statuses, Leiden
resolution, tissue region (**Show cells**) and phenotype checkboxes. Open **View controls** to set
tissue coloring, background-cell coloring and the phenotype or subject-status palette.
The **Macrophage filtering** control works as described above.

- **Tissue Scatter Plot** draws the selected subject's cells with equal physical
  scaling on x and y and the microscopy y-axis reversed. The map uses the available
  card width. Its legend wraps into multiple columns below the map; the plot's
  height adapts to tissue shape and legend size. Drag to zoom, then double-click or
  use **Reset Zoom** to restore the whole section. CSV and PNG downloads stay below.
- **Leiden clusters** switches among mean phenotype composition, subject-status
  composition and subject composition of each cluster (**Membership By**). The endocrine bars restate
  the proportions used to build these clusters. Counts above the bars give the
  number of subjects represented.
- **Islet-Level UMAPs** shows the same saved coordinates twice, with independent
  **Color by** menus. Defaults are **Final Leiden cluster** (left) and **Disease group** (right). The
  other choices are subject ID, intra area (µm²) and the α, β, δ and CHGA⁺ hormone-negative
  fractions of the typed intra endocrine cells. Legends and color bars sit below the plots. Hover and click link both views and
  open the selected object's segmentation map.

Color patterns are descriptive and do not establish disease progression or classification accuracy.

### Data Sources

- **Subject cell tables**: the selected release's per-image cell tables (`donors/{imageid}.csv`) or their manifest-backed production Parquets. Columns include X/Y centroids (μm), phenotype, cell_region (core/peri/tissue), and islet_name.
- **Leiden clustering**: the registered **Final Leiden cluster** at the selected resolution (1.0), recorded with the release (`leiden_ready.json`).
- **Neighborhood metrics**: the selected release's per-object intra/peri composition, enrichment and distance artifacts. Available fields and denominators follow the release and its manifest.

### Neighborhood Analysis Cards

Neighborhood Analysis has two cards. Every value is subject-level: each subject counts once, whatever
its number of objects. The cards use the subject statuses and endocrine objects selected in the tab's
Data controls, and each card carries its own selectors.

**Phenotype composition & enrichment**: the immune phenotypes at once (CD8a and CD4 T cells, B cells,
macrophages). Left, the status summary (median and IQR, or mean and SEM, of subject means), with one
point per subject; right, one row per subject grouped by status, so the spread behind each bar shows.
- *Region*: Peri-islet enrichment z (diverging colors), Intra proportion, Peri-islet proportion.
- *Baseline* (enrichment z only): **Cohort** compares each band with the phenotype's proportion of all analyzed cells in
  the cohort, so it measures how many are near islets, and a subject with more of a cell type everywhere scores high.
  **Own tissue** compares each band with the subject's own tissue proportion, so it measures gathering at islets.
- *Axis range* fits 99% of subject values or shows every subject value on the bar chart. Off-scale subject means are
  marked with open triangles; hover shows their true values. Every finite object value contributes to its subject
  mean, and the heatmap and CSV retain the full values regardless of the axis setting.

**Distance-to-islet profile**: the per-cell view of every cell's signed distance to the nearest islet border across
the tissue (symlog axis), as density curves or composition bars, by immune phenotype or by marker positivity. Both views
stop 200 µm outside the border, with a dotted line at the 20 µm band edge. In composition bars the Proportion y-axis is the
proportion of all cells at that distance that are of the phenotype or positive for the marker; each phenotype or
marker has its own row and y-axis, and its ND, Aab+ and T1D columns use that one scale, so a rare marker is not
dwarfed by a common one. Every analyzed cell counts, including those without a cell subtype. **Distance to**:
*Nearest Islet* (the default) measures each cell to the nearest Islet's border; *Nearest Islet or Cluster* also counts
Clusters. Every cell counts once, so subjects with more cells weigh more.

### Data Coverage

- Coverage is determined by the selected release, matching UUID/object mappings and the
  displayed filters. Use the manifest and exported row counts.
- A disease-group ordering in a plot is an observation, not a validation of typing,
  segmentation or a disease-progression claim.

---

## Single-Cell Drill-Down

Click any islet data point in the Plot, Trajectory or Spatial tab (the Spatial UMAPs) to inspect individual cells.

### How It Works

1. Click a point in the scatter or UMAP (Trajectory), in either plot on the Plot tab, or in a Spatial UMAP. Hovering a point first rings the same object in the tab's other plots; **Clear selection** releases a selected object.
2. A segmentation panel appears below the plot with the title showing the islet name and subject info (case ID, disease status, age, sex)

> **macOS note (fixed Jun 2026):** clicking a point previously did nothing on macOS. Drill-down now works on all platforms through linked-plot pointer events. Tip: on the Plot tab, keep **Show individual points** on (the default) so there are per-islet points to click — aggregated summary points are not clickable.

### Panel Layout

- **Left sidebar**: Layer toggles (Single Cells, Peri Boundary, Structures), Color-by dropdown, Phenotype Palette, **Show peri cells (0–20 µm)** checkbox. When no cell data is available, shows a boundary legend instead.
- **Center**: Segmentation map with GeoJSON boundaries and optional single-cell overlay
- **Right sidebar**: Cell composition bar chart and cell count table (visible when Single Cells is enabled)

### Single Cells View

- **Color by**: the release's phenotype labels or available protein markers (viridis inferno continuous scale)
- **Show peri cells (0–20 µm)**: Toggle checkbox to include/exclude cells from the 20 μm expansion zone
  - Intra cells: filled circles
  - Peri cells: open circles (shape 1)
- **Summary panel**: Horizontal bar chart showing phenotype composition of the islet
- **Count table**: Intra vs peri cell counts by phenotype

### Data Source

The production spatial tables provide the selected object's cells. Their inventory is
release-specific. Fields include:
- X/Y centroid coordinates (μm, converted to pixel space for GeoJSON overlay)
- Phenotype label from the release's identity table
- Region (intra or peri)
- Cell/Nucleus area
- 31 protein marker expression values

### Availability

- Availability for a selected row depends on its identifier mapping and the released
  cell/geometry artifacts; no fixed row count establishes completeness.
- If cell data is unavailable for a clicked islet, the panel shows "Boundaries" mode with a message

---

## AI Assistant

Off in the current release. The module's description is in the
[Administration & Operations Guide](admin_guide.md).

---

## Data Pipeline, Administration & Troubleshooting

Rebuilding the app data, the full data lineage, deployment/operations, and troubleshooting (data loading, pipeline, deployment, and the macOS drill-down/Viewer fixes) live in the **[Administration & Operations Guide](admin_guide.md)**.

Quick pointers:
- **Rebuild app data**: follow [the generation README](../scripts/uniform/v33/generation/README.md) and [the v33 endocrine object call](v33_endocrine_object_call_20261207.md). Deployment follows [deploy/README.md](../deploy/README.md).
- **Local development**: `cd app/shiny_app && ISLET_RUNTIME_MODE=production ISLET_DATA_SCHEMA=5 ISLET_DATA_ROOT=<sealed release root> Rscript -e 'shiny::runApp(".", port = 7777)'`.
- **App won't load, missing filters, blank panels, or browser-specific issues**: see the admin guide's [Troubleshooting](admin_guide.md#troubleshooting) section.
