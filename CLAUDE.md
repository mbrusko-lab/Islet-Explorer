# CLAUDE.md - Islet Explorer

This file provides guidance to Claude Code when working with this repository.

**2026-12-07 owner rule — endocrine object class (applies to every agent and tool):** "The object class for after cell qc is the same as before qc: these endocrine objects' cell counts are restricted to the four endocrine classes i.e. the singles rule is the same for clusters/islets in that the cell count are strictly endocrine for assigning object class." An endocrine object's class counts only its intra whole cells that pass cell QC (area ≥ 10 µm², inclusive; a missing nucleus is allowed) and are Beta, Alpha, Delta or CHGA+ hormone-negative, counted before the 5 µm edge inset. None: no class; the object keeps its UUID, outline and native class with disposition `no_qc_endocrine_cell` in the object call and the QuPath project, and is in no served count, density, denominator, graph, table or layer. One: Single. Two or more: Islet at a calibrated core area of at least 962 µm² (the whole core, QC-failed cells included), otherwise Cluster. Other intra cells stay intra cells but do not count toward the class. Owner, 2026-12-07 (paraphrased): a Cluster that becomes a Single must have a single-cell outline, and a Single cannot hold more than one cell. A Single whose outline holds other detections takes the whole-cell outline of its one qualifying endocrine cell, and the other detections are no longer its intra cells; every Single holds exactly one cell. Owner, 2026-12-07: an object cut by the acquisition edge is "a clear edge exclusion case", excluded from all counts and not served. Owner, 2026-12-08: "The edge rule refers to the edge of the image". An object is cut when the object itself reaches the edge of the image: its own outline comes within one native pixel of the 5 µm inset of the visible image field, or crosses it, or one of its cells crosses the inset (`scripts/uniform/v33/image_edge.py`). The visible field is the 2026-12-02 image-edge audit's, cut to where an image's channels hold valid data: on T1D_6563 the channels other than DAPI hold none along the bottom 22.65 µm and the right 7.55 µm of the audit's field (`scripts/uniform/v33/image_edge_corrections.json`, measured by `measure_valid_data.py`, applied by `correct_image_edge.py`). A cell outside the 5 µm inset of the field is not an analysis cell; the count denominators remain the reviewed Tissue areas. The classifier component it was split from does not matter; the 2026-12-02 audit's `corrected_core_complete` also failed objects whose component reached the edge, so it is not the edge rule. An edge-cut object is not reclassified: the scientific tables keep its served class, name, outline, cells and band, and the QuPath project (class "Excluded - acquisition edge") keeps its class, name, outline and cells but shows no band (owner, 2026-12-08: "there are still expansion objects on the edge"); as in the app, a cell displayed in that band takes the nearest counted band it belongs to, else the tissue. Its cells are whole cells and stay in the app's tissue tables, shown with served objects only; a cell inside a cut Islet or Cluster has no signed distance in the app's distance tables (inside a cut Islet, none to the Islets either), because its depth in an object the image does not hold whole is not measured. Objects without a qualifying cell are shown in QuPath as "Excluded - no QC-passing endocrine cell". Owner, 2026-12-08: "T1D_6533 Cluster_283 is one of the "halo" artifact objects that were excluded before". The objects the December 3 halo artifact review left for review at confirmed bright foci with no remaining hormone signal, or only a few pixels next to the focus, are staining artifacts (`scripts/uniform/v33/staining_artifact_objects.csv`: T1D_6533 Cluster_283, Aab_6549 Cluster_132, Aab_6505 Single_380): no class, disposition `staining_artifact`, handled like objects without a qualifying cell, and shown in QuPath as "Excluded - staining artifact". Owner, 2026-12-08: "There should be no islets or clusters without bands and vice versa" and "Objects should not have holes in them": every object shown or served as an Islet or Cluster has exactly one 20 µm band and every band belongs to such an object (Singles, objects without a class and, in the served and QuPath views, edge-cut objects have none), and no endocrine object outline has an interior hole; both are checked in every layer. Owner, 2026-12-09: "There is no such thing as a zero-area object so resolve logically. Fill these holes." The object call closes every counted core, Singles that keep their native outline included (`close_core` in `scripts/uniform/v33/object_geometry.py`): it removes rings without area, fills every interior ring (a hole the Tissue outline also has included), and fills a bay whose mouth closes on QuPath's 0.01-pixel display grid; it refuses a closure that joins parts, reaches another core or changes the object's image-edge reach, and cells inside the added area are reassociated. A Single given its cell's outline keeps that segmentation, which must already have none. The QuPath project shows objects without a class (no QC-passing cell, staining artifact, merged) and edge-cut objects with their outer shells only, a display fill; their scientific geometry is unchanged. The object call, the served geometry (`object_calls.apply_core_geometry`) and the QuPath apply and verify steps each refuse an object outline with an interior ring. No cell is retyped for this; an object whose class changes gets a new name, and UUIDs never change. `scripts/uniform/v33/endocrine_object_call.py` applies it, the generation (`scripts/uniform/v33/generation/`) checks it, and the release builder, the release validator and the app loader check every served object against it (`app/shiny_app/R/object_class_rule.R`). Any later change to a cell's type or QC reruns the object call. See `docs/v33_endocrine_object_call_20261207.md`.

Geometry decisions for the next candidate: merge connected groups linked by calibrated core gaps of 5 µm or less; use the rest of the 20 µm expansion for review only. Excluded objects are not automatic merge candidates. Retain the surviving UUID and the lineage of every absorbed UUID. Keep opening and closing unchanged. Measure an invagination inward from its mouth along actual pre-QC cell outlines; only the area deeper than the second segmentation may be filled. Preserve real band exclusions and keep edge-cut scientific cores unchanged; filling their rings is a QuPath display operation only, as for objects without a class. Report ambiguous cuts and assignment conflicts before downstream recompute.

Working rules (owner, 2026-12-07): write an owner rule into `CLAUDE.md` and `AGENTS.md` when it is given, so that it reaches every tool and session; when objects turn up whose cells contradict their class (for example a Cluster or Islet with zero or one qualifying cell), raise them with the owner instead of filing them under a new category. The owner reviews and approves changes to endocrine objects or their classes in the QuPath project before any dev or production release.

**2026-12-08 owner rules — labels:** "THERE IS NO VASCULAR CLASS" and "THE 82 VASCULAR CELLS CAN BE ADDED TO UNCLASSIFIED": the label holds only the 82 broad-vascular cells whose subtype is undetermined, so they count as unclassified like the Endocrine and Immune fallbacks. "ENDOCRINE IN PERI IS NOT A CELL TYPE, IT IS A SEPARATE MEASURE OF PROXIMITY TO OTHER ENDOCRINE OBJECTS": endocrine cells in the peri region measure proximity to other endocrine objects and are not a cell type, so the Plot composition card leaves them out of the peri and combined regions' cells and totals and reports them apart (`peri_endocrine_cells` in the hover and CSV); the peri Include set offers no endocrine categories (commit `bf01b3c`).

**2026-12-09 owner rules — wording and display:** "Everywhere the term donor is used, change it to subject." Reviewer-facing text says "subject": every label, title, help, hover, legend, message and CSV provenance header; internal identifiers (`donor_status`, the `Donor Status` data column, file names) keep their names. "there should never be a Vascular class anywhere in the app or analysis" (those 82 cells are Unclassified). Plot tab: objects are measured by area, not diameter (slider in whole µm²); no "Cells per object, intra" metric; microenvironment densities for intra + peri only (no peri-only or intra-only); help text pared down; Data and View controls compact. Trajectory: Y axis has no "Cell Type Fraction" option and ratio is the default; no clinical options on the PAGA plot ("All clinical options need to be removed") and no text banner on the PAGA card; 95% CI bands on and point size 3.7 by default (commit `9b9d8eb`; `app/shiny_app/CLAUDE.md` § "Owner display rules (2026-12-09)").

## Current state (verified 2026-12-09)

- **Production:** `split-v33-prod-bd4db94dec53-9b9d8ebd`, live since 2026-12-09 23:24 UTC. App `9b9d8eb`; data `v33-data-20261209-bd4db94dec53` (generation9, candidate `955321d`); runtime `split-runtime-20261207-v1` (image `sha256:919eafe3…`). URL https://islet-explorer.rc.ufl.edu/islet-explorer/ (UFRC proxy, Basic Auth). VM `pubmaigan1`, rootless Podman/Quadlet, `10.13.41.21:3838`.
- **Rollback:** `split-v33-prod-bd4db94dec53-f144c8f4` (same data).
- **Dev:** `islet-explorer-dev` stopped and masked since 2026-12-09. Last dev release `split-v33-dev-be0395ca0987-a3c48fe1`.
- **Data served:** 20 subjects, 8,277 objects (1,137 Islets / 2,577 Clusters / 4,563 Singles). The scientific tables hold 8,556, including 279 edge-cut objects that are not served. 3,525,894 cell outlines.
- **Trajectory:** 1,876 of 3,713 objects from 19 subjects (ND 1,081 / Aab+ 718 / T1D 77). Ratio Y axis by default.
- **Visible tabs:** Plot, Trajectory, Spatial, Viewer. Statistics and Inflammation are hidden. AI is off. The default palette is Bright (#3366CC / #FF6600 / #109618).
- **Release procedure:** split releases (`deploy/README.md` § Independent releases). The current release root is `/data/panc_CODEX/Islet-Explorer/output/v33_generation9_release_20261209/release/`, and its receipts are in `docs/evidence/` (Task B3).
- **Where things live:**
  - Code: this checkout (`main`).
  - v33 output trees and the release root: `/data/panc_CODEX/Islet-Explorer/output/` (older checkout at `a0dd936`).
  - Generation10 candidate (in progress): `output/v33-generation10-*`.
  - Archives: `/data/panc_CODEX/ARCHIVE/` (tar.zst, per-file SHA-256 manifests and `*.ARCHIVED.txt` tombstones).
- **Git:** `main` is local and not pushed; the public remote is named `Islet-Explorer`. Update this line after D-10.
- **Not recorded since early November:** the off-campus acceptance run, reviewer credential delivery, the VM reboot test, and RC83797 renewal after 2026-11-30.
- **History:** [docs/history/CLAUDE_history.md](docs/history/CLAUDE_history.md).

## Standing owner rules (2026-10)

> **2026-10-26 owner directive — inspect every image-derived geometry against the image (STANDING RULE, applies to every agent):** The five added donors' Tissue outlines (Aab_6090, ND_6232, T1D_6520, ND_6539, Aab_6558) were made by the `Tissue` pixel classifier in `1_Panc_Objects.groovy` (in the older checkout `/data/panc_CODEX/Islet-Explorer` only). Every pipeline since reused them unchanged, and no agent ever compared them with the image. ND_6232's outline covers 38 % of the DAPI tissue (the original 15: 91–97 %). Its cell density is about half that of the other donors, and 87 % of its endocrine objects touch the outline. 6539 and 6558 contain 3,525 and 2,821 holes smaller than 500 µm²; the original 15 have none. Cell detection, islet objects and structures run only inside Tissue, so v10 and every H1–H10 output carry these losses for the five additions. Rule from now on: **any geometry that gates data (Tissue outlines, segmentation, islet/structure objects, exclusion masks, edge rings) must be checked against the image itself, on every image, before it is used or accepted.** That check means (1) rendering the outline over the image (DAPI plus the relevant stain) whole-image and in zoomed tiles, and an agent actually looking at the renders; (2) a quantitative comparison with an image-derived reference and with the accepted cohort: coverage of DAPI tissue, part and hole counts, perimeter, cells per mm² of tissue, objects touching the outline; (3) reporting outliers to the owner before anything downstream runs. "Reused unchanged", "approved earlier", a log line that only reports areas and a passing pipeline are never substitutes for this check. Earlier outputs that skipped it are unverified, not accepted. Findings and overlay method: memory `additions-tissue-outlines-defective`.

> **2026-10-26 owner clarification and figure response — structural cell measurements:** The base analysis must retain centroid membership, cell-area containment and marker/highest-marker qualification, with passthrough measurements for cells within structures that retain another identity. The app's structural object-density/area display was chosen to avoid confusion between cell-type density and object density; it was not authorization to disable these base-analysis steps or discard their outputs. The upstream port preserves these inputs and diagnostics for all 20 donors, The requested figure recreation restores the eight vascular/neural/lymphatic cell panels offline using the established Senior-derived rule, Senior's structural-union containment fraction and the accepted edge-eligible cell universe, without changing the served app data or UI. Retain both cell measurements and structural object area/density for research, with passthrough fields separately defined. The three-structure rule has no SMA/arteriole cell class, so the SMA raster-area panels are explicitly identified as endpoint replacements. See the app-based plan for source fields and definitions.

> **2026-10-26 owner clarification — INS acquisition:** The owner states that the CODEX images were not acquired for quantitative comparison of INS signal. Do not use mean, median, summed, raw, corrected, standardized or normalized INS as a quantitative hypothesis endpoint unless a published precedent with applicable acquisition conditions is established. Cell identity, counts and spatial geometry remain available under the accepted typing workflow; this instruction does not reopen typing or require a pipeline rebuild. The literature review found a human-pancreas CODEX protein-intensity precedent (Iwasaki et al., JCI Insight 2026, PMID 42262869), but did not establish acquisition comparability for this dataset. The current H5 INS analyses, H6/H7 INS-response regressions and H10 tissue-INS follow-ups are therefore superseded as current endpoint choices; preserve their files as historical computations. H6 already includes a non-intensity Beta-density endpoint in the approved original plan. H7 can use Beta quantity/presence; H5's retained-cell hormone-content hypothesis has no equivalent count-only test. See `docs/ins_measurement_review_20261026.md` for the endpoint amendment. No biological result interpretation is authorized by this methodological correction.

> **2026-10-26 owner restriction — interpretation:** Do not interpret results or independently make calls on results unless the owner explicitly requests that interpretation or it is specified in an approved plan. Report measurements, statistical outputs, methods, and technical estimability without adding biological conclusions or recommendations. For the requested original-plan if–then audit, check execution against the written conditions; do not invent thresholds or assign branches that require judgment not defined by the approved plan. This restriction supersedes earlier invitations to add qualifications or suggested follow-ups. Continue the already authorized computations, figures, and Prism exports.

> **2026-10-26 owner approval — H6/H7/H10 and conditional interpretation:** The owner approved the recommended methods: H6 retains label permutations preserving endocrine composition and saved graph geometry before testing excess adjacency; H7 uses adjusted observed nerve–vessel proximity regression with the common INS-independent B3TUBB measurements; H10 uses nested ordinary log-C-peptide regressions and donor-held-out prediction error, with a proper censored-regression sensitivity retaining the below-detection observation. These choices supersede the pending-method notices in earlier output files; do not request the same approval again. The owner also requested an audit of the original hypothesis plan's if–then branches. Distinguish conditional associations from disease-state differences, and distinguish an inconclusive test from exclusion of a meaningful effect. No post hoc meaningful-effect threshold should be invented. Keep the original plan as a historical specification and record approved adaptations and branch coverage separately; practical follow-ups do not require rebuilding the served-data pipeline or new manual-review gates.

> **2026-10-26 owner clarification — comparisons and figures:** The primary H1–H4 comparisons are across disease states (ND, Aab+, T1D); pooled and within-state results provide supporting context. Compare disease states directly rather than inferring a difference from separate within-state significance tests. In figures, reserve “sections” for entire tissue sections; individual islets/clusters are endocrine objects. Use clear measured-outcome and group labels, omit hypothesis identifiers such as “H1” from plot titles, mark significant comparisons with asterisks, and put sample sizes, definitions, tests, and exact statistics in a separate manuscript-style figure legend. Do not foreground effects “per ten percentage points.” Distinguish regression coefficients from correlations; any correlation figure should use conventional correlation coefficients and familiar axes.

> **2026-10-25 owner direction — H1–H4:** Resume and complete hypothesis testing using the existing data and available computational tools. Use statistical methods, terminology, and plot types represented in `~/Documents/papers/` or this repository's `literature/` papers; ask the owner before introducing a method or plot type outside that reference set. Prefer familiar scientific presentation and concise results, followed by brief qualifications and suggested follow-ups. Do not make independent manual review or a new marker-positivity calibration a prerequisite when the existing repositories and computational methods provide a usable solution. Consult and use those tools, including the established Senior-derived methods, rather than repeatedly treating those issues as blockers. Preserve accepted cell identities/counting and the corrected acquisition-edge exclusions; do not rebuild the served-data pipeline for these analyses. This direction supersedes the hypothesis-testing pause below.

> **2026-10-15 owner directives:** (1) Donor HDL078, case 78 (labeled HPAP-078 in its acquisition and staging records), is removed completely from the app and all analysis. `scripts/excluded_donors.csv` is the record; cohort loaders, the protein pipeline, the release validator, the browser check and the app (`ISLET_EXCLUDED_DONORS`, which refuses a data root containing it) all reject it. (2) Data must come from a reproducible workflow. The phenotype-rule file and trained scVI model that produced the original cohort's labels and latent could not be located, so the five additions cannot be processed by the original method. The plan is to reprocess all 20 donors through the additions' scripted workflow. See the [directive record](docs/owner_directive_20261015.md) and the [reprocessing plan](docs/uniform_reprocessing_plan_20261015.md).

> **2026-10-19 owner decision:** the islet-level UMAPs and Leiden clusters are the endocrine composition (Beta, Alpha, Delta, CHGA+ hormone-negative shares of the core's endocrine cells) of the objects with ten or more core cells, with no donor correction (UMAP min_dist 3, spread 3, fitted on one thread, from v7, so points do not pile up); the Harmony protein embedding is kept in the H5AD for the record only. Harmony on donor removed much of the disease difference, and the original UMAP's disease separation was donor batch. Measurements and method: `scripts/uniform/README.md` (App root) and `scripts/uniform/composition_embedding.py`. Generation9 (current): the Leiden clusters and UMAP cover all 3,713 eligible Islet and Cluster objects, with a minimum of 1 intra cell.

## Project Overview

Interactive Shiny app for exploring pancreatic islet CODEX multiplexed imaging
data from 20 nPOD subjects (HPAP-078 was removed on 2026-10-15). Compares endocrine composition and the islet
microenvironment across ND, autoantibody-positive and T1D donors. Section-level
associations and arbitrary trajectory orientation do not establish progression.

## Sub-directory CLAUDE.md files

- `app/shiny_app/CLAUDE.md` — per-tab feature details (Drill-Down, Trajectory, Plot, AI Assistant) + conventions including the May 2026 font-standardization system
  - `app/shiny_app/docs/spatial.md` — Spatial Neighborhood Analysis deep reference (split out May 2026)
  - `app/shiny_app/docs/statistics.md` — Statistics Tab deep reference (split out May 2026; Jul 2026 correctness pass: min-cells no-op, p-value notation, emmeans d.f. fallback, AAb pseudoreplication, AUC decoupling; **Aug 2026 at the end: why the per-bin pairwise row could never reject — forced `exact=FALSE` on a 5-v-5 rank test plus a BH family of 15 — and the `status × diameter` interaction p, which was inflated ~11 orders of magnitude by a random-intercept-only error term — each companion term is now tested against its own unit of replication (split-plot)**). The tab itself is hidden as of Aug 2026 (`SHOW_STATISTICS_TAB`).
  - `app/shiny_app/docs/trajectory.md` — **Trajectory/pseudotime accuracy reference** (Aug 2026). **Section 13 (2026-12-04) is the method, the registered ND-referenced balanced pseudotime; the served registration is generation9, which has no section there yet; the earlier sections are historical.** Ground-truth measurements of the shipped H5AD, what the audit confirmed (donor η² = 2.05× status; ND vs Aab+ never separable), three refuted claims and two non-viable directions that keep being re-proposed, and the axis/CSV/H5AD-integrity defects that were fixed. **Read before quoting any trajectory parameter — `scripts/CLAUDE.md` was stale until Aug 2026.**
- `scripts/CLAUDE.md` — legacy pipeline scripts, batch correction, pseudotime modes (the served data come from `scripts/uniform/v33/generation/`)
- `islet_analysis/CLAUDE.md` — legacy Python analysis pipeline (phenotyping, aggregation, trajectory); the served data come from `scripts/uniform/v33/generation/`. Tracked via a `!` exception; the rest of `islet_analysis/` is ignored.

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
uniform 20-subject, which also carries `summary/embedding_metadata.json` into `prepared()`). Local development
points `ISLET_DATA_ROOT` at a sealed release root; the `load_master_auto()` H5AD and Excel fallback is legacy and its data files are absent from this checkout.
`prep_data()` consumes the same `list(markers, targets, comp, lgals3, phenotypes, donor_demographics, neighborhood)` structure from the release tables.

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

## Key Data Files

A served release (`ISLET_DATA_ROOT`, schema 5) holds summary Parquet tables, `spatial/tissue` Parquet, `cells/`, `geometry/<case>.gpkg` and the `workbook_*` tables, sealed by a manifest. The current data is `v33-data-20261209-bd4db94dec53` (generation9). The older checkout's `data/` tree (H5AD, per-islet CSVs, GeoJSON) is described in [the history](docs/history/CLAUDE_history.md).

## Data Pipeline

Served data come from `scripts/uniform/v33/generation/run_generation.sh`, then `pseudotime/run_pseudotime.sh`, then `scripts/build_release_data.R --schema 5`, then `deploy/release-artifacts.py seal-data` and `register-data` (see `scripts/uniform/v33/generation/README.md` and `deploy/README.md`). The earlier `reaggregate_islets.py` pipeline is described in [the history](docs/history/CLAUDE_history.md).

## Spatial / Statistics / Trajectory / AI tabs

Per-tab implementation details — Spatial Neighborhood Analysis (Phase 7), Single-Cell Drill-Down (Phase 8), Statistics Tab pseudoreplication fix (Phase 16), Cell-Count-Weighted Trajectory (Phase 12), Pseudotime Heatmap, AI Assistant (Phase 10) — live in `app/shiny_app/CLAUDE.md`.

## Important Conventions

- `ggplot2::coord_sf()` and `ggplot2::geom_sf()` - these are ggplot2 functions, NOT sf functions
- `PIXEL_SIZE_UM = 0.3774` - micrometers per pixel conversion constant
- UMAP "Selected Feature" uses continuous viridis (inferno) colormap scaled to data min/max
- Subject status colors: default palette Bright (ND #3366CC, Aab+ #FF6600, T1D #109618); Paul Tol is an option. Centralized in `00_globals.R` (`DONOR_COLORS`, palettes)
- Served phenotype labels come from the v33 vocabulary (`app/shiny_app/config/v33_cell_labels.json`, `public_cell_labels.R`). `data/phenotype_rules.csv` is only the UI reference (`00_globals.R`); it is not verified as the complete original typing method.
- **User-facing terminology**: Use "Sex" not "Gender" in all UI labels, plot titles, and methods text. The underlying data column remains `gender` for backwards compatibility.
- **Reviewer-facing wording**: "subject", not "donor" (owner, 2026-12-09); internal identifiers keep their names.
- **Subject metadata**: served subject metadata is `scripts/uniform/donor_metadata.csv` (20 rows, nPOD export via `scripts/build_donor_metadata.py --uniform-cohort`).
- **Log-scale with zeros**: Use `scales::pseudo_log_trans(base=10)` instead of `scale_y_log10()` -- zeros map to 0 (visible) instead of -Infinity (dropped)
- **Plot defaults**: Point size = 3.0, transparency = 0.4; Trajectory point size = 3.7 with the CI band on
- **Tab order (2026-10-21)**: Plot, Trajectory, Spatial, Viewer (the Viewer last, owner); the hidden Statistics and Inflammation tabs mount before the Viewer when enabled.
- **Frozen header and controls (2026-10-21; tab bar in the header row since 2026-10-26)**: the page header (logo, tab bar at its right, theme switch) sticks to the top of the scrolling main panel (`www/islet-theme.css`) and each tab's control panels just below it (`tab_controls()`, `.tab-controls` in `CONTROL_PANEL_CSS`; `www/sticky-layout.js` measures the two heights into CSS variables). A `tab_controls()` block must be a child of the tab's full-height container, or it has nowhere to stick.
- **Color theme (2026-10-18)**: dark by default (VS Code Dark Modern), light on request; inline styles use the `--islet-*` CSS variables, plots follow `input$app_theme`, downloads stay white (`islet_ggsave()`). See `app/shiny_app/CLAUDE.md` § "Color Theme".
- **Plot fonts & downloads**: Every plot uses `theme_islet()` (ggplot) and `plotly_islet_fonts()` + `plotly_islet_config()` (plotly) — single source of truth in `app/shiny_app/R/00_globals.R`. Base 16pt / titles 18pt / axes 14-16pt / legends 14-16pt / heatmap rows 12pt min. Plotly modebar PNG downloads ship 2800 × 1800 px (scale=2). ggplot `renderPlot` outputs that should be downloadable are refactored into a `reactive()` consumed by both `renderPlot` and a `downloadHandler` using `ggsave(..., width=10, height=7, dpi=300)` (heatmaps 12 × 8). See `app/shiny_app/CLAUDE.md` § "Plot Fonts & Publication-Quality Downloads".
- **Phenotype marker rules in UI**: `data/phenotype_rules.csv` is parsed once at startup into `PHENOTYPE_RULES_CSV` in `00_globals.R`, with hierarchical composition (sub-phenotypes inherit parent constraints) and an alias map for the four PHENOTYPE_COLORS-vs-CSV naming mismatches (`CD8a Tcell` ↔ `CD8 T cell`, etc.). Surfaced via a global reference modal opened from each tab's Data controls "?" help popover (since 2026-10-17 all help text lives in "?" popovers, since 2026-10-20 one per card or control panel: `card_help()`, `card_title_help()`, `control_panel(help = )`; no inline hints, no drill-down rules list). The served labels come from the v33 vocabulary (`v33_cell_labels.json`, `public_cell_labels.R`); the broader modal is an audit reference, not the active-choice list. See `app/shiny_app/CLAUDE.md` § "Phenotype Rules — Marker Definitions in the UI".
- **Peri-islet data guard**: Always check `total_cells_peri > 0` before using peri metrics
- **Column name sanitization**: Phenotype names use `_` for spaces, `plus` for `+` in peri-islet columns
- **macOS plotly clicks & Viewer iframe (Jun 2026)**: `plotly_click` is suppressed on macOS — drill-down clicks go through the linked-plot pointer events (`www/trajectory-links.js`). The Viewer iframe is mounted once and its `src` updated in place via `session$sendCustomMessage` to avoid recreating the WebGL canvas (macOS WebRender flicker). Details + the `reactiveVal`-dedup gotcha in `app/shiny_app/CLAUDE.md`.

App-specific UI conventions (CSS overflow, font minimums, large-scatter rendering, palette syncing, reticulate bridge, synthetic-union rows, macOS click bridge & Viewer iframe persistence) live in `app/shiny_app/CLAUDE.md`.

## Deployment Architecture

- **Production URL** (current state: the `## Current state` section above): `https://islet-explorer.rc.ufl.edu/islet-explorer/`
- The UFRC high-availability proxy (`vpubweb.rc.ufl.edu`, a separate host) terminates HTTPS and Basic Auth and proxies to the VM's private address `10.13.41.21:3838` (`activate-release.sh --publish-address`; the loopback is only the default for smoke tests). UFRC's network filters that port (measured 2026-10-22: HPG login nodes reach the VM on port 22 only, campus not at all). The vhosts went live on 2026-10-23: the proxy mounts `/pubapps`, serves `/islet-explorer/{local_images,images,img_data}` itself from DocumentRoot symlinks into the active release (`--docroot`), and reads the project's `htpasswd` files (`deploy/README.md` § 4). The dev instance `islet-explorer-dev` has been stopped and masked since 2026-12-09 (owner: work only with production); production keeps 9 GiB.
- Rootless Podman/Quadlet runs one immutable, digest-pinned image; code, scientific data, and images are read-only.
- Releases are checksummed and atomically activated. Never update a live review round from a mutable branch or symlink.
- Dev server (`ISLET_DATA_ROOT=<sealed release root> Rscript -e 'shiny::runApp(".", port=7777)'`) is for local testing only

## Running the App

Reviewer service (Basic Auth at UFRC's proxy):
```
https://islet-explorer.rc.ufl.edu/islet-explorer/
```

The authoritative production procedure is `deploy/README.md`; provisioning inputs and
unresolved institutional gates are in `PUBAPPS_UFRC_HANDOFF.md`.

Development only:
```bash
cd app/shiny_app
ISLET_DATA_ROOT=<sealed release root> Rscript -e 'shiny::runApp(".", port = 7777)'
```

## Running Pipeline Scripts

The served data are generated by `scripts/uniform/v33/generation/run_generation.sh` and `pseudotime/run_pseudotime.sh`; see `scripts/uniform/v33/generation/README.md`. The earlier per-script rebuild (`reaggregate_islets.py`) is described in [the history](docs/history/CLAUDE_history.md).

## Analysis Pipeline

See `scripts/uniform/v33/generation/README.md` for the v33 generation, `docs/v33_endocrine_object_call_20261207.md` for the object call and `deploy/README.md` for releases.
See `islet_analysis/CLAUDE.md` for the legacy Python analysis pipeline (phenotyping, aggregation, trajectory).
See `data/DATA_PROVENANCE.md` for full data lineage documentation.
See `docs/user_guide.md` for end-user documentation.

## Handoffs & Archive

- `docs/handoff_20261102.md` — historical handoff (2026-11-02); its deployment state is superseded by the Current state section above.
- `docs/HANDOFF.md` — historical Jul/Aug 2026 development handoff. Its analysis-audit record remains useful,
  but its mutable nginx deployment notes are superseded by `deploy/README.md` and
  `PUBAPPS_UFRC_HANDOFF.md`.
- `archive/docs/HANDOFF_2026-07-25_shiny-correctness-pass.md` — superseded predecessor; retains the plotly
  in-plot text findings and the chromote selectize gotcha.
- `scripts/codex_phenocycler/docs/HANDOFF.md` — historical handoff for the Phenocycler port; the submodule was removed on 2026-12-08 and typing is now `scripts/uniform/typing` (see `archive/README.md`).
- `archive/README.md` — what was retired and why. Nothing there is loaded, sourced, or served; preserve the record when a document cites it.

## Cross-Session Knowledge

Cross-session development knowledge for this project lives in Claude's auto-memory (see `MEMORY.md`). The earlier `Skills_Registry/` submodule + `/advise` + `/retrospective` workflow was retired Apr 2026 in favor of the auto-memory mechanism.

## R Dependencies

shiny, shinyjs, plotly, ggplot2, dplyr, tidyr, readxl, sf, DBI, duckdb (1.5.2, Brotli-patched source build, `deploy/install-production-r-deps.R`), jsonlite, RColorBrewer, scales, httr2, stringr, lmerTest, lme4, emmeans, destiny, data.table `anndata` and `reticulate` are development-only.

## Python Dependencies (app venv)

The app's reticulate interpreter (`RETICULATE_PYTHON`, default
`~/.local/share/islet-explorer-py`) needs `anndata` for data loading. Since 2026-12-04 the
Trajectory tab reads the registered pseudotime and PAGA layout from the release and fits nothing;
`scanpy igraph leidenalg fa2-modified` are used only by the retired live engine
(`python/paga_pseudotime.py`) and by the display graph of `scripts/uniform/balanced_pseudotime.py`,
which runs in the pinned image.
