# Ideas and open items (Panc_Floyd project), with status on 2026-11-24

Status was checked against the repo on 2026-11-24 by reading code and docs, not by running the app. "Not verified" means the repo did not settle the question either way.

## 1. Publication ideas (chat 57c1e9c9, 2026-03-06)

Three framings were proposed, balancing the app against T1D biology. Ideas 1 and 2 share the islet-click-to-image feature.

**Idea 1 — coordinated multi-view explorer with islet-level linking (methods/tool paper).** Claim: no published tool couples whole-slide multiplex viewing, islet-level metrics, live statistics and embeddings with links between them. Proposed features: bidirectional linking between scatter/UMAP points and the islet's location in Avivator; islet boundaries overlaid in the viewer and coloured by a metric; a focus panel per selected islet (composition, top markers, neighbourhood). Proposed biology: Aab+ islets that sit near T1D islets in UMAP space, as evidence of within-donor heterogeneity. *Status:* click-to-drill-down from Plot and Trajectory (QuPath boundaries plus a single-cell overlay) exists (`segmentation_helpers.R::select_islet_from_key`, `drilldown_helpers.R`, `www/trajectory-links.js`), and `selected_islet()` carries the centroid. Whether the Viewer pans and zooms Avivator to that islet was not verified; the project notes record that an attempt to add a "click on data to show the islet" visualisation had not succeeded, and the 2026-03-25 checklist listed click-to-islet as "partial". Viewer overlays coloured by metric are not present.

**Idea 2 — size-dependent remodelling of the islet microenvironment (biology paper).** Question: does islet size modulate the relation between immune markers and disease stage? Proposed: status × diameter interaction terms, a screening mode across all markers with a volcano or forest summary, and band-immune vs core-endocrine correlations as a function of size. Hypotheses: (a) small Aab+ islets carry disproportionate peri-islet infiltration; (b) the INS:GCG ratio falls faster in small islets; (c) band LGALS3 relates to immune density differently by size. *Status:* the interaction model now exists as `size_companion_models()` with per-donor random slopes (see `02_statistics_and_methods.md` §3), and its code comments report status × diameter p < 2e-16 for prop_Beta cell and Ins_any. A whole-panel screening mode does not exist. Hypotheses (a)–(c) were never tested in the project.

**Idea 3 — AI-augmented hypothesis generation (methods + AI paper).** Proposed: formal context injection (current filters, metric, statistics) into the Navigator assistant; a hypothesis log recording each AI-generated statement with the exact filter state, for users to accept, reject or refine; and a benchmark of AI interpretations against scenarios with known statistical outcomes (accuracy, hallucination rate, error types). *Status:* the AI assistant module exists; no hypothesis log or benchmark exists. The March 2026 project's own advice was to treat AI as a forward-looking feature rather than the core novelty claim.

**Outcome.** Justin chose a preprint to establish priority (2026-03-06), then a parallel Lymph Vizkit framing. Drafts are in [`manuscripts/`](manuscripts/).

## 2. Manuscript items that still need author input

Collected from the 2026-03-06 and 2026-03-17 drafts; not resolvable from the repo during the project:

1. nPOD case-ID-to-group mapping and donor demographics table (the README now documents the frozen 15-donor artifact and the 20-donor build — take values from there).
2. CODEX/PhenoCycler instrument, acquisition parameters, resolution and tile size.
3. Antibody clones, fluorophores and catalogue numbers for the panel table.
4. Results from systematic screening across features (count significant after BH, ranked list) — run with the mixed-model functions, not the March `lm` code.
5. A worked example of size-dependent effects for the figure (now best taken from `size_companion_models()` output).
6. Authors, affiliations, contributions; nPOD acknowledgment wording per nPOD's requirements; funding.
7. Repository URL (`github.com/smith6jt-cop/Islet-Explorer`), license (a `LICENSE` file is in the repo) and data-availability statement.
8. Disclosure of statistical limitations (random-intercept primary model, Gaussian approximation for proportions, per-feature ICC).

## 3. Generalisation — Lymph Vizkit (chat 57c1e9c9, 2026-03-06)

A file-by-file audit found the statistics engine, Avivator viewer and segmentation renderer 80–95 % domain-agnostic, and the data model, data loading and Python pipeline 60–90 % islet-specific. Three strategies were costed: re-skin for one new tissue (40–60 h), config-driven generalisation (Strategy B, 120–180 h, recommended) and a full plugin framework (250–400 h). Justin named the framework "Lymph Vizkit" and asked for a master plan plus phase files. *Status:* not started. Plan and assessment: [`plans/lymph_vizkit/`](plans/lymph_vizkit/). The applicable-structure table (glomeruli, crypts, follicles/germinal centres, liver lobules, bronchioles, thyroid follicles, tumour nests) is in `plans/lymph_vizkit/generalization_assessment_2026-03-06.md`.

## 4. Scaling to PhenoCycler and Xenium data (chat f71be0c9, 2026-04-06)

Diagnosed failure points: per-session memory (each Shiny process loads its own copy), single-threaded R blocking the UI during long computations, Plotly point limits (roughly 100–500 K points), and disk I/O for very large images. Proposed thresholds: about 100 K cells fully viable; 1–5 M with pre-aggregation; 10–50 M needs architecture changes; Xenium transcript-level data not viable in-session. *Status by layer:* data backend — done differently (one embedded DuckDB connection per R worker over read-only Parquet release artifacts, `R/01_runtime_data_backend.R`); OME-Zarr/MinIO — not adopted; WebGL rendering (rdeck/Vitessce), async computation (mirai + ExtendedTask) and scattermore — not present. Plan: [`plans/scaling_five_layer_2026-04-06.md`](plans/scaling_five_layer_2026-04-06.md). Later, PubApps-specific performance plans are in `docs/performance_plans_20261024.md`.

## 5. Image serving

OME-Zarr was the project's consistent recommendation for public serving and was not adopted; production uses OME-TIFF + offsets sidecars served by Apache aliases. The concrete next option is in [`03_image_serving_and_deployment.md`](03_image_serving_and_deployment.md) §5.

## 6. Smaller items raised in the project

- **AI assistant for public users** (2026-03-25 checklist): decide whether the UF Navigator key should serve external reviewers, be replaced, or the AI panel be disabled publicly. Not verified in the current release.
- **Donor 6533** (T1D) missing from early trajectory runs — being added in March 2026; superseded by the current trajectory builds (`docs/trajectory_pooled14_20261119.md`).
- **14 vs 15 donors** — the README now states 15 donors for the frozen artifact.
- **Normality testing at scale**: Shapiro–Wilk degrades above about 5,000 observations; the April plan suggested Anderson–Darling or defaulting to non-parametric tests above a threshold.
- **Figure 1a**: the SVG draft depicts the March 2026 nginx workstation; a version for the PubApps architecture (Apache aliases + Podman container) would be needed for any new manuscript.
