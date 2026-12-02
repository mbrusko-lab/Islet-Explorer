# Facts, corrections and working rules (Panc_Floyd project, Oct 2025 – May 2026)

The project's facts changed as the pipeline was rebuilt, so every value here carries the date and chat it came from. "Current" means the repo on 2026-11-24 (`README.md`, `CLAUDE.md`); when a current value exists, use it.

## 1. Dataset and app facts over time

| Item | Early Mar 2026 (chat 57c1e9c9, from repo docs then) | Mid Mar – May 2026 (chats d0df3528, 822008a3, ce96cc38, 872838af) | Current (repo, Nov 2026) |
|---|---|---|---|
| Tissue source | nPOD (HPAP had been wrongly assumed and was corrected by Justin) | nPOD | nPOD |
| Donors | 15 (5 ND, 5 Aab+, 5 T1D) | 15; a 14-vs-15 discrepancy (user guide said 14) was flagged and never resolved in the project | 20-donor component build; 15-donor artifact frozen as historical; donor 78/HDL078 removed by owner directive 2026-10-15 |
| Cells | ~2.6 M segmented in QuPath | ~2.6 M | 3,199,606 eligible cells |
| Islet-level units | 1,015 islets (core ≥ 20 cells); 949 with neighbourhood metrics | 5,214 islets; 1–1,902 cells per islet, median 9 (Apr 2026) | 4,848 paired analysis objects + 5,227 Singles counted separately |
| Panel | 35 channels (`app/shiny_app/Channel_names`), 31 markers in the analysis matrix | same | same 35-channel file; Ki67 kept separate from the 31-marker embedding panel |
| Phenotypes | 21 categories (scimap rule-based) | 21 | `CLAUDE.md`: Rules1, 19 phenotypes, 15 markers; current typing is v27 |
| Regions | core, 20 µm peri-islet band, union | same | see `docs/workflow_user_guide.md` |
| App H5AD | `islet_explorer.h5ad`, ~48 MB | ~70 MB | Parquet release data read by embedded DuckDB (`R/01_runtime_data_backend.R`); H5AD kept as provenance |
| Trajectory | scVI latent, n_neighbors 15, cosine, PAGA-initialised UMAP, DPT rooted at an ND islet with high INS; r(INS, pseudotime) = −0.741 | DPT "rooted at insulin-high islets" / "the highest-INS islet in the dataset" (wording varied between chats) | see `app/shiny_app/docs/trajectory.md`, `docs/trajectory_pooled14_20261119.md` |
| Immune signal | mean immune_frac_peri ND 0.069, Aab+ 0.106, T1D 0.155 | same values used in drafts | recompute from current data before citing |
| Donor colours | ND #2ca02c, Aab+ #ffcc00, T1D #9467bd | ND #4477AA, Aab+ #CC6633, T1D #228833 (Paul Tol) | #4477AA / #CC6633 / #228833 as `DONOR_COLORS` in `00_globals.R` |
| Tabs | six modules described (Plot, Trajectory, Viewer, Statistics, Spatial, AI) | five tabs + AI panel (2026-03-25 count) | Plot, Trajectory, Spatial, Viewer; Statistics and Inflammation hidden unless enabled |
| Deployment | nginx :8080 → Shiny Server :3838 on 10.15.152.7 | same, branching confirmed (see §2, item 4) | PubApps: `https://islet-explorer.rc.ufl.edu/islet-explorer/` (authenticated), Apache + Podman container |

nPOD case IDs listed in the March 2026 code (group mapping never confirmed in the project): 112, 6356, 6479, 6516, 6548, 6450, 6505, 6521, 6538, 6549, 6533, 6534, 6550, 6551, 6563. Donor 6533 (T1D) was missing from early trajectory runs and was being added in March 2026. The donor IDs shown in the May 2026 "what is a factor" explanation (6228, 6267, …) were illustrative and should not be used.

Unresolved inconsistency: the March 2026 drafts disagree on the scVI batch variable — the 2026-03-06 v2 draft says donor group was the batch variable, while the full preprint draft says individual donor (`imageid`) was the batch variable with disease stage as a preserved biological covariate. Check the training notebooks before stating either.

## 2. Corrections log

Each correction came from Justin or from code/configuration he supplied. Later drafts in this archive already include most of them; the manuscripts' header notes list what remains.

1. **Data source (2026-03-06).** The first Nature Methods draft attributed the tissue to HPAP. Justin: tissue came from nPOD, and anything not known should be asked, not invented. Every later draft uses nPOD; the Feb–Mar research reports still say HPAP in places.
2. **Framework (2026-03-06).** Drafts described a Python Panel app. Justin: "There is no panel app anymore"; R Shiny is the production app. The December 2025 Panel evaluation and launch guide are therefore obsolete.
3. **Publication target (2026-03-06, restated 2026-03-17).** Not Nature Methods or Nature Communications: a preprint whose purpose is to establish priority. Journal format limits do not apply.
4. **Image-serving architecture (2026-03-17).** Claude first described nginx as a plain reverse proxy, then (turn 5) "corrected" the draft to a single nginx → Shiny Server path. Justin recalled that nginx was what made serving the large local OME-TIFFs work; his uploaded `islet-explorer.conf` and `viewer_helpers.R` proved a **branching** design (two location blocks; images served by nginx `alias` with `Accept-Ranges: bytes`). All nine affected manuscript passages were rewritten. Lesson: verify configuration files instead of inferring from descriptions.
5. **Primary statistical model (2026-03-25, confirmed 2026-05-18).** Drafts said `value ~ donor_status + islet_diam_um`; the code fits `lmerTest::lmer(value ~ donor_status + (1 | case_id_f))` with no diameter covariate. Diameter was used for binning and stratification. (A diameter-adjusted companion model was added later; see `02_statistics_and_methods.md`.)
6. **Tab count (2026-03-25).** Five tabs plus the AI panel, not four or six.
7. **Palette (between 2026-03-06 and 2026-03-17).** Green/yellow/purple was replaced by the colour-blind-safe Paul Tol set.
8. **Islet counts (Mar → Apr 2026).** 1,015 (≥ 20 core cells) became 5,214 islets; both appear in drafts, so check which era a number comes from.

## 3. Working rules Justin set during the project

These held across every chat and are worth keeping in Claude Code sessions:

- Manuscript text must match what the code actually does. When a fact is not in the code, data or docs, ask rather than fill it in; placeholders are acceptable, invented values are not.
- Read configuration and source files before describing architecture; do not infer it from prose descriptions.
- Do the work rather than handing it back: run the app or the analysis where possible instead of asking Justin to.
- Implementation hand-offs should be Claude Code–ready: exact file paths, function signatures, validation checkpoints, ordering and commit points.
- Refactors keep backward compatibility (feature flags such as the planned `USE_DUCKDB`), and preserve module boundaries, column names and the disease-group colours.
- Answers should be direct and grounded in the codebase, with no padding.
