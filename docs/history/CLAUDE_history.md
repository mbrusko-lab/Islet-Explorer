> **Unreliable AI-derived record — pending owner review. Do not use as authority.**

> **Historical record.** Sections moved verbatim from CLAUDE.md on 2026-12-10. Current state: [CLAUDE.md § Current state](../../CLAUDE.md#current-state).

## Current release and completed handoffs, 2026-11-04 (CLAUDE.md lines 9-47)

**Current release, 2026-11-04:** production serves
`pubapps-2026-11-ui-refresh-1659c9d` at
[the authenticated production URL](https://islet-explorer.rc.ufl.edu/islet-explorer/).
Its schema-5 data passed 25/25 parity checks, full host hashes and the container
schema check passed, and authenticated proxy acceptance passed 15/15. The
active image is `sha256:16c4979fff4d7e8d72befbaade013ce668153dc6161f938c8bc6a49a60e5ae24`
from source `1659c9d`; the exact binding is in the
[live receipt](../../docs/evidence/pubapps_live_20261104_ui_refresh.json). The
November 3 local preview is stopped. A designated off-campus acceptance run,
reviewer credential delivery and VM reboot test remain pending.

**Verified live release:** production serves the UI refresh above. Its data is
the schema-5 component build: source `67ee6c9` selected exact named v19
endocrine membership and isolated the permitted Lymphatic update. The release
producer commit is `1659c9d`; the parity-only validator is `7ffa7a1`. Read the
[live receipt](../../docs/evidence/pubapps_live_20261104_ui_refresh.json),
[release parity report](../../docs/evidence/release_parity_pubapps_ui_refresh_20261104.json),
[release-validation receipt](../../docs/evidence/component_release_validation_20261102.json),
and [workflow guide](../../docs/workflow_user_guide.md). The previous production
release is preserved as rollback state; earlier service snapshots below are
historical.

**Completed cross-repository handoff:** the final package at source `5b72a9b`
is delivered to workstation and HPG siblings. Senior / MultiPlex5000 verified
and read it, with recipient adaptation still unapplied. The
[delivery receipt](../../docs/evidence/component_resolution_agent_delivery_20261102.json)
records the acknowledgement, permanent HPG backing directory and adjacent
compact-inventory correction. Preserve the immutable package and its backing
directory; the authoritative inventory and live data already contain 20 TIFFs.
The November 4 incremental [PubApps refresh handoff](../../docs/evidence/pubapps_refresh_agent_handoff_20261104.json)
was checksummed on the workstation and HPG; Senior verified all package files,
the Git history and the attached parity/access reports. Recipient adaptation
remains unapplied.

**Completed production delegation:** “Resolve the decision and get the pubapp live”; “There shouldn't be many unclassified cells.” The exact v19 named endocrine membership is now the selected rule; do not ask that question again. Read [the current v2 build](../../docs/component_build_v2_20261102.md) and [resolution contract](../../docs/component_resolution_20261102.md). Only unresolved/boundary rows are reconsidered through existing non-endocrine rules; unsupported cases retain explicit Unclassified evidence. The object proof validates original classifier lineage and Single whole-cell association while preserving corrected-cell diagnostics and all geometry/memberships. The v2 app and QuPath builds are complete and checksum-verified. Production image/data packaging, parity, host verification and activation completed on November 4 and are bound in the live receipt. The separate strict-DuckDB dev fix remains live; production's dated remediation window ends November 10 UTC.

**Dated production direction, 2026-11-02:** the current build is intended for the live production PubApp once its actual data/release/runtime checks pass. The known DuckDB finding is nonblocking through the notice's **2026-11-10 UTC** patch deadline; develop/test our DuckDB fix separately for the dev PubApp. See [the dated release decision](../../docs/duckdb_remediation_window_20261102.md). This supersedes the earlier strict DuckDB hold and no-activation directions below. Historical failed reports remain unchanged; data checks and other security findings still apply.

**Separate dev security release is live:** `pubapps-2026-11-dev-duckdb-v1`, image `e704ac2a…`, source `378843e`, was verified at 2026-11-03 12:42 UTC. Its strict actual decoder/security gate passes without a deferral; access and browser checks pass 15/15 and 49/49. Read the [dev deployment receipt](../../docs/evidence/dev_duckdb_deployment_20261103.json) and [fix record](../../docs/dev_duckdb_fix_20261102.md). It remains unchanged; the display fixes are now in production, not dev.

## Historical November 2 build snapshots

The entries below preserve earlier v1 evidence and decisions. The v2 build and latest owner delegation above govern current work.

> **2026-11-02 completed v1 diagnostic:** [the component build record](../../docs/component_build_20261102.md) and [workflow guide](../../docs/workflow_user_guide.md) describe the fresh HPG control/candidate/app build at `b15f0fc`. All eight stages passed for 20 subjects and 3,199,606 cells, including Ki67 exports. The mixed-control→DG audit preserved all 110,721 named v19 endocrine calls and found 351 Lymphatic-only label changes, with zero unintended changes. The 20-image QuPath project is complete. Actual remaining data failures are 8,629 unresolved object-class labels, 2,472 component boundary conflicts, 953 objects with no positive eligible member under corrected-cell thresholds, and three Single membership anomalies. The exact-v19-membership versus additional-threshold-qualified-cell question remains pending. Do not invent cell identities or claim those failures are resolved.

> **2026-11-02 current security image:** matching image `41e62a97…` is built from `b15f0fc`; package scans have zero High/Critical findings, and dependency/rendering plus installed Shiny/R/static-image smoke tests pass. It passes the policy at `7941df1` under the owner's dated DuckDB remediation window through 2026-11-10 UTC. The original DuckDB decoder failure remains recorded. The image is offline and has not been exported, host-staged or activated. Both services remain stopped/masked because the current data checks fail. The older `2bbb928d…` image from `23bd2fd` is a separate staged artifact; its original strict report is historical. Develop the DuckDB fix separately for dev as directed in [the security decision](../../docs/duckdb_remediation_window_20261102.md).

> **Workflow and cross-repository handoff:** read [the complete workflow user guide](../../docs/workflow_user_guide.md) and [Senior/HPG/MultiPlex5000 change notice](../../docs/typing_change_notice_20261102.md). The earlier initial-v20 isolation replay (`a425c05`) passed with 352 Lymphatic-only changes and preserved 113,134 endocrine calls. It is distinct from the completed selected-v19 component build above. Generated bindings and audit outputs are ignored; compact evidence and grouped implementation commits are tracked. Recipient agents own ports into their active workspaces.

> **2026-11-02 latest owner direction — isolate all components from Lymphatic edits:** “The lymphatic changes should not have influenced the endocrine cell types”; “The lymphatic changes shouldn't have negatively affected anything else as well.” The controlled initial-v20→DG contrast found 715 changed labels, including 303 outside both Lymphatic footprints, from shared calibration/context dependencies. Follow the [component comparison and correction](../../docs/v19_v20_component_comparison_20261102.md). New structure-only runs must explicitly bind their calibration/context baseline and preserve unrelated identities; do not rerun the old all-marker driver on changed structures. V19 remains the selected endocrine source. A diagnostic isolation replay is not a mixed candidate or scientific acceptance.

> **2026-11-02 latest owner clarification — compare components:** “I meant use v19 for the endocrine cells since they were done properly. compare v19 with v20 to see which has the better of each component.” The earlier whole-v19 interpretation was too broad. **Do not switch the whole app to v19.** Compare matched cells, measurements, structures and review evidence for each component; preserve v19 endocrine as the owner's selected source while making remaining discrepancies explicit. [Component comparison](../../docs/v19_v20_component_comparison_20261102.md). The whole-v19 release at `190addc` was built/staged but never activated; it remains reference evidence. The main-tree historical-v19 release exception has been withdrawn. Dev last served v20; both PubApps services are now stopped and masked under the owner's [security direction](../../docs/container_security_20261102.md). The mixed candidate has now been assembled, but its actual endocrine consistency checks still fail; see the completed build record above.

> **2026-11-02 current endocrine discrepancy — read first:** [classifier-to-cell trace and fixes](../../docs/endocrine_classifier_discrepancy_20261102.md), then [the full v20 accuracy audit](../../docs/v20_accuracy_audit_20261102.md). Owner: "The classifier is trained with INS, GCG, SST, and CHGA so it cannot be possible for the endocrine objects to be negative. Resolve this discrepancy." All 20 original classifier masks replay exactly; 7,413 of 7,800 unresolved **cells** contain original above-threshold pixels. Whole-cell expansion with no minimum fallback overlap, different pixel/mean thresholds, median filtering and REDSEA explain why later corrected cell calls differ. All 1,468 islets have positive member cells; 910 singles and 38 clusters have no positive eligible member. New level checks stop on this inconsistency; release checks reject unresolved endocrine definitions. QuPath diagnostic hole filling and the immune-gradient omission of 50,625 `Hematopoietic CD45+` cells are fixed locally and verified. The earlier retype/exclude question is superseded: no such disposition follows from a negative corrected mean. **v20 remains scientifically unaccepted; production stays stopped; dev was subsequently stopped and both services masked during security remediation.** Read the report before any new data correction; do not force labels or copy pixel cutoffs into cell typing.

## 2026-10-26 owner continuation — app-based H1–H10 (CLAUDE.md line 67)

> **2026-10-26 owner continuation — app-based H1–H10:** Continue the hypotheses using saved app pseudotime, neighborhoods and clusters with corrected base measurements; show plots and statistics without interpreting results. Current execution is isolated under `output/app_hypotheses_20261026/`, with pre-fit endpoint specifications and current primary/secondary multiplicity families. The H5/H7 count-based amendments are implemented there; unchanged valid earlier fits may be reused after input checks. Preserve app representations, served data and historical outputs. Record original if–then execution without assigning biological branches.

## 2026-10-26 current direction — app-based hypotheses and figures (CLAUDE.md line 69)

> **2026-10-26 current direction — app-based hypotheses and figures:** Use the current 20-subject app's saved endocrine-composition UMAP/Leiden, exact runtime Barlow-style pseudotime, core/peri neighborhoods and physical tissue geometry alongside the corrected hypothesis measurements. Direct disease comparisons remain primary; quantitative CODEX INS endpoints are superseded under the acquisition clarification below. The [app-based hypothesis and figure plan](../../docs/app_based_hypothesis_plan_20261026.md) records the audited definitions, proposed count-based H5/H7 endpoint amendments, common plots and original if–then execution rules. Retain the established structure-qualified cell rules and available upstream diagnostics; cell percentages/densities, annotation-union area and passthrough measurements are separate endpoints. Preserve the original proposal and historical outputs. Recreate the requested reference-deck plots with current data and clearly labeled endpoint replacements; do not assign biological interpretations or branch judgments independently.

## 2026-10-23 owner direction — hypothesis testing paused (CLAUDE.md line 83)

> **2026-10-23 owner direction:** Hypothesis testing is paused while marker-based cell typing, binary state calls including proliferating, macrophage subtypes, mutually exclusive cell counting, and image-edge exclusion of truncated cells/objects are implemented and validated. The next-session prompt and implementation/acceptance plan are in [the typing and edge-exclusion handoff](../../docs/cell_typing_edge_exclusion_handoff_20261023.md). This records a new directive; writing the handoff does not change the accepted data root or apply the pipeline changes. Do not resume hypothesis testing automatically.

## 2026-10-15 owner directives (CLAUDE.md line 85)

> **2026-10-15 owner directives:** (1) Subject HDL078, case 78 (labeled HPAP-078 in its acquisition and staging records), is removed completely from the app and all analysis. `scripts/excluded_donors.csv` is the record; cohort loaders, the protein pipeline, the release validator, the browser check and the app (`ISLET_EXCLUDED_DONORS`, which refuses a data root containing it) all reject it. At the owner's direction the local app is offline until the reprocessed root is accepted: `islet-explorer-local.service` is stopped and disabled, and nginx's static `/islet-explorer/local_images/` route is closed by removing other-user access to `data/development/all-donor-20260920/images`. The last served root was the 20-subject `data/development/protein-expanded-20261015-v3/`. Subject 78's files stay on disk, unused. (2) Data must come from a reproducible workflow. The phenotype-rule file and trained scVI model that produced the original 15 subjects' labels and latent could not be located, so the five additions cannot be processed by the original method. The plan is to reprocess all 20 subjects through the additions' scripted workflow. See the [directive record](../../docs/owner_directive_20261015.md) and the [reprocessing plan](../../docs/uniform_reprocessing_plan_20261015.md). The 2026-10-03 decision below still governs the five remaining additions.

## 2026-10-22 owner decisions (CLAUDE.md line 87)

> **2026-10-22 owner decisions:** the reviewed test version is the live app (branch `spatial-review-20261020` merged into `main`; the live service serves the main tree on the uniform root `data/development/uniform-20donor-20261022-v10/`; the 2026-10-20 freeze and the test service are retired, the frozen worktree and tag `frozen-app-20261020` are kept for rollback). Every subject field comes from the nPOD export `All-Download_From_nPOD_2026-07-27_163844.xlsx` (`scripts/build_donor_metadata.py --uniform-cohort` -> `scripts/uniform/donor_metadata.csv`; `assemble_uniform.py --donor-metadata`), subject 112's age included (3.72, not 3.00). v10 differs from v9 only in that age and the subject table. A uniform root is released for PubApps under **data schema 5** (`scripts/build_release_data.R --schema 5`, runtime `ISLET_DATA_SCHEMA=5`; schema 1 is the frozen 15-subject contract, ids 2-4 the retired experiments): the schema-1 artifacts plus the root's own files and the H5AD's embedding records (`summary/embedding_metadata.json`). The release built from `d55680a` (`pubapps-2026-10-uniform-v10`, staged under `tmp/ufrc-release-20261022/`; image built on the workstation with Podman, Syft and Grype, no push) is the active release on the PubApps VM `pubmaigan1` (service account `maigan`, backend published on the VM's private address `10.13.41.21:3838` for UFRC's proxy, 9 GiB cap) since 2026-10-22, with a staging instance `islet-explorer-dev` on `10.13.41.21:3839` (4 GiB) beside it since 2026-10-23 for UFRC's `devislet-explorer.rc.ufl.edu` (deploy tooling `5bfde65`). UFRC's two vhosts with whole-site Basic Auth went live on 2026-10-23: the proxy serves the three image aliases itself from `prod/html` and `dev/html` symlinks into the active release (`activate-release.sh --docroot` keeps them with the release), and the project maintains the `htpasswd` files `prod/auth` and `dev/auth`; the reviewer credentials and the acceptance run from a non-UF network are pending. Since 2026-10-26 20:51 UTC production runs `pubapps-2026-10-uniform-v10-perf2` (commit `0b55429`: Plan A Levels 1-2, the tab bar in the header row, Clear selection in the Data controls, outlier controls hidden), promoted by the owner from the staging instance; `d55680a`'s release stays on the VM for rollback. See `deploy/README.md` § 1-4 and `docs/ufrc_readiness.md`. **Historical status at 2026-11-02 06:30 UTC:** both instances had been stopped at 21:31 UTC on 2026-10-26; production remained stopped, and dev had started the v20 release `pubapps-2026-11-uniform-v20` (`c974946`) at 06:07 UTC. Dev was subsequently stopped and both services masked. The completed builds and current release conditions are recorded at the top of this file; the in-house service remains inactive. See [the 2026-11-02 handoff](../../docs/handoff_20261102.md).

## 2026-10-03 owner decision (CLAUDE.md line 91)

> **2026-10-03 owner decision:** the accepted reconstruction rules and all six subject boundaries are approved. Use Harmony on protein PCA, retain the uncorrected comparison, and preserve original source records. Exact historical typing/encoder recovery and scVI retraining are no longer prerequisites. See the [current implementation record](../../docs/protein_expansion_20261003.md); earlier directions below are historical.

## Restoration checkpoint — 2026-09-23

The default app and original pipeline entry points are restored from `000e970`.
The owner requires exact preservation of the original 15 subjects and their
islet identities and values. Historical schema-4 records describe the isolated,
untrusted experiment, not the default app; they require revision and evaluation
before reuse under the phase-2 contract. Keep the original data artifacts
untouched and do not select the experimental schema-4 candidate by default.
Candidate-only app helpers/tests are quarantined under
`archive/schema4-before-restore-20260923/`. See the appended verification record
in `app/shiny_app/docs/trajectory.md`.

## Typing reference and revised owner direction — 2026-09-29 (historical)

*Superseded by the 2026-10-03 owner decision at the top of this file; kept as the record of the September 29 direction.*

Read [the typing/trajectory reference record](../../docs/trajectory_typing_reference_20260919.md)
before further phenotype or trajectory work. Cell typing must precede the
endocrine-normalized composition features used to fit trajectory. The owner now
directs the six additions to use the original phenotype and scVI methods. The
original numeric gates and input scale were recovered from the frozen H5AD;
the checked-in rule CSV fails a 21-label replay, and the original scVI encoder
weights remain missing. Recover and verify the complete rule chain, then either
locate the encoder or explicitly review a joint scVI retrain. The active UI
rules or QuPath labels are not proof of the original typing method. The
September 19 proposal to enhance phenotypes
with CHGA, CD45, VIM, LGALS3, CD44, PGP9.5, GAP43, CD35 and NaKATPase is deferred,
not an acceptance gate for this expansion. Preserve the frozen release.

## Subject-expansion contract — 2026-09-29 (historical)

*Superseded by the 2026-10-03 owner decision at the top of this file; kept as the record of the September 29 direction.*

[Phase 2](../../docs/donor_expansion_phase2.md) starts from the restored 15-subject app
and raw-only six-subject checkpoint. Preserve all original subject IDs, spatial
geometry, measured values, missingness and phenotype labels; apply the exact
original typing/scVI method and numeric gates to the additions. A common
21-subject trajectory, UMAP and Leiden refit may change those derived outputs for
the original subjects without changing their preserved source records. The owner
will visually review subject annotations. A simple development data root selected
with `ISLET_DATA_ROOT` needs no additional candidate-version or optional-loader
gate. As of 2026-09-29 no six-subject integration or common refit had been accepted
or completed; the 2026-10-03 protein expansion has since been built and accepted. The prior schema-4 geometry, typing and trajectory remain
experimental evidence. See the phase-2 document for checkpoint evidence and
remaining scientific dependencies.

## Performance: Reticulate Bridge Optimization (Mar 2026) (CLAUDE.md lines 214-220)

### Performance: Reticulate Bridge Optimization (Mar 2026)

**Critical**: `ad$uns[[key]]` crosses the Python-R bridge on EVERY call (~221ms each). With ~62 groovy columns × 3 sheets = ~186 calls, this took ~16s. Fix: cache `uns <- ad$uns` once (0.2s) then index the R list. `reconstruct_groovy_df_from_list(uns, sheet)` replaces per-key bridge crossings.

**Deferred loading**: `annotations.tsv` (72 MB, 576K rows) was loaded eagerly at startup but only serves as a fallback when `islet_spatial_lookup` doesn't have the islet (never happens). Now lazy-loaded via `.seg_lazy` environment on first fallback access.

Total startup: **~22s → ~3.5s**.

## Frozen 15-subject app data and pipeline (CLAUDE.md lines 254-316: Key Data Files, Data Pipeline)

## Key Data Files

- `data/islet_explorer.h5ad` - **Primary app data** (~70 MB, 5,214 islets, groovy + trajectory + subject + neighborhood + Leiden)
- `data/master_results.xlsx` - Aggregated islet-level data (composition, markers, targets) -- Excel fallback
- `data/adata_ins_root.h5ad` - Trajectory source (5,214 islets, 31 vars, UMAP, and legacy audited DPT columns)
  Also carries `dpt_pseudotime_small` / `dpt_pseudotime_large` (Aug 2026): DPT recomputed
  **within** each cell-count stratum (<=10 / >10 cells) by `scripts/compute_split_pseudotime.py`.
  Independent diffusion maps — **not on a common scale with each other or with the all-islet
  column**. See `app/shiny_app/docs/trajectory.md` §9-10, which also documents that pseudotime
  is computed on the 10-d scVI latent, NOT on the 31 markers.
- `data/neighborhood_metrics.csv` - Per-islet peri-islet metrics (5,214 rows, 62 columns)
- `data/barlow_islet_features.csv` - Islet composition matrix (5,214 x 42 log-normalized
  core+peri cell-type counts) for the reviewer trajectory; built by
  `scripts/build_barlow_features.py`, consumed live by `app/shiny_app/R/barlow_pseudotime.R`
- `data/cells/*.csv` - Per-islet single-cell CSVs for drill-down (~5,214 files, ~203 MB total)
- `data/donors/*.csv` - Per-subject tissue-wide cell CSVs for Spatial tab scatter (15 files, ~78 MB total)
- `data/islet_spatial_lookup.csv` - Centroid coordinates for segmentation viewer
- `data/json/*.geojson` / `data/gson/*.geojson.gz` - QuPath segmentation boundaries
- `data/donor_metadata.csv` - Per-subject nPOD clinical metadata (15 rows): T1D duration, BMI, HbA1c,
  C-peptide, AAb results, age group. Built by `scripts/build_donor_metadata.py` from an nPOD
  "All-Download" xlsx that is **deliberately gitignored** (741 subjects of free-text clinical
  narrative); only the derived CSV is committed. Subject `112` is filed under `HDL112` upstream.
- `data/DATA_PROVENANCE.md` - Documents canonical H5AD lineage and data sources

## Data Pipeline

### Canonical H5AD Lineage

```
single_cell_analysis/CODEX_scvi_BioCov_phenotyped_newDuctal.h5ad  (2.6M cells, 31 markers)
  |
  |-- scripts/reaggregate_islets.py  (one-stop: aggregate + trajectory + Leiden)
  |     -> islet_analysis/islets_core_fixed.h5ad  (5,214 islets, min_cells=0, require_paired=True)
  |     -> islet_analysis/islets_peri_fixed.h5ad   (5,214 peri-islet)
  |     -> islet_analysis/islets_merged_fixed.h5ad (5,214 paired core+peri)
  |     -> data/adata_ins_root.h5ad  (+ core + combined pseudotimes, UMAP, X_scVI_harmony_pt, X_scVI_combined_harmony_pt)
  |     -> islet_analysis/islets_core_clustered.h5ad  (+ Leiden at 4 resolutions, Harmony θ=2 on imageid)
  |
  |-- scripts/compute_neighborhood_metrics.py
  |     -> data/neighborhood_metrics.csv  (5,214 rows, ~100 cols — per-phenotype enrich_z and min_dist)
  |
  |-- scripts/extract_per_islet_cells.py
  |     -> data/cells/*.csv  (5,214 files, 37 cols: coords, phenotype, region, 31 markers)
  |
  |-- scripts/extract_per_donor_tissue.py
  |     -> data/donors/*.csv  (15 files, 5 cols: X/Y coords, phenotype, cell_region, islet_name)
  |
  +-- scripts/build_h5ad_for_app.py (trajectory + groovy + donor + neighborhood + Leiden)
        -> data/islet_explorer.h5ad  (all app data in one file, incl. leiden_* + leiden_umap_*)
```

Separately, `scripts/build_donor_metadata.py` derives `data/donor_metadata.csv` from an nPOD
"All-Download" spreadsheet (gitignored). `prep_data()` joins it onto `comp` / `targets_all` /
`markers_all`. **The join drops any column the target already has** — the H5AD and the nPOD sheet
both supply `AAb_GADA/IA2A/ZnT8A/mIAA`, and letting dplyr suffix them `.x`/`.y` silently turned the
Plot sidebar's AAb filter into a no-op (every lookup in this app is by exact column name, so a
collision disables a feature rather than erroring). The two sources agree on all 15 subjects x 4
assays, so keeping the existing column loses nothing.

`scripts/reaggregate_islets.py` replaces the manual notebook workflow (aggregation + trajectory + Leiden in one script). `islet_analysis/islets_core_clustered.h5ad` provides Leiden clustering (4 resolutions) + UMAP coords, merged by `build_h5ad_for_app.py` step 4.7.

See `scripts/CLAUDE.md` for per-script details, batch correction history, the audited legacy
H5AD pseudotimes, and the current composition-derived reviewer trajectory.

## Legacy conventions of the frozen 15-subject app (CLAUDE.md lines 329, 331-332, 340, 343)

- **Subject metadata**: Comes from `islets_core_fixed.h5ad` obs, NOT from `CODEX_Pancreas_Donors.xlsx` (different cohort)
- **H5AD obs index**: `islets_core_fixed.h5ad` index name is `islet_id` -- same as column, use `reset_index(drop=True)`
- **Case ID zero-padding**: GeoJSON files use `0112.geojson` (4-digit padded), data uses `112` (unpadded). `load_case_geojson()` and click handlers use `sprintf("%04d", ...)` fallback
- **`targets_all` carries per-islet cell counts** (Jul 2026; the Plot and Spatial "Min cells/islet" controls were removed 2026-10-17 — the endocrine-object classes select the objects — and the history below now applies only to the hidden Statistics tab): `prep_data()` joins `total_cells_core` / `total_cells_peri` from `comp` onto `targets_all`. Without them the "Min cells/islet" filter — guarded on those column names in both `mod_plot_server.R::raw_df_base()` and `mod_statistics_server.R::stats_run()` — *silently did nothing* in Microenvironment mode instead of erroring, while the exported CSV still reported the value the user set. Any new filter guarded on a column's presence must surface the skip (see `min_cells_applied`), never swallow it.
- **Single-cell Parent column**: `Islet_N` = core cells, `Islet_N_exp20um` = peri-islet cells

### app/shiny_app/CLAUDE.md owner wording retired 2026-12-10

Verbatim from `app/shiny_app/CLAUDE.md` at `baa1a05`:

- **Spatial UMAP colourings (owner, 2026-10-21)**: each Spatial UMAP has its own Color by (`umap_color_left`, default
  Leiden; `umap_color_right`, default band immune proportion), from `SPATIAL_UMAP_COLOR_CHOICES`
  (`mod_spatial_server.R`): Leiden cluster; disease state (subject status, number of autoantibodies); the subject and their
  age, age group, sex, BMI, HbA1c, C-peptide and T1D duration; the object's core or band immune proportion, diameter,
  core cell count (log10). From v10 (2026-10-22) also the nPOD subject fields (race/ethnicity, height, weight, BMI
  percentile, admission and peak glucose), which the Plot tab's "Against a subject clinical value" offers too when numeric.
  `spatial_umap_colour_choices()` drops columns a root lacks. Values without a value are gray: T1D duration is NA
  outside T1D (hover "no T1D"), and HbA1c is missing for 6090 and 6232 (nPOD records 0.0). The output
  ids stay `leiden_umap` / `spatial_umap_immune` (the browser checks name them).

- **Owner wording and filters (2026-10-26)**: the Spatial card "Immune cells and beta-cell content" names its two
  groups "Insulin-deficient Islets" and "Insulin-containing Islets" (`immune_by_beta_content()` levels; the card's
  CSV and tests use the same strings).
