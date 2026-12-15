# Data Provenance — Islet Explorer

Current release and state: [README.md § Current state](../../README.md#current-state).

## Current lineage: v33 generation9 (served since 2026-12-09)

Production `split-v33-prod-bd4db94dec53-9b9d8ebd` serves data `v33-data-20261209-bd4db94dec53` (generation9, candidate `955321d`) with runtime `split-runtime-20261207-v1`. The dev instance is stopped and masked; its last release was `split-v33-dev-be0395ca0987-a3c48fe1`. The current release root is `/data/panc_CODEX/Islet-Explorer/output/v33_generation9_release_20261209/release/`; retained release records are under `docs/admin/release-records/`. Production loads the schema-5 release from the `ISLET_DATA_ROOT` manifest (`load_prepared_release`, `pubapp/R/data_loading.R`; `01_runtime_data_backend.R`).

Lineage, in order:

1. **v33 handoff**, approved 2026-12-02 (structures; `data/generation/uniform/v33/README.txt`).
2. **Cell eligibility**, 2026-12-02 ([current rule](../../docs/data-reference.md#edge-and-exclusion-rules)): area at least 10 µm² (inclusive), a missing nucleus allowed, a 5 µm inset from the image edge.
3. **v33 generation** (`data/generation/uniform/v33/generation/run_generation.sh`, [README](../generation/uniform/v33/generation/README.md)):
   - object call: an object is classed by its QC-passing endocrine intra cells against 962 µm² (owner, 2026-12-07; `data/generation/uniform/v33/endocrine_object_call.py`; [current rule](../../docs/data-reference.md#endocrine-object-class-rule-v33));
   - image edge handling;
   - generation8 geometry and merge lineage (`dc94d4f`, `49eff87`, `dc49da0`; gen8 `4b8cdc5`);
   - generation9 hole closure `close_core` (owner, 2026-12-09), commits `f78d30a` and `955321d`: 593 zero-area rings removed in 22 objects, 2,392 rings in 911 cores filled, 184 edge-cut rings preserved;
   - the 2026-12-08 label rules, released app-side in generation9 (`012f4ac`).
4. **Balanced pseudotime** (`data/generation/uniform/balanced_pseudotime.py`; `data/generation/uniform/v33/generation/pseudotime/run_pseudotime.sh`), refit on generation9 in `output/v33-generation9-balanced-955321d` (`analysis/fit/balanced_ready.json`).
5. **Release data**: `data/generation/build_release_data.R --schema 5`.

Candidate output: `output/v33-generation9-candidate-955321d` (`object_call/object_calls.json`); runtime export `output/v33-generation9-runtime-export`. A generation10 candidate is in progress (`output/v33-generation10-*`).

Counts. The scientific tables hold 8,556 objects (1,209 Islets / 2,688 Clusters / 4,659 Singles), including 279 edge-cut objects that are not served. The served counted classes are 1,137 Islets / 2,577 Clusters / 4,563 Singles, 8,277 objects (`totals.counted_classes` and `acquisition_edge_cut` in `object_calls.json`). There are 20 subjects and 3,525,894 cell outlines. The eligible pairs number 3,713, which is also the Leiden object count. The Trajectory axis covers 1,876 of the 3,713 objects from 19 subjects (ND 1,081 / Aab+ 718 / T1D 77).

Subject metadata of the served cohort is `data/generation/uniform/donor_metadata.csv` (20 rows); the cohort inventory is `data/generation/uniform/cohort.csv`.

## Historical lineage: frozen 15-subject app

Everything from here to the end records the frozen 15-subject app (2026-02 to 2026-10), which production has not served since 2026-10-22. The data files named below are not in this checkout; they exist only in `/data/panc_CODEX/Islet-Explorer`. Counts and file names are retained as recorded history.


**Historical first-component selection, 2026-11-02:** the owner selected frozen v19 endocrine calls,
with v19/v20 compared by component. Both roots share 3,199,606 eligible UUIDs and
the same Tissue/cell/endocrine geometry. The DG Lymphatic-only rerun unintentionally
changed shared calibration; corrected code now binds calibration independently
and verifies all markers and identities. Diagnostic replays are evidence, not
assembled app roots. The subsequent mixed-component build at `b15f0fc` completed
on HPG: 110,721 named v19 endocrine cells preserved, 351 Lymphatic-only label
changes, and all 20 subjects' exported Ki67/UUID/label associations verified.
It has not been released: 8,629 unresolved object-class labels, 2,472 component
boundary conflicts and the strict object-audit failures remain. The dated build
comparison is retained in prior Git revisions; use the [workflow guide](../../docs/workflow.md)
for current reproduction and validation.
Older lineage sections below are retained as historical records.

> **2026-10-15 owner directive:** subject 78 (HDL078 / HPAP-078) is removed from the app and all analysis (`data/generation/excluded_donors.csv`). Rows and counts below that include HPAP-078 describe historical staging. Original-file recovery details remain in prior Git revisions. <!-- owner decision, 2026-10-15 (historical) -->

The frozen app's lineage follows.

## Revised local candidate — 2026-09-17

`data/development/all-donor-20260917/` is a separate schema-3 revision of the
candidate below. Raw inputs/images are immutable hardlinks; derived files are
independent copies. Nine fitted trajectory artifacts remain byte-identical.
New count/evidence artifacts use all-subject parent-gate auditing independently
of archival labels. Unreviewed gates remain unvalidated and ratios unavailable.
The owner's QuPath review also identified suspect islet candidates: 348 HPAP
regions have no cells above exported hormone thresholds, including 143 in the
previous fit. The fit is now explicitly provisional pending identity review.
No review-project objects were modified. Exact analysis-region overlays and
raw-channel contact sheets are stored separately under `data/reviews/`.

Research results are copied without refitting into
`data/reports/all-donor-research/20260917/`, outside the runtime. The revised
manifest declares 13 artifacts and 164,147,382,976 runtime bytes; scientific
and UFRC acceptance remain false. The dated revision/hash record remains in
prior Git revisions; the factual build history below is the retained summary.

## All-subject candidate — completed local build 2026-09-16

The separate `data/development/all-donor-20260916/` candidate uses
`data/generation/research/cohort-v1.csv` (historical, not in this checkout) as its sole
21-subject input selection: seven ND, seven Aab-positive and seven T1D, including
HPAP-078 with HPAP provenance. It combines original raw H5AD marker means,
six corrected additions, geometry, structural masks, regional exports and
clinical metadata. The frozen `5809be4` release remains unchanged.

All 3,592,722 raw objects are retained; 201 wholly unmeasured objects remain
NaN and are explicitly excluded from marker-dependent analyses. New compartment
summaries cover 8,371 islets; 3,499 satisfy the fixed trajectory eligibility
criteria. The retired phenotype policy replaces the earlier goal of rebuilding
all 21 historical labels. Retained assignments require complete upstream-gate
validation; unresolved assignments and ratio denominators remain unavailable.

The new trajectory is fit offline from core/peri median `log1p` raw intensities,
excluding INS/GCG/SST/CHGA, clinical outcomes, phenotype features and old
embeddings. Disease labels and endocrine ratios cannot select or orient its
root. Its transformations, landmarks, root, graph, coordinates and validation
are saved under `trajectory/`. Prior disease-oriented code is archived under
`archive/trajectory-pre-20260916/`; no new scVI/Harmony fit defines this axis.

Schema-2 `manifest.json` records artifact/source SHA-256 hashes and the
21-image contract. The app uses these candidate files without fallback to
original-cohort artifacts. `research/` contains the registry, six provisional
primary estimates, four explicit unavailable tests and exploratory branches.
Raw inputs/images are locally hardlinked for space efficiency and must never
be modified. Production copies require 164,130,834,281 bytes for the declared
runtime. Scientific and UFRC acceptance remain false. Current source-to-release
validation and local operation are in the [workflow guide](../../docs/workflow.md).

## Expanded cohort preparation history — 2026-09-16

The candidate of 2026-09-16 targeted the original 15 subjects' images plus six selected
additions from the separate QuPath acquisition sources. The 6090/6539 source
mix-up has been reconciled against the raw channel folders:

| Addition | Inclusion rule |
|---|---|
| 6090 | Existing selected stack verified against all 36 original raw channel planes |
| 6232 | Include selected new acquisition |
| 6539 | Use the reconstructed stack from its distinct raw acquisition; preserve the old duplicate and its annotation separately |
| 6558 | Include `PAN-6558-AAb_test35_35p-LED.tif`; exclude the alternate `CX_PAN-6558` image |
| 6520 | Include 6520-01A; exclude 6520-01B |
| HPAP-078 | Include and retain HPAP provenance; normalize spreadsheet identifier `78.0` explicitly to this subject |

The corrected six viewer TIFFs total 46,877,746,573 bytes. All original-resolution
pixels and all five reduced pyramid levels were validated against each selected
source. Source and pixel signatures are distinct across the corrected inventory.
The preparation selected 20 nPOD images plus one HPAP image; the subsequent
local runtime is documented above. Stage images from the explicit corrected
inventory, not from the whole development image directory.

The restricted, Git-ignored candidate record at
`data/development/expanded-20260911/reports/image_conversion/` contains
`conversion_summary.json`, per-image reports, and the initial
`cohort_identity_audit.json`. Those original reports preserve the rejected source
selection. The corrected `reconciled_inventory.json` supersedes that selection
and checks current source/TIFF/sidecar hashes. The verified 6090 source hash is
`81b5a874aebc828b5c6c5925d79736b17497bf286e0aefcdf9cebedc9275c2f8`;
the reconstructed 6539 source hash is
`1866d5e8856dc096c1829e04b3622bc796cd9b81be4225bff12b864d4df1c69e`.
The 6539 processing source is
`data/development/expanded-20260911/recovery/sources/PAN-6539-ND test 34.tif`;
its corrected viewer is in `recovery/images/`. Its raw planes, acquisition
calibration, channel mapping and pixel checks are recorded in
`recovery/source_reconstruction_6539.json`. The old exclusion annotation was
drawn on duplicated 6090 pixels and was retained separately, not transferred
to a different acquisition. Corrected absolute paths and current counts remain
in the dated expansion record in prior Git revisions.

The `KRT8` workflow alias for 6520/HPAP-078 was checked against the existing
classifier convention for that acquisition panel. Its evidence is in
`reports/channel_mapping/krt8_workflow_alias_evidence.json`. Source and viewer
TIFF channel labels remain unchanged.

Use the established tissue/islet classification, boundary refinement,
InstanSeg cell segmentation, region assignment, measurement/export, and
pyramidal OME-TIFF/sidecar workflow. The approved InstanSeg model is **0.1.1**;
retain that version change and full-resolution segmentation review in the
candidate record. These are offline preparation steps and are not installed as
PubApps runtime services.

Cell-phenotyping provenance remains unresolved. The historical
`7571b6d:data/generation/phenotype_evaluator.py` note states that the original rules
producing shipped ECAD-positive/Structural labels were unavailable and that v2
was a reconstruction requiring biological review. The current
`data/metadata/phenotype_rules.csv` cannot generate all 21 labels in the shipped analysis.
This historical gap does not require reconstruction of retired labels. Audit
retained labels and validate their upstream gates before assigning certified
new-cell phenotypes. Existing segmentation, marker measurements, or viewer
conversion do not demonstrate equivalent phenotype assignment. Two subject-disjoint
transfer benchmarks failed their predeclared integration screen: 86.67% and
87.99% accuracy. Their feature transforms, sampling, per-class results and
limitations are retained; no new-cell phenotypes were assigned.

The earlier scVI/Age/Gender/Harmony trajectory proposal is superseded by the
fixed outcome-blind compartment-level method described above. New coordinates
have arbitrary orientation and are not numerically comparable with the former
INS-oriented axis. Preserve the frozen `5809be4` source, immutable release,
original measurements and reference results independently.

Preparation counts, raw measurement roundtrips, regional joins and calibration
are recorded in the candidate audits linked from the expansion status.
All six additions completed offline preparation: 943,068 cell objects, 942,867
fully measured objects, 201 unmeasured objects and 2,989 islet regions.
Measurement TSVs now retain Java double precision; the five earlier rounded
exports/imports are archived in `precision_revision_20260916/`. The raw H5AD
stores marker means as float32 and centroids as float64. Independent spatial
checks use unrounded centroids and QuPath's exact polygon boundary convention,
retaining overlapping memberships. Raw imports preserve wholly unmeasured
objects as flagged NaN rows for review;
the current candidate excludes them from marker analyses without dropping raw
objects. Retained-gate validation and immutable production source-to-release
acceptance remain pending; local hashes and capacity are recorded above.
All counts and validation outcomes in the
historical lineage below retain their original cohort and date; they are not
results for the expanded candidate. Keep HPAP-specific source and applicable
usage/disclosure terms distinct from the nPOD metadata lineage.

For explicit-cohort clinical metadata, `data/generation/build_donor_metadata.py` now
accepts `--cohort data/generation/cohort_expansion/cohort.csv` and `--donor-key` pointing
to the source CSV/XLSX with `Case ID`, `Donor Status`, `Age`, and `Gender`.
Supply a separate candidate `--output`; the original canonical CSV is protected
from this mode. Optional `--source` supplements only rows whose `donor_source`
is `nPOD`. HPAP-078 remains an HPAP subject with no nPOD lookup; absent extended
clinical values and unreported autoantibody results remain null. Subject-key and
nPOD source hashes, source cohort, normalized source identity, and
`inclusion_status` accompany the derived rows. Identity-held rows are retained
as held metadata in the original selection record. The separately verified
6090/6539 project uses `data/generation/cohort_expansion/cohort_recovered.csv`; original
cohort/checkpoint fingerprints are preserved. The reconciled inventory joins
those two recovered cases with the four original unambiguous additions.
As of 2026-09-16 the original command without `--cohort` retained its 15-subject defaults and schema.

Current source-preparation note (2026-09-08): the 5,214 H5AD observation count (historical)
below is distinct from the embedded QuPath/prepared-table universe. Canonical
preparation currently returns `core_area` 5,382 rows, `comp` 5,382 rows,
`targets_all` 48,438 rows, `markers_all` 64,584 rows, and `combined_pairs` 21
definitions. Historical pipeline/check counts below describe their named
artifacts. They do not establish parity for a new reviewer release; see
the retained [admin release records](../../docs/admin/release-records/production-activation-2026-12-09.json).

## Canonical H5AD Lineage

As built on 2026-02-23 (frozen app):

```
CODEX_scvi_BioCov_phenotyped_newDuctal.h5ad  (2.6M cells, CANONICAL single-cell)
  Location: single_cell_analysis/
  Contents: scVI single-cell CODEX data, 31 protein markers. NOTE: trained
            with categorical_covariate_keys=["Age","Gender"] but no batch_key,
            so X_scVI carries donor-specific technical variance. Downstream
            Harmony correction in reaggregate_islets.py (Steps 5b/8) handles
            this without retraining scVI.
  Key fields: .obsm['X_scVI'], .obs['phenotype'], .obs['imageid'], .obs['Donor Status']
  │
  ↓ data/generation/reaggregate_islets.py  (executed 2026-02-23)
  │   (region='separate', min_cells=0, require_paired=True → aggregate + trajectory + Leiden)
  │
islets_core_fixed.h5ad  (5,214 islets, core only) (historical)
  Location: islet_analysis/
  Contents: Aggregated islet-level data, proteins in .X, phenotype proportions in .obsm
  Key fields: .obsm['X_scVI_mean'], .obsm['phenotype_proportions'], .obs['donor_status']
  │
  ↓ (trajectory computed within reaggregate_islets.py)
  │   (neighbors n=30 cosine on X_scVI_harmony_pt, PAGA → UMAP, DPT with INS root)
  │
data/adata_ins_root.h5ad  (5,214 islets + pseudotime + UMAP) (historical)
  Location: data/
  Contents: Trajectory-annotated islet data
  Key fields: .obs['dpt_pseudotime'], .obsm['X_umap'], .obsm['X_diffmap']
  Validation: INS r=-0.570, GCG r=0.143, donor ordering PASS, 6533 PASS (191 islets)
  NOTE: measured from the file 2026-08-14. Earlier revisions of this block said
    "n=15" and "INS r=-0.601, GCG r=0.260" — both stale (they described a raw-scVI
    variant that is not what shipped). See the uniform pipeline notes in `data/generation/uniform/README.md`.
  │
  ↓ data/generation/build_h5ad_for_app.py  (executed 2026-02-23)
  │   (+ groovy TSV data + donor metadata + neighborhood + Leiden)
  │
data/islet_explorer.h5ad  (5,214 observation rows plus larger embedded QuPath tables, ~70 MB) (historical)
  Location: data/
  Contents: Complete app data — trajectory + groovy + donor + neighborhood + Leiden clustering
  Groovy data stored in .uns as column arrays (groovy_targets_*, groovy_markers_*, etc.)
  Neighborhood metrics stored in .obs (peri_prop_*, immune_*, enrich_z_*, min_dist_*)
  Leiden clustering stored in .obs (leiden_0.3, leiden_0.5, leiden_0.8, leiden_1.0, leiden_umap_1/2)
  Donor metadata derived from h5ad obs (not external donor key)
  │
  ↓ Shiny app loads via pubapp/R/data_loading.R
  │   (load_master_auto: H5AD → Excel fallback; frozen app only, production loads the schema-5 release manifest)
```

### Neighborhood Metrics Branch (Phase 7, 2026-02-19)

```
CODEX_scvi_BioCov_phenotyped_newDuctal.h5ad  (2.6M cells)
  + islets_core_fixed.h5ad  (qualified islet list)
  │
  ↓ data/generation/compute_neighborhood_metrics.py
  │   (Parent column parsing, peri-islet composition, immune metrics, enrichment z-scores, distances, per-cell signed-distance KDE table)
  │
data/neighborhood_metrics.csv  (5,214 rows × ~100 columns) (historical)
data/signed_distance_kde.csv   (~349K per-cell rows: signed_dist + case_id — Card C donor-averaged KDE)
data/cell_distance.csv         (~2.65M ALL-cell rows: signed_dist + phenotype — Card C per-cell density/composition)
  │   All 5,214 islets have peri-islet data (100% coverage with require_paired=True) (historical)
  │   Apr 2026: enrich_z_* and min_dist_* extended from 7-immune-subset to all
  │   20 phenotypes (drops "Unknown"). Aggregate immune ratios retained for
  │   compatibility but no longer surfaced in any UI selector.
  │
  ↓ Merged into islet_explorer.h5ad .obs by build_h5ad_for_app.py (step 4.5) (historical)
```

### Single-Cell Drill-Down Branch (Phase 8, 2026-02-19)

```
CODEX_scvi_BioCov_phenotyped_newDuctal.h5ad  (2.6M cells)
  + islets_core_fixed.h5ad  (qualified islet list)
  │
  ↓ data/generation/extract_per_islet_cells.py
  │   (core + peri cells, 37 columns: coords, phenotype, region, morphology, 31 markers)
  │
data/cells/*.csv  (5,214 files, ~203 MB total, ~66 cells/file avg) (historical)
  │
  ↓ Loaded by pubapp/R/drilldown_helpers.R → load_islet_cells()
```

### Per-Subject Tissue CSV Branch (Phase 9, 2026-02-20)

```
CODEX_scvi_BioCov_phenotyped_newDuctal.h5ad  (2.6M cells)
  │
  ↓ data/generation/extract_per_donor_tissue.py
  │   (ALL cells: core + peri + tissue, 5 columns: X/Y coords, phenotype, cell_region, islet_name)
  │
data/donors/*.csv  (15 files, ~78 MB total, ~177K cells/donor avg)
  │
  ↓ Loaded by pubapp/R/spatial_helpers.R → load_donor_tissue()
```

### Leiden Clustering Branch (Phase 9, 2026-02-20)

```
islets_core_fixed.h5ad  (5,214 islets) (historical)
  │
  ↓ Leiden clustering (4 resolutions: 0.3, 0.5, 0.8, 1.0) + UMAP
  │   (computed within data/generation/reaggregate_islets.py)
  │
islet_analysis/islets_core_clustered.h5ad
  │   Columns: leiden_0.3, leiden_0.5, leiden_0.8, leiden_1.0, X_umap (2D)
  │
  ↓ Merged into islet_explorer.h5ad .obs by build_h5ad_for_app.py (step 4.7) (historical)
```

## scVI Batch Correction — Covariate Selection (2026-02-23)

### Model Configuration
The canonical single-cell H5AD uses scVI (v1.4.0) with the following configuration:
- **Architecture**: n_latent=10, n_layers=2, n_hidden=128, dropout=0.1
- **Likelihood**: negative binomial (`gene_likelihood='nb'`, `dispersion='gene-batch'`)
- **Covariates**: `categorical_covariate_keys=["Age", "Gender"]` — NO `batch_key`
- **Training**: max_epochs=400, early_stopping patience=45, NVIDIA RTX 4000 Ada GPU

### Why Age/Gender Covariates?
Each of the 15 nPOD subjects has a unique Age value (float64 precision, e.g., 20.59 vs 20.70 vs 20.75). Combined with Gender, Age+Gender forms a perfect bijection to subject identity. This provides **partial subject correction** via the categorical covariate mechanism (one-hot encoded to encoder/decoder) without aggressively removing disease-associated biological signal.

> **Do not read this as "scVI is batch-corrected".** The covariates absorb *some* subject
> variance — the retrain experiment below proves it — but scVI's batch decoder is activated
> only by `batch_key`, which was never passed. Enough subject structure survived to make subject
> 6356 a standalone Leiden cluster (80–92% dominance, Cramér's V ≈ 0.4), which is exactly why
> Phase 17 added downstream Harmony. The original wording here also asserted that
> `batch_key=imageid` "would" remove disease signal because imageid is 1:1 with
> donor_status — that was never tested, only asserted, and it should not be cited as a
> finding. See `data/generation/uniform/README.md` for the full
> reconciliation.

### Validation: Covariate vs No-Covariate Comparison
A full retraining experiment (data/generation/retrain_scvi_no_covariates.py) compared the original model (with Age/Gender) against an identically-configured model without any covariates:

| Metric | Original (Age/Gender) | No Covariates | Better Model |
|--------|----------------------|---------------|--------------|
| R² imageid (subject variance) | 0.397 | 0.554 | Original (lower = less subject signal) |
| R² donor_status (biology) | 0.107 | 0.149 | No covariates (higher = more signal) |
| Excess subject eta² | 0.291 | 0.405 | Original (lower = less confounding) |
| Subject silhouette (cosine) | -0.041 | +0.250 | Original (near 0 = well-mixed) |
| k-NN same-subject enrichment | 8.4x | 11.9x | Original (lower = better mixing) |
| PC0 pseudotime gradient | Smooth (r=0.71) | Buried (r=0.10) | Original (biology drives PC0) |

**Conclusion**: The original model wins 4/5 key metrics. Removing covariates causes subject identity to dominate the latent space, burying the disease-progression signal. The small increase in biological R² (0.107→0.149) is offset by a much larger increase in subject confounding.

### Supporting Files
- `data/generation/retrain_scvi_no_covariates.py` — Retraining script (identical architecture, no covariates)
- `data/generation/plot_scvi_comparison.py` — 8-panel supplemental figure generator
- `data/generation/scvi_comparison_results/comparison_results.json` — All numeric results
- `data/generation/scvi_comparison_results/supplemental_scvi_comparison.png/.pdf` — Publication figure
- `data/generation/scvi_comparison_results/FigureGuide.txt` — Panel descriptions and suggested caption

### T Cell Subtype Fix & Pipeline Rebuild (Phase 17, 2026-03-24)

```
CODEX_scvi_BioCov_phenotyped_newDuctal.h5ad  (2.6M cells)
  │
  ↓ data/generation/fix_tcell_subtypes.py
  │   (Reclassifies T cell lineage: CD8a/CD4 gate=0.5, only 2 cells changed — both tissue background)
  │   (Backup: CODEX_scvi_BioCov_phenotyped_newDuctal.backup_20260324_124235.h5ad)
  │
  ↓ Full downstream pipeline rebuild:
  │   reaggregate_islets.py → compute_neighborhood_metrics.py
  │   extract_per_islet_cells.py → extract_per_donor_tissue.py
  │   build_h5ad_for_app.py
  │
data/islet_explorer.h5ad  (rebuilt, 60.1 MB) (historical)
```

Also fixed `phenotype_rules.csv` header marker names:
- `CD8` → `CD8a`, `HLA-DR` → `HLADR`, `Podoplanin` → `PDPN`
- These now match `adata.var_names` in the canonical H5AD

Trajectory validation: INS r=-0.628, GCG r=0.256, subject ordering PASS.
Leiden clustering: 5/8/12/15 clusters at resolutions 0.3/0.5/0.8/1.0.

## Data Sources

The sources below are recorded as of the 2026-02 to 2026-07 builds of the frozen app.

### Single-cell (canonical)
- **File**: `single_cell_analysis/CODEX_scvi_BioCov_phenotyped_newDuctal.h5ad`
- **Provenance**: scVI batch correction with Age/Gender categorical covariates (see covariate validation above), phenotyped with Rules1
- **Subjects**: the 2026-02 build had 15 nPOD subjects (ND, Aab+, T1D); the served cohort is 20 subjects
- **Markers**: 31 protein markers

### QuPath exports (groovy)
- **Location**: `panc_CODEX/results/groovy_exports/`
- **Types**: islet_targets, islet_markers, islet_composition, LGALS3
- **Per subject**: the 2026-02 build had 15 subjects × 4 types = 60 TSV files (historical)
- **Master Excel**: the 2026-02 build wrote `data/master_results.xlsx` (built by `data/generation/build_master_excel.py`) (historical)

### Subject metadata
- **Source**: Derived from h5ad obs (imageid → donor_status, age, gender, AAb flags)
- **Note**: `panc_CODEX/results/CODEX_Pancreas_Donors.xlsx` has a different subject cohort (not used)

### Segmentation boundaries
- **GeoJSON**: `data/json/*.geojson` (uncompressed, per-subject)
- **Compressed**: `data/gson/*.geojson.gz` (gzipped, per-subject)
- **Lookup**: `data/islet_spatial_lookup.csv` (centroid coordinates)

### Neighborhood metrics (Phase 7, updated Phase 11 / Apr 2026 systematic)
- **File**: the 2026-02 build wrote `data/neighborhood_metrics.csv` (5,214 rows, ~100 columns) (historical)
- **Provenance**: Computed from single-cell H5AD by `data/generation/compute_neighborhood_metrics.py`
- **Contents**: Peri-islet composition (21 phenotypes), immune infiltration (5 metrics), enrichment z-scores (20 types), distance metrics (per-phenotype `min_dist_*` + `min_dist_immune_mean`)
- **Coverage**: in the 2026-02 build all 5,214 islets had peri-islet data (100% with require_paired=True) (historical)

### Signed-distance KDE (Spatial Card C, Jul 2026)
- **File**: `data/signed_distance_kde.csv` (~349K rows: one per islet-associated cell)
- **Provenance**: Emitted by `data/generation/compute_neighborhood_metrics.py` alongside `neighborhood_metrics.csv` (regenerated in lockstep, so it can't drift from the current phenotyping)
- **Contents**: `phenotype` (safe-name), `case_id`, `donor_status`, `signed_dist` (QuPath `Dist to Closest Islet`; neg = inside core, pos = peri), `cell_region`, `is_immune`
- **Consumed by**: Spatial Card C KDE, which averages per-subject densities (equal subject weight) instead of pooling all cells — removing the pseudoreplication a single large subject (ND 6356) caused

### All-cells cell-distance (Spatial Card C per-cell views, Jul 2026)
- **File**: `data/cell_distance.csv` (~2.65M rows: one per cell — ALL cells, not just islet-associated)
- **Provenance**: Emitted by `data/generation/compute_neighborhood_metrics.py` alongside the other two outputs
- **Contents**: `case_id`, `donor_status`, `cell_region` (core/peri/tissue), `phenotype` (raw name), `signed_dist` (QuPath `Dist to Closest Islet`; −182 → +1131 µm), and `{marker}_pos` int columns for ~16 lineage markers (scimap-rescaled X>0.5 — the phenotyping gate — for the app's "Marker+" mode)
- **Consumed by**: Card C-right "Per-cell distance" view — symlog density + phenotype composition. Ported from Islet-Explorer-Senior; CODEX phenotypes only (no RESTORE marker positivity, no DuckDB)

### Per-islet cell data (Phase 8, updated Phase 11)
- **Directory**: the 2026-02 build wrote `data/cells/` (5,214 CSV files, ~203 MB) (historical)
- **Provenance**: Extracted from single-cell H5AD by `data/generation/extract_per_islet_cells.py`
- **Contents**: 37 cols per cell: X/Y centroids (µm), phenotype, core/peri region, Cell/Nucleus Area, 31 markers
- **Naming**: `{imageid}_Islet_{N}.csv` matches `combined_islet_id`

### Per-subject tissue data (Phase 9)
- **Directory**: `data/donors/` (15 CSV files, ~78 MB)
- **Provenance**: Extracted from single-cell H5AD by `data/generation/extract_per_donor_tissue.py`
- **Contents**: 5 cols: X_centroid, Y_centroid, phenotype, cell_region (core/peri/tissue), islet_name
- **Naming**: `{imageid}.csv` (e.g., `6505.csv`)
- **Coverage**: in the 2026-02 build all 15 subjects had core/peri/tissue cells. (historical)

### Leiden clustering (Phase 9)
- **Source**: `islet_analysis/islets_core_clustered.h5ad`
- **Provenance**: Leiden clustering on scVI embeddings at 4 resolutions
- **Contents**: leiden_0.3, leiden_0.5, leiden_0.8, leiden_1.0 (categorical cluster assignments) + X_umap (2D UMAP coordinates)
- **Merged into**: in the 2026-02 build, `islet_explorer.h5ad` .obs via `build_h5ad_for_app.py` step 4.7 (historical)

## Deprecated Files

| File | Status | Replacement |
|------|--------|-------------|
| `data/adata_ins_root.h5ad` (old) | Replaced | Rebuilt from fixed pipeline, 2026-02-17 (historical) |
| `islet_analysis/islets_codex_panc.h5ad` | Legacy | Use islets_core_fixed.h5ad |
| `islet_analysis/islets_codex_panc_all_islet_scvi.h5ad` | Legacy | Use islets_core_fixed.h5ad |
| `islet_analysis/islets_codex_panc_all_islet_scvi_anno.h5ad` | Legacy | Use islets_core_fixed.h5ad |

## Known Issues

### Old adata_ins_root.h5ad (pre-Phase 3, replaced 2026-02-17) (historical)
- Mixed morphology + protein features in .X (47 vars instead of 31)
- Used n_neighbors=5 (non-standard)
- Missing X_scVI_mean (no batch correction in embeddings)
- Missing phenotype_proportions
- 5,158 islets (included peri-islet, combined regions)
- Subject 6533 was missing (fixed Mar 2026 — Parent annotations patched)
- **Replaced by**: 1,015 islets, 31 protein vars, scVI embeddings (note: scVI training was not batch_key-aware; Apr 2026 added downstream Harmony)

### Duplicate files
- `islet_analysis/` files exist in both `panc_CODEX/` and `Islet-Explorer/`
- `annotations.tsv` exists in both `data/` and `islet_analysis/`
- Cleanup deferred to after pipeline validation

## Validation Criteria

### scVI QC (`notebooks/scvi_qc_validation.ipynb`) — executed 2026-02-17
- [PASS] Silhouette batch: PCA=-0.021, scVI=-0.068 (scVI better)
- [PASS] Silhouette cell-type: PCA=-0.077, scVI=-0.013 (preserved)
- [PASS] Batch LISI: PCA=2.73, scVI=8.07 (ideal=15)
- [PASS] Subject 6533 present (205K cells)

### Trajectory QC (`notebooks/rebuild_trajectory.ipynb`) — executed 2026-02-17 (949 islets, superseded)
- [PASS] INS vs pseudotime: r=-0.741 (threshold: r < -0.3)
- [PASS] GCG vs pseudotime: r=0.379 (threshold: r > 0.2)
- [PASS] Subject ordering: ND=0.491, Aab+=0.516, T1D=0.743
- [PASS] No subject dominance: max 38% in any quintile (threshold: <80%)
- [PASS] Subject 6533 included

### App QC — validated 2026-02-17
- [PASS] H5AD loads via load_master_auto() (17s)
- [PASS] prep_data() produces identical output from H5AD and Excel
- [PASS] ANOVA computes without errors
- [PASS] Trajectory H5AD: 1,015x31, UMAP + pseudotime + combined_islet_id
- [PASS] Excel fallback works when H5AD is removed

### Neighborhood QC (`data/generation/compute_neighborhood_metrics.py`) — executed 2026-02-19 (949 islets, superseded)
- [PASS] Output: 1,015 rows × 62 columns
- [PASS] 949 islets (93.5%) have peri-islet data (total_cells_peri > 0)
- [PASS] Biological signal: T1D immune_frac_peri (0.155) > Aab+ (0.106) > ND (0.069)
- [PASS] H5AD rebuild: 60 new .obs columns added, islet_explorer.h5ad = 47.6 MB (historical)
- [PASS] All R files parse cleanly, app loads without errors

### Single-Cell Drill-Down QC (`data/generation/extract_per_islet_cells.py`) — executed 2026-02-19 (949 islets, superseded)
- [PASS] Output: 949 CSV files, 180,019 total cells, 110.8 MB
- [PASS] Per-cell columns: 37 (X/Y, phenotype, region, morphology, 31 markers)
- [PASS] File naming matches combined_islet_id (e.g., `6505_Islet_284.csv`)
- [PASS] drilldown_helpers.R loads and caches CSV files correctly

### Phase 11: Full Pipeline Rebuild (min_cells=0) — executed 2026-02-23

#### Reaggregation (`data/generation/reaggregate_islets.py`)
- [PASS] Aggregation: 5,214 paired islets (from 5,126 core, 5,054 peri, 5,214 paired) (historical)
- [PASS] Trajectory: INS r=-0.591 (threshold: r < -0.3)
- [PASS] GCG correlation: r=0.308 (threshold: r > 0.2)
- [PASS] Subject ordering: ND=0.488, Aab+=0.506, T1D=0.571
- [PASS] Subject 6533: 191 islets (Parent annotations patched in canonical H5AD, Mar 2026)
- [PASS] Leiden clustering: 6/8/14/14 clusters at resolutions 0.3/0.5/0.8/1.0

#### Neighborhood metrics
- [PASS] Output: 5,214 rows × 62 columns (historical)
- [PASS] 100% peri-islet coverage (require_paired=True eliminates NaN)

#### Per-islet cell CSVs
- [PASS] Output: 5,214 files, 329,413 total cells, 203 MB (historical)
- [PASS] Avg 66 cells/islet (down from 190 due to inclusion of small islets)

#### App H5AD
- [PASS] islet_explorer.h5ad: 5,214 islets, 70 MB (historical)
- [PASS] All neighborhood, Leiden, and groovy data merged successfully

### Phase 17: Subject Batch Correction & Systematic Phenotype UI — executed 2026-04-25

Root-cause: `single_cell_analysis/SCVI_CODEX_v2.ipynb` cell 16 trained scVI without `batch_key="imageid"` (only Age/Gender as covariates). Subject-specific technical variance (especially subject 6356, ND, 18.8% of cells) leaked into `X_scVI_mean`, manifesting as subject-dominated Leiden clusters (Cramer's V ≈ 0.4, AMI(subject) > AMI(status)) and a noisy pseudotime within Aab+ status.

#### Reaggregation v2 (`data/generation/reaggregate_islets.py` Apr 2026 rebuild)
- [PASS] Step 5 (core pseudotime): medoid-of-top-50-ND root (idx=703, subject=6516, INS=0.663). **INS r=−0.570, GCG r=0.143** on the shipped file, built on `X_scVI_harmony_pt` (Harmony θ=0.1), n_neighbors=30. The figures previously recorded here — "raw scVI", INS −0.694, GCG 0.274 — described a raw-scVI variant that did not ship; re-measured 2026-08-14.
- [PASS] Step 5b (combined pseudotime): 36-d input [core scVI(10) | peri scVI(10) | α·z(struct(16))], α=0.15, Harmony θ=0.1 on imageid. INS r=−0.51, CD8a r=+0.225 (vs +0.190 core), CD3e r=+0.178 (vs +0.125 core), CD31 r=+0.131, CD34 r=+0.204, PDPN r=+0.073.
- [PASS] Step 6 validation: ND<Aab+<T1D ordering, eta²(subject|pt) per status — ND 0.033, Aab+ 0.090, T1D 0.024.
- [PASS] Step 8 (Leiden): Harmony θ=2 on imageid. Cramer's V subject↔cluster (leiden_0.5) 0.38 → 0.135; subject 6356 worst-cluster fraction 0.83 → 0.29; AMI(subject) 0.19 → 0.028; 0 clusters with ≥60% one subject.

#### Systematic neighborhood metrics (`data/generation/compute_neighborhood_metrics.py`)
- [PASS] `enrich_z_*` and `min_dist_*` now computed for all 20 phenotypes (drops "Unknown") — was 7-immune subset.
- [PASS] Output: 5,214 rows × ~100 columns. `IMMUNE_TYPES` constant retained for aggregate metrics only (immune_frac_*, immune_ratio, etc.). (historical)
- [PASS] Spatial tab Cards A/B/C selectors populate dynamically from `phenotype_options()` reactive — no more hand-curated immune subset.
- [PASS] Plot tab Composition selector: "Immune Metrics" option group removed.

## Subject clinical metadata (Jul 2026)

`data/metadata/donor_metadata.csv` — 15 rows, built by `data/generation/build_donor_metadata.py`.

**Source:** an nPOD "All-Download" export (`All-Download_From_nPOD_YYYY-MM-DD_HHMMSS.xlsx`, 741
subjects x 47 columns) kept in the repo root and **deliberately gitignored** (`*.xlsx`). It carries
free-text admission courses, clinical histories, medication lists and HLA types for every nPOD
subject; only 15 subjects and ~12 numeric/categorical fields were relevant in the Jul 2026 build, so only the derived CSV (historical)
was committed. Re-run the script against a fresh export to refresh.

**Case-ID mapping:** subject `112` is filed upstream as **`HDL112`** (89 nPOD subjects carry that
prefix). All other 14 match on the bare numeric ID. The script fails loudly if any subject is unresolved.

**Fields added over the H5AD's age + sex:** `t1d_duration_years` (nPOD `diabetes_hx_years`),
`BMI`, `HbA1c_percent`, `C_peptide_ng_mL` (+ `C_peptide_censored` — one subject is reported as
`<0.02`), the four AAb results as logicals, `n_aab`, and `age_group` (<13 / >=13).

**Two caveats recorded at build time:**

1. **Disease duration is a descriptor, not a regressor.** All five T1D subjects are recent-onset
   (0, 0, 0, 0.58, 0 years) and non-diabetic subjects have no value. There is no variance to model.
   It establishes cohort scope — no long-duration T1D subjects — and nothing more.
2. **One age discrepancy.** Subject 112 is 3.00 years in the H5AD and 3.72 in nPOD; the other 14
   match to the decimal. The H5AD `age` remains canonical for all modelling so existing results do
   not shift; `age_years_npod` is carried alongside and the Inflammation tab's subject table surfaces
   the mismatch. Both values fall under the <13 age-group cut, so binning is unaffected.

**Cross-check:** the H5AD and nPOD autoantibody flags agreed for all 15 subjects x 4 assays in the Jul 2026 build. (historical)
