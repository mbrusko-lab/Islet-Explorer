> **Unreliable AI-derived record — pending owner review. Do not use as authority.**

# CLAUDE.md - Pipeline Scripts

Current release and state: [CLAUDE.md § Current state](../CLAUDE.md#current-state).

**Served pipeline.** Production `split-v33-prod-bd4db94dec53-9b9d8ebd` serves the v33 generation9 data (code `955321d`; runtime `split-runtime-20261207-v1`, image `sha256:919eafe3…`, export `output/v33-generation9-runtime-export`). The dev instance is stopped and masked (2026-12-09); its last release was `split-v33-dev-be0395ca0987-a3c48fe1`. The served data come from, in order: `scripts/uniform/v33/generation/run_generation.sh`, then `scripts/uniform/v33/generation/pseudotime/run_pseudotime.sh`, then `scripts/build_release_data.R --schema 5` ([generation README](uniform/v33/generation/README.md), [uniform README](uniform/README.md)). The balanced pseudotime producer is described at the end of this file. Everything else in this file builds the frozen 15-subject app, which has not been served since 2026-10-22 and is kept as a record.

The November component-v2 notes below (builds, counts, service snapshots) are historical (see the dated blockquotes).


> **2026-12-04 pseudotime:** the Trajectory tab shows the registered ND-referenced balanced score, method id `nd_reference_balanced_percentile`, built by `scripts/uniform/balanced_pseudotime.py` and checked by `scripts/uniform/reconstruct_balanced_pseudotime.R`. Both are described at the end of this file. The root-based diffusion fits described under "Subject Batch Correction & Pseudotime Modes", "compute_split_pseudotime.py" and "build_barlow_features.py" are superseded for the app's axis and stay as records.

> **Historical 2026-11-02 v1 workflow and build (historical):** read [the workflow guide](../docs/workflow_user_guide.md), [component build record](../docs/component_build_20261102.md), and [component comparison](../docs/v19_v20_component_comparison_20261102.md). HPG job `49141854`, source `b15f0fc`, assembled the selected component app: all 110,721 named v19 endocrine cells are preserved; the controlled DG update changes 351 Lymphatic-related labels and passes the unrelated-component invariance checks. All-20 Ki67 export QA passes. The build retains 8,629 unresolved endocrine cells and 2,472 boundary conflicts; the corrected-cell object audit fails on 953 populated objects (915 singles, 38 clusters, no islets), plus three single-membership anomalies. The complete 20-image QuPath project is `data/development/qupath-review-20261102-components-v1/project.qpproj`. Image `41e62a97…` matches `b15f0fc`. Production is authorized once actual data/release/runtime checks pass; the known DuckDB finding has a dated nonblocking window through 2026-11-10 UTC, not a permanent deployment hold. No service restart occurred. For future Lymphatic-only revisions, bind frozen calibration/context and run the automatic full-component audit; do not recalibrate all markers on changed structure context. Historical script descriptions below do not override these rules.

> **2026-10-15 owner directives:** subject 78 (HDL078 / HPAP-078) is removed from all analysis. `excluded_donors.csv` is the record and `excluded_donors.py` the guard: cohort loaders (`research/common.py`, `cohort_expansion/prepare_analysis.py`, `build_donor_metadata.py`) and the protein pipeline reject it, so the historical 21-subject `research/cohort-v1.csv` no longer loads. The served cohort is the v33 20-subject inventory `scripts/uniform/cohort.csv` (the `donor_receipts` in `READY.json`). All 20 subjects are to be reprocessed through one scripted workflow; see [the reprocessing plan](../docs/uniform_reprocessing_plan_20261015.md).

> **2026-10-03 owner decision:** the accepted reconstruction rules and all six subject boundaries are approved. Use Harmony on protein PCA, retain the uncorrected comparison, and preserve original source records. Exact historical typing/encoder recovery and scVI retraining are no longer prerequisites. See the [current implementation record](../docs/protein_expansion_20261003.md); earlier directions below are historical.

Pipeline scripts. The served data are built by the generation chain named in the header; the scripts below that chain build the frozen 15-subject app (not served since 2026-10-22).

## Restoration checkpoint — 2026-09-23

The original 15-subject builders and trajectory entry points have been restored
from `000e970`. Their restored defaults are for the frozen original lineage;
do not run them in place or apply them to candidate inputs. The research
pipeline below remains isolated and untrusted pending revision and evaluation.
The owner requires preservation of original IDs, physical geometry,
measurements, missingness and phenotype labels. A validated common 21-subject
trajectory, UMAP and Leiden refit may change derived outputs. See the current
phase-2 contract before any app integration.

## Historical owner correction — 2026-09-19, revised 2026-09-29

[Typing must precede endocrine-normalized trajectory features](../docs/trajectory_typing_reference_20260919.md).
The nine-marker enhancement recorded in
`research/cell_typing_requirements-v1.json` is deferred for the current expansion.
As of 2026-09-29 the original numeric gates were recovered, but the complete
phenotype rules and scVI encoder were unavailable, and the plan was to resolve
model projection versus a reviewed joint retrain. The 2026-10-03 owner decision
superseded that plan: the six additions use the accepted reconstruction rules
and Harmony on protein PCA, and `retrain_joint_scvi.py` is archived. Historical
schema 4 ran cell typing before composition and fitted trajectory from typed
counts; its outputs are not accepted for the restored app.

## Historical offline defaults — 2026-09-22 (superseded)

Current additions follow [phase 2](../docs/donor_expansion_phase2.md).
The historical 21-subject experiment is documented in [research/README.md](research/README.md).
The schema-4 path is `research/reprocess_candidate.py` followed by correction,
typing, composition, trajectory, `build_islet_embedding.py`, runtime
materialization, validation and finalization. Every builder requires explicit
input/output roots. Research runners require `--report-root` outside app data.
The historical local candidate was
`data/development/all-donor-20260922-trajectory-rank-v2`; preserve the native QuPath
project, source images, prior candidates and frozen release.
The fixed 0–1 reference rank is a display/binning artifact: raw pseudotime
orders observations, and exact ties are spread by SHA-256 of islet ID. Outcome
trajectory inference uses `pseudotime_raw`, where the ties remain intact.
The former ND/INS-root, disease-order validation and small/large refits are
archived under `archive/trajectory-pre-20260916/`. Preserve those historical
sources and frozen outputs; do not run their defaults against the new candidate.
Retained gates replace reconstruction of retired labels; unresolved outputs
remain unavailable. See [the delivery record](../docs/all_donor_delivery.md).

## Historical original-cohort methods

The following descriptions and commands document the frozen original pipeline;
their old parameters and entry-point arguments are not current defaults.

## Subject Batch Correction & Pseudotime Modes (Phase 17, Apr 2026)

*Pseudotime modes superseded for the app on 2026-12-04. Steps 5, 5b and 6 below describe root-based diffusion fits of the frozen original pipeline. The Trajectory tab shows the registered score of `scripts/uniform/balanced_pseudotime.py`, which has no root object. See "balanced_pseudotime.py (2026-12-04)" below.*

### scVI batch_key bug (root cause)

`single_cell_analysis/SCVI_CODEX_v2.ipynb` cell 16 set `categorical_covariate_keys=["Age", "Gender"]` but **never passed `batch_key="imageid"`**, despite comments claiming otherwise. Result: scVI's batch decoder was never activated and subject-specific technical variance (staining, antibody lot, imaging gain) leaked into `X_scVI_mean`. Symptoms: subject 6356 (ND, 18.8% of cells) formed a standalone Leiden cluster at every resolution (80–92% dominance); Cramer's V subject↔cluster ≈ 0.4 with AMI(subject) > AMI(status).

**Fix:** downstream Harmony correction (avoids scVI retrain on 2.6M cells). Two different θ values for two different goals.

### Step 8: Harmony for Leiden clustering (θ=2)

`scripts/reaggregate_islets.py` Step 8 applies `harmonypy.run_harmony` on `X_scVI_mean` with `batch=imageid`, `theta=2.0` before `sc.pp.neighbors`. Embedding stored as `obsm['X_scVI_harmony']`. Goal: subject-invariant islet cell-types. Post-fix metrics: Cramer's V dropped from 0.38 → 0.135, subject 6356's worst-cluster fraction 0.83 → 0.29, AMI(subject) 0.19 → 0.028. Status-orthogonality is fine/desired (clusters are cell-types, disease lives on pseudotime).

### Step 5: Trajectory pseudotime (Harmony θ=0.1 core, robust medoid root)

**The frozen app's `data/adata_ins_root.h5ad` (historical) (the file exists only in `/data/panc_CODEX/Islet-Explorer`, not in this checkout) was built with light Harmony (θ=0.1), not raw scVI.**
Measured from the file itself: `uns['neighbors']['params']` = `{use_rep: 'X_scVI_harmony_pt',
n_neighbors: 30, metric: 'cosine'}`. An earlier revision of this section claimed "raw
`X_scVI_mean` (no Harmony)" and `n_neighbors=15`; both were stale — never updated after θ=0.1
was adopted — and the numbers quoted below the old text belonged to the raw variant. The θ
sweep that drove the choice is recorded as a comment at `reaggregate_islets.py:124-134`; the
shipped values match its θ=0.1 row exactly.

Aab+ subject variance accepted as biology (Aab+ subjects exhibit a heterogeneous range of islet
types).

Previous procedure (2026-04): the paragraph was verified by reading the frozen app's `data/adata_ins_root.h5ad` (historical) in `/data/panc_CODEX/Islet-Explorer`, where the file exists:

```bash
python -c "import anndata as ad; a=ad.read_h5ad('<that file>'); print(a.uns['neighbors']['params'])"
```

**Robust root selection** (replaces single-islet `argmax(INS)` over ND): root = medoid of top-50 ND islets by INS in scVI space. Anchored by the center-of-mass of "healthy ND, INS-high" islets and naturally draws from multiple subjects. Current root: index 703, subject 6516, INS 0.663 (99.7th percentile).

### Step 5b: Combined-mode pseudotime (Harmony θ=0.1 + structures α=0.15)

Computes a SECOND pseudotime saved as `dpt_pseudotime_combined`. Input matrix: `[core_scVI(10) | peri_scVI(10) | α_struct · z(struct(16))]` = 36 dims. Structural block: (`prop`, `count`) × (Neural, Blood Vessel, Endothelial, Lymphatic) × (core, peri), z-scored, scaled by `ALPHA_STRUCT = 0.15`. Disease ordering breaks at α ≥ 0.20; α=0.15 is the largest weight preserving ND<Aab+<T1D ordering while strengthening immune/vascular marker correlations (CD3e, CD8a, CD31, CD34, PDPN). Light Harmony (θ=0.1) on the combined matrix; same medoid root as core mode.

### Step 6 validation thresholds

- INS Spearman r < −0.3
- GCG Spearman r > 0.1 (relaxed from 0.2 — see the caveat below)
- ND<Aab+<T1D mean ordering
- Subject eta² within status: ≤ 0.15 for ND/T1D, **≤ 0.25 for Aab+** (relaxed because Aab+ subjects genuinely span heterogeneous islet types)
- 6533 included

**Measured on the shipped file** (not the stale figures this section used to carry — it
claimed INS −0.69 raw / −0.55 combined and GCG ~0.27):

| | core (`dpt_pseudotime`) | combined (`dpt_pseudotime_combined`) |
|---|---|---|
| INS Spearman | **−0.570** | −0.511 |
| GCG Spearman | **0.143** | **0.103** |
| SST Spearman | −0.206 | −0.225 |
| ND / Aab+ / T1D mean | 0.3040 / 0.3634 / 0.3883 | 0.2245 / 0.2619 / 0.2867 |

Core-vs-combined agreement is only Spearman ρ = **0.846** — the two modes are not
interchangeable.

⚠️ **The GCG gate is the weak one.** At r = 0.143 (core) and 0.103 (combined) it clears
only the *relaxed* 0.1 threshold and would **FAIL the original 0.2**. The relaxation is
justified solely by a comment at `reaggregate_islets.py:381-383` ("genuine shared effect is
r ≈ 0.14"); nothing independent backs that number. Combined mode sits 0.003 above the
threshold — and Step 6 never actually tests combined mode (it validates `dpt_pseudotime`
only), so that margin is unmonitored.

⚠️ **Step 6 is advisory and islet-level.** On failure it prints a warning and saves anyway,
and it aggregates islets rather than subjects — so the gate is itself pseudoreplicated. See
`app/shiny_app/docs/trajectory.md`.

### Important: don't claim "scVI is batch-corrected"

Old comments in `reaggregate_islets.py` and `islet_analysis/CLAUDE.md` claimed "scVI latent has subject-level variation corrected out (Age+Gender covariates bijectively map to subjects)". This is wrong — Age/Gender as `categorical_covariate_keys` don't activate batch correction; only `batch_key` does. Comments updated Apr 2026.

**Reconciling this with `data/DATA_PROVENANCE.md`.** That file reports a controlled retrain
experiment (`scripts/retrain_scvi_no_covariates.py`) showing the Age/Gender model *beats* a
no-covariate model on 4 of 5 subject-mixing metrics — subject η² 0.291 vs 0.405, PC0 pseudotime
gradient r = 0.712 vs 0.101. Read alongside this section that can look contradictory. It is
not. Both are true, and they answer different questions:

- **Do the Age/Gender covariates absorb *some* subject variance?** Yes — they are one-hot fed
  to the encoder/decoder and Age is a bijection to subject, so they demonstrably do. That is
  what the retrain experiment measured, and it is why removing them made things worse.
- **Is that the same thing as scVI batch correction?** **No.** scVI's batch decoder is
  activated only by `batch_key`, which was never passed. The residual subject structure that
  survived (subject 6356 as a standalone Leiden cluster at 80–92% dominance, Cramér's V ≈ 0.4)
  is what Phase 17's downstream Harmony exists to fix.

So: the covariates help and should stay; they are **not** batch correction; and the latent
feeding DPT is best described as *partially* subject-corrected by covariates plus explicitly
Harmony-corrected at θ=0.1 for the trajectory. Do not write "scVI is batch-corrected", and do
not write "the covariates do nothing".

## Pipeline Scripts & Notebooks

- `scripts/fix_tcell_subtypes.py` - Reclassifies CD4/CD8 T cells by marker gating (CD8a/CD4 >= 0.5); `--dry-run` flag for preview
- `scripts/reaggregate_islets.py` - Legacy entry point (frozen 15-subject app only; not the served pipeline): aggregation (min_cells=0) + trajectory + Leiden in one script
- `scripts/compute_neighborhood_metrics.py` - Computes per-islet peri-islet metrics from single-cell H5AD. Legacy outputs, present only in `/data/panc_CODEX/Islet-Explorer` (the served equivalents come from the v33 generation). Emits **three** files: `data/neighborhood_metrics.csv` (per-islet); `data/signed_distance_kde.csv` (per islet-associated cell: `signed_dist` + `case_id` + `is_immune`, feeds the subject-averaged Card C KDE); `data/cell_distance.csv` (ALL ~2.65M cells: `case_id, donor_status, cell_region, phenotype, signed_dist` + `{marker}_pos` int columns for ~16 lineage markers via `build_marker_positivity()` = scimap-rescaled X>0.5, the phenotyping gate; tissue-wide, feeds the Card C per-cell density + composition views incl. their phenotype/marker toggle)
- `scripts/extract_per_islet_cells.py` - Extracts per-islet cell CSVs for drill-down viewer
- `scripts/extract_per_donor_tissue.py` - Extracts per-subject tissue CSVs (ALL cells: core+peri+tissue) for Spatial tab scatter
- `scripts/build_h5ad_for_app.py` - Builds enriched H5AD (trajectory + groovy + neighborhood + Leiden)
- `scripts/build_master_excel.py` - Legacy: builds the frozen app's master workbook from groovy TSV exports (the workbook is `/data` only)
- `notebooks/scvi_qc_validation.ipynb` - Validates scVI batch correction (silhouette, LISI, UMAP)
- `notebooks/rebuild_trajectory.ipynb` - Regenerates trajectory from fixed pipeline (superseded by reaggregate_islets.py)
- `islet_analysis/fixed_islet_aggregation.py` - Legacy (module missing from this checkout; it exists only in `/data/panc_CODEX/Islet-Explorer/islet_analysis/`): core aggregation module (islet-level from single-cell, default min_cells=0)
- `scripts/uniform/balanced_pseudotime.py` - Current pseudotime producer (2026-12-04): the ND-referenced balanced score, its rebuild guards, the feature tests and the display graph. See "balanced_pseudotime.py (2026-12-04)" below
- `scripts/uniform/reconstruct_balanced_pseudotime.R` - Independent reconstruction of that score in base R, compared with the registered tables. See "reconstruct_balanced_pseudotime.R (2026-12-04)" below

## Python Environment

Pipeline scripts use the `scvi-env` conda environment:
```bash
conda activate scvi-env  # scanpy, anndata, scvi-tools, sklearn, scib-metrics, scipy, harmonypy
```

`harmonypy==0.2.0` is a downstream batch-correction dependency (added Apr 2026). One-time install: `pip install harmonypy` inside `scvi-env`.

## Running Pipeline Scripts

```bash
conda activate scvi-env

# Fix T cell subtypes in canonical H5AD (dry-run first, then apply)
python scripts/fix_tcell_subtypes.py --dry-run
python scripts/fix_tcell_subtypes.py

# Full rebuild from single-cell H5AD (aggregate + trajectory + Leiden, ~15 min)
python scripts/reaggregate_islets.py

# Compute neighborhood metrics (reads 2.6M-cell H5AD, ~3 min)
python scripts/compute_neighborhood_metrics.py

# Extract per-islet cell CSVs (reads 2.6M-cell H5AD, ~5 min)
python scripts/extract_per_islet_cells.py

# Extract per-donor tissue CSVs for Spatial tab scatter (~2 min, independent of islet filtering)
python scripts/extract_per_donor_tissue.py

# Build enriched H5AD (merges trajectory + groovy + neighborhood + Leiden)
python scripts/build_h5ad_for_app.py
```

## compute_split_pseudotime.py (Aug 2026)

*Superseded for the app's pseudotime on 2026-12-04. These columns are root-based fits of the frozen original cohort and the app does not show them. The current axis is one score over all object sizes; see `app/shiny_app/docs/trajectory.md` section 13.*

In August 2026 this script recomputed DPT **within** each cell-count stratum (`total_cells <= 10` / `> 10`) and wrote
`dpt_pseudotime_small` / `dpt_pseudotime_large` / `cell_count_stratum` back into
`data/adata_ins_root.h5ad` (historical) (`/data` only). It repeated `reaggregate_islets.py` Step 5 exactly, including re-deriving
the root inside each stratum, and left the shipped `dpt_pseudotime` bit-identical.

```bash
conda activate scvi-env
python scripts/compute_split_pseudotime.py            # --split 10 by default
```

**The two strata are independent diffusion maps and are NOT on a common scale.** See
`app/shiny_app/docs/trajectory.md` §10 for the measured results and the reasoning — read that
before quoting either column.

## build_barlow_features.py (Aug 2026)

*Superseded in part on 2026-12-04. The app no longer recomputes a diffusion map from a feature table and has no cell-count range for the trajectory. It shows registered values only. See "balanced_pseudotime.py (2026-12-04)" below.*

Builds `data/barlow_islet_features.csv` — the islet composition matrix for the **single reviewer
trajectory** adapted from Barlow et al. (eLife 2024;13:RP100535): per-islet cell-type counts for core and
the 20 µm peri band, divided by the islet's endocrine-cell count, log1p-transformed.

```bash
conda activate scvi-env
python scripts/build_barlow_features.py
```

Reads `islet_analysis/islets_core_fixed.h5ad` + `islets_peri_fixed.h5ad` (present only in `/data/panc_CODEX/Islet-Explorer`; joined on `islet_id` —
they are **not** in the same row order). The cell-count range is deliberately NOT baked in: the app
recomputes the diffusion map for the current lower and upper bounds. Barlow et al.'s >=10-cell
criterion motivates the default lower bound. See `app/shiny_app/docs/trajectory.md` §11.

## balanced_pseudotime.py (2026-12-04)

`scripts/uniform/balanced_pseudotime.py` builds the pseudotime the Trajectory tab shows, method id
`nd_reference_balanced_percentile`. It is an explicit score with fixed subject weights and fixed
feature weights. It has no graph and no root object. The score is a cross-sectional ordering;
chronology is unknown. The method, the registered measurements and the limits of the axis are in
`app/shiny_app/docs/trajectory.md` section 13. This section says how the script is run.

The registered ready file holds the sha256 of this script (`fit.producer_sha256`), and
registration compares it with the file. A change to the script needs a new fit, a new registration
and a new reconstruction run.

### Command line

```bash
python scripts/uniform/balanced_pseudotime.py \
  --features barlow_islet_features.csv --out <dir> \
  [--graph] [--draws 20000] [--simulations 1000] [--workers N]
```

| Option | Default | Meaning |
|---|---|---|
| `--features` | required | the feature table |
| `--out` | required | output directory; created when absent |
| `--graph` | off | also fit the display graph; needs scanpy |
| `--draws` | 20000 | subject relabellings; the reference is chosen again and everything is refitted each time |
| `--simulations` | 1000 | no-effect datasets |
| `--workers` | the CPU count minus 2, at least 1 and at most 16 | processes for the relabelling test and the simulation |

The current registered fit is the generation9 refit (`output/v33-generation9-balanced-955321d`, `analysis/fit/balanced_ready.json`): 1,876 objects from 19 subjects (subject 6563 has none). The 2026-12-04 fit ran in a pinned image without network, with `--graph` and 14 workers, and took
3 min 44 s (historical; `analysis/fit/run.log` in the work directory). The wrappers of that run, the
registration and the verification are work-directory scripts. `app/shiny_app/docs/trajectory.md`
section 13, "How to rebuild", lists them.

### Input

`barlow_islet_features.csv` of the v33 data root, one row per anatomical Islet or
EndocrineCluster. This is not the frozen cohort's `data/barlow_islet_features.csv` of
`build_barlow_features.py`. Column names keep `core` and `peri`; text for readers says intra and
peri (0–20 µm).

| Column | Use |
|---|---|
| `qupath_object_id` | object UUID; fixes the order of the objects and breaks ties |
| `case_id`, `donor_status` | subject and disease state (ND, Aab+ or T1D) |
| `object_class` | copied to the object table |
| `eligible_pair_current` | true for the eligible objects; the subject table counts them as `n_eligible_objects` |
| `n_endocrine_core` | typed intra endocrine cells; denominator of the endocrine inputs |
| `total_cells_core`, `total_cells_peri` | cells in intra and in peri (0–20 µm); their sum is the denominator of the immune inputs |
| `core_area_um2` | intra area, second coordinate of the size planes |
| `n_core_<class>`, `n_peri_<class>` | cell counts by class and region |

The fitted objects are the rows with `eligible_pair_current` true and `n_core_Beta cell` above 0,
sorted by `qupath_object_id`. There is no minimum cell count. The script refuses the table
(`ValueError`) when

- an object UUID repeats;
- a subject has more than one disease state, or a state other than ND, Aab+ and T1D;
- `n_endocrine_core` differs from the sum of the four endocrine classes;
- a fitted object has no endocrine cell, no peri cell or no positive finite intra area;
- no reference object exists, an immune denominator is empty, an object has no reference object of
  another subject to be compared with, or a half of the score does not vary.

### Output

Four files in `--out`. The three tables are written with 17 significant digits.

| File | Rows | Columns or keys |
|---|---|---|
| `balanced_object_scores.csv` | one per fitted object | `object_uuid`, `case_id`, `donor_status`, `object_class`, `n_endocrine`, `n_cells`, `area_um2`, `donor_weight`, the nine normal scores `z_beta` to `z_macrophage_gal3_neg`, `score_endocrine`, `score_immune`, `score`, `pseudotime`, `one_cell_shift`, `few_endocrine_cells`, `outside_nd_size_range`; with `--graph` also `paga_x`, `paga_y`, `paga_cluster` |
| `balanced_donors.csv` | one per subject | `n_objects`, `n_eligible_objects`, `retained_share`, median and quartiles of the pseudotime, medians of the score and of the two half-scores |
| `balanced_features.csv` | 30: seven applicable classes in three regions, then the nine inputs | the feature tests: `median_partial_r`, `n_donors`, `n_donors_same_sign`, `p_value`, `q_value`, `estimable`, `reason_not_estimable` |
| `balanced_ready.json` | | `method`, `passed`, `guards`, `settings`, the measurements, `display_graph`, and the sha256 of the feature table, of the script and of the three tables |

The ready file is written last, as `balanced_ready.pending`, and then renamed.

Registration copies these values into the workbook tables the app reads. `score` becomes
`pseudotime_raw` and `pseudotime` becomes `pseudotime_rank`.

### Guards and exit status

The script measures fourteen guards against `LIMITS`. The ready file repeats each limit under
`guards.<name>.rule` with the measured value. The limits were set after seeing the values of the
first fit. They guard rebuilds only. The registered values are in
`app/shiny_app/docs/trajectory.md` section 13, "Rebuild guards" (December 4), and section 14
(December 7). The two size-class guards take the mean pseudotime of the no-effect simulation in the
`SIZE_CLASSES` of typed intra endocrine cells: 2, 3–5, 6–10, 11–30, 31–100 and more than 100. The
class of one cell was dropped on 2026-12-07 (owner): no Islet or EndocrineCluster holds one
QC-passing endocrine cell.

| Guard | Limit | Measured on |
|---|---:|---|
| `leave_one_donor_out_min_spearman` | ≥ 0.98 | refits with one subject left out |
| `leave_one_donor_out_max_object_change` | ≤ 0.20 | the same refits |
| `leave_one_donor_out_max_p95_change` | ≤ 0.08 | the same refits |
| `leave_one_input_out_min_spearman` | ≥ 0.90 | the score with one input left out |
| `largest_input_share` | ≤ 0.25 | the inputs' shares of the score variance |
| `reference_donor_size_spearman_abs_mean` | ≤ 0.10 | score against endocrine cell count inside each ND subject |
| `no_effect_rejection_rate` | ≤ 0.08 | the no-effect simulation |
| `no_effect_status_median_min` | ≥ 0.47 | the same simulation |
| `no_effect_status_median_max` | ≤ 0.53 | the same simulation |
| `no_effect_size_class_min` | ≥ 0.45 | the same simulation |
| `no_effect_size_class_max` | ≤ 0.55 | the same simulation |
| `variant_min_spearman` | ≥ 0.95 | refits of nine setting variants |
| `tail_min_donors` | ≥ 5 | the objects with pseudotime 0.05 or below, and 0.95 or above |
| `tail_max_donor_share` | ≤ 0.50 | the same tails |

The files are written before the guards are reported.

| Exit status | Case | Files |
|---:|---|---|
| 0 | every guard is inside its limit; the last line printed is `guards passed` | written; `passed` is true |
| 1 | a guard is outside its limit; the last line printed is `GUARDS OUTSIDE THEIR LIMITS:` with the guard names | written; `passed` is false |
| 1 | the table is refused (`ValueError` with a traceback) | none written; files of an earlier run in `--out` stay as they were |
| 2 | a required option is missing or an option is unknown | none written |

Progress lines of a run with `--graph`: `fitted <n> objects from <d> subjects; <r> reference
objects`, `leave-one-out refits done`, `setting variants done`, `no-effect simulation done`,
`relabelling test done`, `display graph done: <k> clusters`.

### Determinism

- The score, the pseudotime, the flags, the one-cell shift, the feature tests, the leave-one-out
  refits and the setting variants use no random numbers.
- Rank statistics between subjects (Kruskal-Wallis H, the status-order Spearman, the exact
  Mann-Whitney tests) use the subject medians rounded to the score's `DECIMALS` = 9 (`ranked()`), so
  medians equal at the score's precision tie (2026-12-07). The reconstruction does the same.
- The relabelling test and the no-effect simulation use `SEED = 20261204`. Each splits its draws
  into `CHUNKS = 40` chunks with one seed stream per chunk
  (`np.random.SeedSequence([SEED, salt]).spawn(CHUNKS)`; salt 1 for the relabelling, salt 2 for
  the simulation). The chunks are fixed, so the random draws do not depend on `--workers`. The
  results are stacked in chunk order.
- Workers are forked processes (`get_context('fork')`). With `--workers 1` everything runs in the
  calling process.
- The display graph is fitted on one thread: numba is set to one thread and
  `threadpool_limits(1)` wraps the scanpy calls. Neighbours, Leiden and the layout each get
  `random_state = 0`. The registered run also set `OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS`,
  `MKL_NUM_THREADS` and `NUMBA_NUM_THREADS` to 1.
- The ready file records the versions of Python, numpy, pandas and scipy, and with `--graph`
  those of scanpy, anndata, igraph, leidenalg and fa2-modified.

## reconstruct_balanced_pseudotime.R (2026-12-04)

`scripts/uniform/reconstruct_balanced_pseudotime.R` recomputes the score from the feature table
with the written method and compares the result with the registered tables by object UUID and by
subject. It shares no code with the producer. It needs base R and jsonlite only.

```bash
Rscript scripts/uniform/reconstruct_balanced_pseudotime.R \
  --features barlow_islet_features.csv \
  --objects workbook_object_scores.csv \
  --donors workbook_donor_scores.csv \
  --ready workbook_ready.json \
  --out receipt.json [--model workbook_model.csv]
```

| | Quantities |
|---|---|
| Compared | the fitted objects, the nine normal scores, their ND means, the two half scales, the half-scores, the score, the pseudotime, the subject weights, the two flags, the subject table, the one-cell shift, the feature tests, the measurements and guards of the ready file that follow from the fit without random draws, and with `--model` the subject-level model table |
| Not compared | the display graph, the composition embedding, the unchanged tables, the subject metadata, and the measurements that rest on random draws or on other settings |

A numeric comparison passes when the largest absolute difference is at most `TOLERANCE`, 1e-9.
The script prints one line per comparison, marked `[pass]` or `[FAIL]`, then the list of what was
not compared, then `PASSED` or `FAILED` with the number of comparisons. The one-cell shift, the
feature tests, the measurements and the model table are reconstructed only when the comparisons
of the registration, the objects and the subjects all pass.

| Exit status | Case | Receipt |
|---:|---|---|
| 0 | every comparison passed | written |
| 1 | a comparison failed, or the method could not be applied | written |
| 2 | usage error | not written |

The receipt is a JSON file with `passed`, `tolerance`, `n_comparisons`, `n_failed`, `counts`,
`sections`, every comparison, the list of what was not compared, the sha256 of each input file and
of the script, and the R and jsonlite versions.
