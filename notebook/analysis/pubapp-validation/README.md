# PubApp validation notebooks

Current release and state: [README.md § Current state](../../README.md#current-state).

Each notebook takes one group of PubApp outputs (tab, card or plot) and re-derives it from the files the app
serves. It draws the intermediate plots along the way and compares every number with what the app itself returns.
The notebooks do not import the app. The app's values come from small R exporters that run the app's own
reactives through `shiny::testServer` (see [App reference exports](#app-reference-exports)).

The notebooks report measurements, checks and statistics. They draw no biological conclusions.

## Target release

The default target is what the **production PubApp** serves (`production_activated.json` of the release root,
checked 2026-12-10). The development PubApp was stopped and masked on 2026-12-09; the notebooks work only with
production. Earlier targets (`split-v33-dev-844c1d31205a-f873ea09` and before) are historical. Generation10 is a
candidate under review and is not the default.

| | |
|---|---|
| release | `split-v33-prod-bd4db94dec53-9b9d8ebd` (rollback `split-v33-prod-bd4db94dec53-f144c8f4`) |
| app | commit `9b9d8eb`: the sealed app copy `split/apps/app-9b9d8ebd55a4/pubapp` of the release root |
| data | `v33-data-20261209-bd4db94dec53` (generation9): `split/releases/v33-source-20261209-bd4db94dec53/data` of the release root |
| release root | `/data/panc_CODEX/Islet-Explorer/output/v33_generation9_release_20261209/release/` |

The release root is the one parameter. `pubapp_common.py` reads it from `PUBAPP_RELEASE_ROOT` (default: the root
above) and takes the app copy and the data of the activated release from its `production_activated.json`
(`RELEASE_DIR`, `APP_DIR`, `DATA`, `APP`). To check another release, set only that variable:

```bash
export PUBAPP_RELEASE_ROOT=/data/panc_CODEX/Islet-Explorer/output/<release>/release
```

Notebook 00 confirms the release identity and the file hashes before the others rely on them.

## Notebooks

| notebook | PubApp output | checks* |
|---|---|---|
| `00_release_integrity` | the served files: release identity, manifest sha256, row counts, cross-table agreement on subjects, objects and cells; label rules | 36 |
| `10_trajectory_registered_axis` | Trajectory tab: workbook load checks, status line, *Pseudotime by subject*, feature-test line | 32 |
| `11_trajectory_scatter_strips` | Trajectory scatter (ratio and marker modes; there is no fraction mode), trend lines, status strips | 19 |
| `12_trajectory_umap_paga` | Trajectory composition UMAPs and the PAGA layout panels | 14 |
| `13_trajectory_marker_heatmap` | Trajectory multi-feature heatmap along pseudotime | 10 |
| `20_plot_measures` | Plot tab: every measure the Data controls offer, and the transforms behind them; structure objects CD34, CD31, PDPN and ColIV, intra + peri only | 24 (1 fails, see below) |
| `21_plot_card_types` | Plot tab: the eight plot types of a card, on the object area (µm²), and their statistics | 30 (1 fails, see below) |
| `22_plot_subject_cards` | Plot tab: Composition by subject, Endocrine objects per subject, Subject endpoints | 32 |
| `23_segmentation_drilldown` | Object panel: segmentation map with the four structure layers, single-cell drill-down, composition and counts | 11 |
| `30_spatial_tissue_scatter` | Spatial tab: tissue scatter (loader filter, object keys, foreground/background, Leiden colouring) | 18 |
| `31_spatial_umap_clusters` | Spatial tab: Islet-level UMAPs, cluster composition, cluster membership | 19 |
| `32_spatial_enrichment` | Spatial tab: phenotype composition & enrichment (cohort and own-tissue z, proportions, summaries, display limits) | 38 |
| `33_spatial_distance_profile` | Spatial tab: distance profile, density and composition views | 43 (1 fails, see below) |
| `50_subject_age` | Subject age: its sources, the age slider, age vs every per-subject quantity, subjects ≤ 4.22 y vs ≥ 14 y (Mann–Whitney, Kruskal–Wallis with Dunn's pairs, per-phenotype composition panels). p values are per endpoint and unadjusted, with effect sizes; BH over 12 distinct quantities is a sensitivity column only | 24 (1 fails, see below) |

\* Check counts and failures of the 2026-12-10 run against `split-v33-prod-bd4db94dec53-9b9d8ebd` (environment
`pubapp-validation`). There is no Viewer (image) notebook.

`notebook/balanced_pseudotime_walkthrough.ipynb` recomputes the served registered pseudotime step by step from the
same release root (`PUBAPP_RELEASE_ROOT`); 61 of 61 checks passed on 2026-12-10. Its Step 13 needs scanpy, igraph,
leidenalg and fa2-modified at the registered versions (`workbook_ready.json`, `display_graph.software`).

The notebooks follow the owner display rules: "subject", not "donor", in every displayed text (data columns keep
their names); only the established cell types of `config/v33_cell_labels.json` in cell-type displays and
comparisons (catch-all labels appear only as "Unclassified" in integrity tables, and in notebook 22 §3, which checks
the app's served unclassified % card); structure objects CD34, CD31, PDPN
and ColIV only (layers "CD34 sensitive", "Capillary", "Lymphatic", "Collagen IV"), with densities for intra + peri
only; object size as area (µm²); the Bright palette (ND #3366CC, Aab+ #FF6600, T1D #109618).

Compositions are drawn as one panel per category, each on its own y-scale, not as the app's stacked
bars, so categories with a small share stay readable (notebooks 12, 22, 31, 33 and 50; helpers
`panel_grid`, `donor_bars` and `status_legend` in `pubapp_common.py`). The checks compare the values
behind the app's stacked charts, not the drawings.

## Running

Create the Python environment once from `environment.yml` (pinned versions; R for the app-reference exporters is
not part of it):

```bash
conda env create -f notebook/analysis/pubapp-validation/environment.yml
```

Then run with that environment active, so the notebook kernel uses its interpreter:

```bash
cd notebook/analysis/pubapp-validation
```

```bash
conda run -n pubapp-validation --no-capture-output python build_notebooks.py --execute
```

`build_notebooks.py` writes `NN_name.ipynb` from the percent-format source `src/NN_name.py`. With `--execute`
it also runs each notebook in place. Add a prefix to run only some notebooks, e.g. `--execute 3` for 30–33.
Edit the sources in `src/`, not the `.ipynb` files. A full run takes about 3–4 minutes; notebook 23 takes most of it (90 s on 2026-12-10).

Each notebook ends with a summary figure that lists every check (PASS / FAIL) and every NOTE (a measurement
worth reading, not a pass/fail condition).

## App reference exports

The app-side values live under `app_reference/out/<data id>/<tab>/` and are loaded with
`app_reference('<tab>')`. Regenerate them after any change to the app or the data, from the release root's app copy
and data:

```bash
cd notebook/analysis/pubapp-validation/app_reference
```

```bash
R=${PUBAPP_RELEASE_ROOT:-/data/panc_CODEX/Islet-Explorer/output/v33_generation9_release_20261209/release}
APP=$R/split/apps/app-9b9d8ebd55a4/pubapp; DATA=$R/split/releases/v33-source-20261209-bd4db94dec53/data
for t in trajectory plot plot_types spatial; do Rscript export_$t.R "$APP" "$DATA" out/bd4db94dec53/$t; done
```

The exporters run in production mode (schema 5) with `ISLET_VERIFY_RELEASE_HASHES=none`. Notebook 00 verifies
the hashes itself. Each exporter uses the app's defaults: every endocrine-object class, and macrophages
resolved by LGALS3.

## Findings recorded by the notebooks

Measurements only. Each row names the notebook that shows it.

| notebook | finding |
|---|---|
| 20, 32 | 51 Neural and 378 Stromal cells (429) have an undetermined subtype (`broad_lineage_only`). They count toward region totals and the cohort denominator, but toward no label's stored count. In object bands this affects 29 cells in 27 objects (4 Neural, 25 Stromal); notebook 20's per-label proportion check fails because of them (max difference 0.056, Stromal, peri). |
| 00, 20, 23, 30, 31, 32, 33 | **Owner rules (2026-12-08, 2026-12-09): there is no Vascular class; only established cell types are shown.** Generation9 serves five catch-all labels, which the app treats as unclassified: Panel undetected 375,309, Unresolved identity 306,026, Immune 698, Endocrine 227 and Vascular 82 cells (682,342, 21.7 % of all cells; notebook 00). The notebooks leave them out of every cell-type display and comparison; they appear only as "Unclassified" in integrity tables, as a "not drawn" count, and in notebook 22 §3, which checks the app's served unclassified % card. |
| 22, 50 | **Owner rule (2026-12-08): endocrine cells in the peri band are not a cell type; they measure proximity to other endocrine objects.** Generation9's Composition by subject card leaves them out of the peri and intra + peri cells and totals and reports them as `peri_endocrine_cells`; notebooks 22 and 50 recompute both and match the app. They are 0.08–1.18 % of each subject's peri cells (min / median / max 0.08 / 0.35 / 1.18). |
| 20, 23 | **Owner rule (2026-12-10): structure objects are CD34, CD31, PDPN and ColIV.** The app still offers a fifth structure class, Nerve (βIII-tubulin), as a Microenvironment measure and a drill-down layer; the notebooks leave it out and note its count. |
| 11 | The app's LOESS band, divided by the reference LOESS confidence band (`skmisc`), is 0.017–0.060 across the overall and per-status trends. |
| 13 | In 18 of the heatmap cells clamped at ±2.5, one object supplies more than half of the bin's sum. |
| 21 | Against another measure, x = intra + peri Alpha cell %: the subject Spearman ρ is −0.7869 in the app and −0.7946 recomputed (check fails). Subjects 6533 and 6538 have the same x median (5.263158); the recomputed ρ equals the app's when 6533's median is ordered just below 6538's. |
| 22 | The served unclassified % per subject is 5.6–15.7 percentage points above the registered workbook values. |
| 23 | The stored areas imply per-subject pixel sizes of 0.37743–0.37747 µm (constant 0.3774). |
| 30 | The tissue scatter never shows the catch-all labels (Endocrine, Immune, Panel undetected, Unresolved identity, Vascular; 12.1–33.2 % of each subject's cells). `PHENO_HIDE_DEFAULT` matches no served label, so it hides nothing. |
| 30, 31 | The UMAP and Leiden clusters cover the 3,713 eligible objects; 1 served object has no Leiden cluster (3 intra cells). |
| 32 | The cohort baseline of `enrich_z_*` is each label's share of **all** analysed cells (objects and bands included). The own-tissue baseline is the share among tissue cells only. For the four endocrine labels the cohort-level shares differ by 6–9×. |
| 32, 33 | `NON_IMMUNE_LABELS` contains "Exocrine", which matches no label. Acinar and Ductal cells therefore appear on the enrichment card and in the distance profile, which are documented as leaving exocrine classes out. |
| 32 | The heatmap colour limit for *Peri proportion* is not symmetric (`region == "peri"` is false for `peri_prop`). |
| 33 | 11,549 tissue cells have no finite `signed_dist` and 11,393 no finite `signed_dist_islet`; the app's queries keep only finite distances (`isfinite`), and so do the notebook's recounts. The check "both distances finite for every cell" fails. Distances are centroid-based: raw counts are near zero in the bins next to 0 µm, and the 5 µm smoothing spreads counts across that gap. With `signed_dist_islet`, Cluster band cells lie at any distance from the nearest Islet. |
| 50 | Subject 6563 has no object on the axis, so its four workbook medians (trajectory score, pseudotime, endocrine and immune scores) are undefined; the check "every quantity is defined for all 20 subjects" fails. No subject is aged between 4.22 and 14.00 years. T1D duration has too few subjects for a Spearman value (n 6). |
| — | `notebook/balanced_pseudotime_walkthrough.ipynb` Step 14 describes the trend differently from what the data show (recorded 2026-12-09; not re-measured). |
| — | `signed_distance_kde.parquet` is served but unused; `insulitis_prevalence`, `immune_by_beta_content` and `immune_gradient` in `spatial_islet_immune.R` are not called anywhere. |
