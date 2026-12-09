# PubApp validation notebooks

Each notebook takes one group of PubApp outputs (tab, card or plot) and re-derives it from the files the app
serves. It draws the intermediate plots along the way and compares every number with what the app itself returns.
The notebooks do not import the app. The app's values come from small R exporters that run the app's own
reactives through `shiny::testServer` (see [App reference exports](#app-reference-exports)).

The notebooks report measurements, checks and statistics. They draw no biological conclusions.

## Target release

The default target is what the **production PubApp** serves (`runtime/deployments/active.state` on the VM,
checked 2026-12-09). The development PubApp was stopped and masked on 2026-12-09; the notebooks work only
with production. The release name's "dev" is historical.

| | |
|---|---|
| release | `split-v33-dev-844c1d31205a-f873ea09` |
| app source | commit `f873ea0` (= `main`), a clean worktree at `/data/panc_CODEX/Islet-Explorer/output/production_app_f873ea0/app/shiny_app`; its 126 app files match the VM's app manifest |
| data | `v33-source-20261204-844c1d31205a` (`/data/panc_CODEX/Islet-Explorer/output/v33_peri_cosine_dev_20261204/release/split/releases/v33-source-20261204-844c1d31205a/data`); MANIFEST.sha256 and release.env match the VM |

Notebook 00 confirms the release identity and the file hashes before the others rely on them.

Environment variables (read by `pubapp_common.py` when the kernel starts):

| variable | default | meaning |
|---|---|---|
| `PUBAPP_DATA_ROOT` | the production data root above | the `data/` directory to check |
| `PUBAPP_APP_SOURCE` | the production app source above | the `shiny_app` directory whose code the exporters run |
| `PUBAPP_RELEASE` | `split-v33-dev-844c1d31205a-f873ea09` | the release name notebook 00 expects |

## Notebooks

| notebook | PubApp output | checks* |
|---|---|---|
| `00_release_integrity` | the served files: release identity, manifest sha256, row counts, cross-table agreement on donors, objects and cells; label rules | 32 (2 fail: Vascular) |
| `10_trajectory_registered_axis` | Trajectory tab: workbook load checks, status line, *Pseudotime by donor*, feature-test line | 31 |
| `11_trajectory_scatter_strips` | Trajectory scatter (fraction / ratio / marker modes), trend lines, status strips | 21 |
| `12_trajectory_umap_paga` | Trajectory composition UMAPs and the PAGA layout panels | 13 |
| `13_trajectory_marker_heatmap` | Trajectory multi-feature heatmap along pseudotime | 10 |
| `20_plot_measures` | Plot tab: every measure the Data controls offer, and the transforms behind them | 20 (1 fails, see below) |
| `21_plot_card_types` | Plot tab: the eight plot types of a card and their statistics | 29 |
| `22_plot_donor_cards` | Plot tab: Composition by donor, Endocrine objects per donor, Donor endpoints | 32 (1 fail: peri endocrine) |
| `23_segmentation_drilldown` | Object panel: segmentation map, single-cell drill-down, composition and counts | 10 |
| `30_spatial_tissue_scatter` | Spatial tab: tissue scatter (loader filter, object keys, foreground/background, Leiden colouring) | 14 |
| `31_spatial_umap_clusters` | Spatial tab: Islet-level UMAPs, cluster composition, cluster membership | 18 |
| `32_spatial_enrichment` | Spatial tab: phenotype composition & enrichment (cohort and own-tissue z, proportions, summaries, display limits) | 35 |
| `33_spatial_distance_profile` | Spatial tab: distance profile, density and composition views | 40 |
| `50_donor_age` | Donor age: its sources, the age slider, age vs every per-donor quantity, donors ≤ 4.22 y vs ≥ 14 y (Mann–Whitney, Kruskal–Wallis with Dunn's pairs, per-phenotype composition panels). p values are per endpoint and unadjusted, with effect sizes; BH over 12 distinct quantities is a sensitivity column only | 20 |

\* As of the 2026-12-08 run against the former dev release. On 2026-12-09 against production: 00 passes 30 and fails
the 2 Vascular checks; 20 fails its 1 known check; 22 fails the peri-endocrine check (production does not carry the
owner-rule fix); 21, 23, 30–33 and 50 pass. **Notebooks 10–13 do not run against production**: they were written
for the balanced pseudotime workbook (`method`, `donor_weight`, endocrine/immune half-scores), and production serves
the peri-only cosine trajectory, whose workbook has none of these. They are being rewritten. There is no Viewer
(image) notebook.

Compositions are drawn as one panel per category, each on its own y-scale, not as the app's stacked
bars, so categories with a small share stay readable (notebooks 12, 22, 31, 33 and 50; helpers
`panel_grid`, `donor_bars` and `status_legend` in `pubapp_common.py`). The checks compare the values
behind the app's stacked charts, not the drawings.

## Running

Create the Python environment once from `environment.yml` (pinned versions; R for the app-reference exporters is
not part of it):

```bash
conda env create -f notebooks/pubapp_validation/environment.yml
```

Then run with that environment active, so the notebook kernel uses its interpreter:

```bash
cd notebooks/pubapp_validation
```

```bash
conda run -n pubapp-validation --no-capture-output python build_notebooks.py --execute
```

`build_notebooks.py` writes `NN_name.ipynb` from the percent-format source `src/NN_name.py`. With `--execute`
it also runs each notebook in place. Add a prefix to run only some notebooks, e.g. `--execute 3` for 30–33.
Edit the sources in `src/`, not the `.ipynb` files. A full run takes about 4 minutes; notebook 23 takes most of it.

Each notebook ends with a summary figure that lists every check (PASS / FAIL) and every NOTE (a measurement
worth reading, not a pass/fail condition).

## App reference exports

The app-side values live under `app_reference/out/<data id>/<tab>/` and are loaded with
`app_reference('<tab>')`. Regenerate them after any change to the app source or the data (set `PUBAPP_APP_SOURCE` and
`PUBAPP_DATA_ROOT` first):

```bash
cd notebooks/pubapp_validation/app_reference
```

```bash
for t in trajectory plot plot_types spatial; do Rscript export_$t.R "$PUBAPP_APP_SOURCE" "$PUBAPP_DATA_ROOT" out/844c1d31205a/$t; done
```

The exporters run in production mode (schema 5) with `ISLET_VERIFY_RELEASE_HASHES=none`. Notebook 00 verifies
the hashes itself. Each exporter uses the app's defaults: every endocrine-object class, and macrophages
resolved by LGALS3.

## Findings recorded by the notebooks

Measurements only. Each row names the notebook that shows it.

| notebook | finding |
|---|---|
| 20, 32 | 52 Neural and 378 Stromal cells have an undetermined subtype (`broad_lineage_only`). They count toward region totals and the cohort denominator, but toward no label's stored count. In object bands this affects 36 cells in 34 objects; notebook 20's per-label proportion check fails because of them (max difference 0.25 in a small object). The 82 Vascular cells are also `broad_lineage_only` but are counted. |
| 00, 22, 30, 32, 33, 50 | **Owner rule (2026-12-08): there is no Vascular class.** The `Vascular` label holds only 82 cells whose subtype is undetermined (the same fallback as `Endocrine` and `Immune`); they are unclassified. The served app lists Vascular as a phenotype (`types_label_rules.csv` unclassified = FALSE; `sp_label_rules.csv` collapsed = Vascular): notebook 00 fails two checks. The notebooks' figures and summaries count these cells as unclassified; the served unclassified % rises by at most 0.0099 percentage points per donor. **Fixed in source, not released:** branch `owner-label-rules-production` (the fix cherry-picked onto `main` = production `f873ea0`; held for owner approval) adds Vascular to the unclassified labels. Its exports give Vascular as unclassified in both label tables, add 82 cells to the unclassified endpoint (same denominators; at most +0.0099 pp per donor) and remove Vascular from every Spatial list. |
| 22, 33, 50 | **Owner rule (2026-12-08): endocrine cells in the peri band are not a cell type; they measure proximity to other endocrine objects.** The Composition by donor card's default peri Include set keeps the four endocrine types (notebook 22 fails a check). The notebooks' peri compositions leave every endocrine label out of numerator and denominator and show the peri endocrine share separately (0.07–1.57 % of each donor's peri cells). **Fixed in source, not released:** on the same branch, the card's peri and both regions drop peri endocrine cells from cells and totals (1,252 cells over 20 donors) and report them as `peri_endocrine_cells` (hover and CSV). The peri region offers no endocrine categories; other categories' cell counts are unchanged, and the both region's endocrine cells equal the intra counts. |
| 11 | The app's LOESS band, divided by the reference LOESS confidence band (`skmisc`), is 0.016–0.061 across the overall and per-status trends. |
| 13 | In 13 of the heatmap cells clamped at ±2.5, one object supplies more than half of the bin's sum. |
| 22 | The served unclassified % per donor is 5.6–15.7 percentage points above the registered workbook values. |
| 23 | The stored areas imply per-donor pixel sizes of 0.37743–0.37747 µm (constant 0.3774). |
| 30 | The tissue scatter never shows Endocrine, Immune, Panel undetected or Unresolved identity cells (12.1–33.2 % of each donor's cells). `PHENO_HIDE_DEFAULT` matches no served label, so it hides nothing. |
| 30, 31 | 376 served objects are outside the workbook and embedding (exactly those with `eligible_pair_current` False); they have no Leiden cluster. |
| 32 | The cohort baseline of `enrich_z_*` is each label's share of **all** analysed cells (objects and bands included). The own-tissue baseline is the donor's share among its tissue cells only. For the endocrine labels the two shares differ by 10–44×. |
| 32, 33 | `NON_IMMUNE_LABELS` contains "Exocrine", which matches no label. Acinar and Ductal cells therefore appear on the enrichment card and in the distance profile, which are documented as leaving exocrine classes out. |
| 32 | The heatmap colour limit for *Peri proportion* is not symmetric (`region == "peri"` is false for `peri_prop`). |
| 33 | Distances are centroid-based: raw counts are near zero in the bins next to 0 µm, and the 5 µm smoothing spreads counts across that gap. With `signed_dist_islet`, Cluster band cells lie at any distance from the nearest Islet. |
| 50 | No donor is aged between 4.22 and 14.00 years. T1D duration has too few donors for a Spearman value (n 6). |
| — | `notebooks/balanced_pseudotime_walkthrough.ipynb` Step 14 describes the trend differently from what the data show. |
| — | `signed_distance_kde.parquet` is served but unused; `insulitis_prevalence`, `immune_by_beta_content` and `immune_gradient` in `spatial_islet_immune.R` are not called anywhere. |
