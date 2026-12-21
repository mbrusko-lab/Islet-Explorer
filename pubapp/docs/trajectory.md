Current release and state: [README.md § Current state](../../README.md#current-state).

> **Current pseudotime:** the Trajectory tab shows the registered ND-referenced subject-balanced score, method id `nd_reference_balanced_percentile`. The served registration is generation9 (2026-12-09; 1,876 of 3,713 objects, 19 subjects); its values are in [section 15](#15-generation9-registration-served-2026-12-09). [Section 13](#13-nd-referenced-balanced-pseudotime-method-and-december-4-registration-2026-12-04) holds the method and the December 4 values, and section 14 the December 7 refit. Every section before section 13 that describes a root object, a diffusion graph, a cell-count minimum or the live scanpy and destiny engines is a historical record.

# Phenotype counts and structural overlap in the islet trajectory

> **Development build `dev/ten-cell-trajectory` (2026-12-21).** The Trajectory tab of this build does not show the
> registered score described below. It shows the earlier diffusion pseudotime (scanpy DPT with its PAGA layout),
> fitted at startup on the production data release: every complete islet and cluster with `TRAJ_MIN_CELLS` = 10 or
> more intra cells and a measured peri cell, with no β-cell requirement. On `v33-data-20261209-bd4db94dec53` that is
> 1,278 objects of 20 subjects, rooted at `6539_Islet_49`. The values are a new fit, not those shown in November
> 2026. `trajectory_fitted()` in `R/paga_layout.R` is the only source. When the fit fails, the tab says so and shows
> no substitute. The Viewer tab is hidden unless `SHOW_VIEWER_TAB=1`. `deploy/browser/check-app.mjs` and
> `check-trajectory-links.mjs` test the registered score and do not apply to this tab.

*Historical since 2026-12-04. Two graph fits preceded the current axis and are retired where a dataset registers `nd_reference_balanced_percentile`: the root-based v33 fit, whose inputs are described first, and the peri-only cosine fit of dataset `v33-data-20261204-844c1d31205a`, described after it. The current axis is in [section 13](#13-nd-referenced-balanced-pseudotime-method-and-december-4-registration-2026-12-04).*

Each retained phenotype contributes its count and three sums of cell-outline overlap fractions, one each for nerve, lymphatic and blood-vessel structures. The fit pools each measurement across its eligible regions and applies log1p(total / max(intra endocrine count, 1)). The v28 data supply 16 phenotype counts and 48 overlap measurements. Earlier data with 14 counts supplied 42 overlap measurements. Area and peri protein expression are held out.

The registered peri-only cosine graph covers 1,683 objects across 20 subjects. Eligibility requires at least one typed intra β cell and at least two typed intra endocrine cells. Among the 1,897 eligible objects, 84 had no retained peri measurements and 130 had fewer than two positive adjusted inputs. (historical)

The nine non-exocrine peri (0–20 µm) cell types contribute their counts and their measured overlap with βIII-tubulin, Podoplanin and CD31 structures. Each positive value is evaluated against positive measurements from other subjects with similar object area, intra cell count, typed intra endocrine count and peri cell count. The resulting profiles give 31 informative inputs from 36 candidate measurements. The 15-neighbor cosine graph uses distinct normalized profile directions and ten diffusion components. The Spatial composition embedding covers all 4,635 composition-eligible objects.

### Diffusion pseudotime root

*Historical. The root rule, the zero object, the scatter star and the PAGA arrows described here are retired. The current axis has no root object; see section 13.*

The two most distant profiles in multiscale diffusion space define the endpoints. Each endpoint neighborhood contains the nearest 5% of distinct profiles. With diagnosis hidden, select the end represented by more distinct subjects. Break a tie by the smaller median distance from the endpoint to each subject’s nearest profile, then by native object UUID. Within the selected neighborhood, each subject receives equal total weight, divided evenly among that subject’s objects. The measured object with the smallest weighted mean distance to the neighborhood’s objects is its geometric representative. Native object UUID resolves distance ties.

After freezing the endpoint and representative, select the nearest anatomical islet from an ND subject within that neighborhood as the zero. An endpoint neighborhood without an eligible ND islet yields no rooted score. In the root-based fit, the two neighborhoods contain 102 profiles each and represent 18 and 15 subjects. The geometric representative at the selected end is Aab+ subject 6538’s Islet_34. The nearest ND islet is subject 6516’s Islet_19. In the peri-only cosine fit, the geometric representative is subject 6558’s Islet_21. The nearest ND islet is subject 112’s Islet_41.

Raw diffusion pseudotime increases with diffusion distance from the zero. Ranking preserves the ordering. The scatter and both PAGA panels use the same registered Scanpy fit. A star marks the zero on the scatter. On each PAGA panel a margin arrow points to the zero at its fitted coordinates. The panels share display positions, with adjustments up to 2% of the longest fitted axis span to separate nearby markers. The PAGA download includes original ForceAtlas2 and displayed coordinates. On datasets without a registered graph, the scatter can use a separately identified destiny fallback if Scanpy is unavailable. The ordering measures cross-sectional tissue similarity.

The cell-type ratio display offers individual endocrine subtypes for Intra only. In v33 the displayed ratio uses the number of intra cells assigned to α, β, δ or CHGA⁺ hormone-negative. The whole-section and regional Endocrine census also includes cells with verified endocrine identity and undetermined subtype. Immune counts and densities likewise include cells with verified immune identity and undetermined subtype. Peri only and Intra + Peri exclude endocrine subtypes because the released peri region can contain cells belonging to neighboring endocrine Singles. The scatter spreads tied coordinates by default and keeps the selected reference at its measured position. A group at the minimum or maximum spreads inward, and a constant measurement stays at its measured height. Hover, trends, UMAP colors, and the CSV use the measured values. Clear **Spread tied points (display only)** to restore exact coordinates.

The feature-colored UMAP scales each measure over the displayed objects. It uses an inverse hyperbolic sine transform with the median nonzero absolute value as its scale. This preserves zeros and the ordering of values while making differences among smaller values easier to see. The legend and hover labels give the original measure values. A constant measure has one color and one labeled value. The PNG uses the same scale.

### Interpreting the β-positive fit

*Historical. These are measurements of the retired root-based fit, whose zero was subject 6516's Islet_19. Section 13 gives the measurements of the current axis.*

The root is ND subject 6516’s Islet_19, with 48 β cells among 114 typed intra endocrine cells. Of the 204 objects with the highest scores, 195 are clusters. Their full group of 204 has a median of two typed intra endocrine cells per object. All 204 objects with the lowest scores are islets, with a median of 144.5 typed intra endocrine cells. A high β fraction can therefore describe an object with very few β cells. The score measures cross-sectional tissue similarity. All 20 whole-subject omissions had an eligible ND islet. Twelve retained Islet_19 as the zero. Across omissions, the shared objects’ rank correlations with the full fit ranged from 0.9832 to 0.9998 (median Spearman ρ = 0.9972).

### Unequal sampling in the v33 β-positive graph

*Historical. The subject medians and tests below belong to the retired root-based fit. The object counts by disease state are unchanged and are tabulated in section 13.*

Among eligible islets, 441 of 448 ND, 382 of 462 Aab+ and 49 of 226 T1D islets retained a typed intra β cell. Subject 6533 contributed 24 of the 49 T1D islets. The graph also includes 726 ND, 393 Aab+ and 48 T1D β-positive clusters. Object yield affects which tissue profiles enter the graph. Each subject contributes one median raw score to the disease comparison. The group medians of those subject values were 0.763 (ND), 0.750 (Aab+) and 0.677 (T1D). For each of the 133,024,320 allocations of 7 ND, 7 Aab+ and 6 T1D subject labels, the endpoint and representative stayed fixed. The nearest anatomical islet in the neighborhood from a subject assigned ND supplied the zero for that allocation. The exact three-group Kruskal–Wallis test gave *p* = 0.4780. The two-sided pairwise rank tests gave Holm-adjusted *p* = 0.6267 for ND versus Aab+, 1.000 for ND versus T1D and 1.000 for Aab+ versus T1D.

### Subject demographics and clinical history

The PAGA panels have no clinical or demographic colourings (`a87a237`). Their colour choices are Pseudotime, Score, the two half-scores, Subject Status, Leiden Cluster, Subject and Selected Feature. The subject measurements still come from the released nPOD subject table, joined by case ID, and the trajectory and PAGA CSV downloads include those fields and the C-peptide censor flag.

## Historical count-only trajectory

The accepted CODEX release uses four intra endocrine classes, peri Exocrine, and nine other classes each represented once by its summed intra and peri raw counts. Macrophage source classes are pooled by Gal3 sign across both regions. Each count is normalized as log1p(count / max(intra endocrine cells, 1)). The six structure overlap outcomes are held out. Different typing schemas retain their measured classes.

## Historical region-separated analysis (superseded)

# Trajectory / Pseudotime — Accuracy Reference

## Archived graph inputs — November 18, 2026

*Historical. This input rule belongs to the live scanpy and destiny engines. The app no longer calls them; see section 13.*

Owner, 2026-11-18: "the trajectory/pseudotime needs to be updated to the current
typing format. There should not be peri features for the endocrine classes,
intra exocrine, or 12 macrophage subtypes. Also the qc classes should not be
entered into the pseudotime pipeline."

Each graph input is `log1p(cells of a class in a region / max(core endocrine cells, 1))`.
Which class enters in which region is one rule, applied by both engines
(`python/paga_pseudotime.py::trajectory_inputs()` for scanpy,
`R/barlow_pseudotime.R::barlow_trajectory_inputs()` for the destiny fallback):

| Class | Intra | 20 µm peri region |
|---|---|---|
| Endocrine Beta, Alpha, Delta, CHGA⁺ hormone-negative | input | not an input |
| Exocrine (`Exocrine`; `Acinar cell` / `Ductal cell` on a root that splits it; the frozen typing's `Ductal`) | not an input | input |
| Macrophage Gal3⁺, Macrophage Gal3⁻ | input | input |
| T Cell CD8a⁺, T Cell CD4⁺, B Cell, Stromal (and Fibroblast), blood-vessel endothelium, Neural, lymphatic endothelium | input | input |
| QC classes: every `Conflict …` label, `Doublet suspected`, `Tissue`, `Unclassified`, and the unresolved `Hematopoietic CD45+`, `Hematopoietic CD45-`, `T cell` | not an input | not an input |
| Retired frozen-typing labels (`PHENOTYPE_RETIRED`) | not an input | not an input |

The feature table (`barlow_islet_features.csv`) is not changed: it still carries
every label's ratio and count, and the rule is applied when the graph is built, so
it holds for immutable releases too. A root that still stores the twelve
marker-profile macrophage labels gets its Gal3⁺ and Gal3⁻ inputs from the summed
counts of the six labels of each Gal3 sign, `log1p(sum / endocrine cells)`; a class
with a single stored column uses the stored ratio unchanged. An object with no cell
of any input class would have no direction for the cosine metric; it gets no
pseudotime and the status line reports the number (none on the accepted data). The
fitted inputs are returned by the engine and written into the CSV provenance lines
(`trajectory_inputs_text()`), no longer a fixed sentence.

Unchanged: the ten-intra-cell cohort (cells of every class still count toward the
ten), the endocrine denominator, the 15-neighbor cosine graph, the ND-centroid root
in diffusion components 1–3, the beta-ratio orientation convention, the PAGA
layout's use of the same graph, and the Y-axis ratio selector (any selectable class
in intra, peri region or both).

Measured on the accepted public-app data
(`uniform-20donor-20261102-component-app-v2`, 1,398 objects with ten or more intra
cells), before → after:

| | 53 stored inputs | Current typing format |
|---|---:|---:|
| Graph inputs | 53 | 23 (13 intra, 10 peri region) |
| Fitted objects / distinct profiles | 1,398 / 1,398 | 1,398 / 1,398 |
| Root | `112_Islet_46` | `112_Islet_46` |
| Direction flipped by the beta-ratio convention | no | no |
| Spearman, pseudotime vs intra beta-cell ratio | −0.575 | −0.570 |

Spearman correlation of the two pseudotimes over the same objects: 0.935
(ND 0.834, Aab+ 0.940, T1D 0.802); absolute change in rank-normalized pseudotime:
median 0.049, 90th percentile 0.175, maximum 0.474. The stored columns left out
are 40 QC-class columns (20 labels, both regions), four peri endocrine
columns and intra Exocrine; 24 twelve-label macrophage columns become four inputs.
The scanpy and destiny matrices agree to 5e-15 on this root, and the two engines'
pseudotimes correlate at 0.980. Of the 1,398 fitted objects, 44 (30 islets, 14
clusters) have fewer than ten intra cells once QC-class cells are set aside; they
remain fitted, and are listed in the research output. These are descriptive
object-level measurements. Script and outputs:
`data/generation/research/trajectory_current_typing_20261118.py`,
`output/trajectory_current_typing_20261118/`. Regression tests:
`data/generation/tests/test_live_trajectory_features.py` (including a Python-versus-R
matrix comparison) and `tests/testthat/test-trajectory-helpers.R`.

The "Retired-feature correction (2026-10-14)" below describes the selector this
replaces (every retained phenotype in both regions).

## Archived PAGA presentation — November 3, 2026

The local successor displays one fitted PAGA graph in two side-by-side panels,
with independent **Color By** dropdowns for Pseudotime, Subject Status, Leiden
Cluster, Subject and Selected Feature. Both use identical keyed coordinates and
share hover/click selection with the trajectory plots. Coloring joins the
feature by object identity; it does not change the fitted cohort or coordinates.
The CSV records both choices. Supported Plotly paper coordinates place guides
below the plots with equal reserved margins.

See the current [user guide](../../docs/user-guide.md#trajectory-tab)
and [admin maintenance guide](../../docs/admin/maintenance.md).
The following dated methods reviews retain their original datasets and results;
this presentation change is not a new scientific fit or revalidation of them.

> **2026-10-03 implementation:** the expanded cohort preserves the original source data and uses Harmony on protein PCA for spatial UMAP and Leiden. The live trajectory uses endocrine-normalized composition features; marker expression is the mean gate-rescaled protein signal. Earlier scVI descriptions below are historical. See the [data provenance and validation reference](../../docs/data-reference.md#provenance-and-validation).

Companion to [`statistics.md`](statistics.md).

### Retired-feature correction (2026-10-14)

*Historical. It describes the live scanpy and destiny fits of 2026-10-14. The app no longer calls them; see section 13.*

The live trajectory previously selected **all 42 intra/peri phenotype ratios**,
even though nine phenotype categories had been retired elsewhere in the app.
This created a cohort artifact: Acinar, ECAD+ and Structural are absent by
construction in the added subjects, while their unresolved cells accumulate in
Unknown. Original subjects retain their historical labels. For islets with
25–1902 cells, original/added cohort membership explained 99.3% of raw DPT
variation, and every islet in the highest pseudotime decile was an addition.
At 25–200 cells the graph split exactly by cohort, leaving all 178 additions
unreachable from the original-subject root.

Both Scanpy and destiny now use the app's **12 retained phenotypes**, in intra
and peri separately (24 candidate columns, followed by the existing constant
column removal). This is the existing phenotype policy, not a feature set
chosen to maximize insulin correlation. The stored endocrine denominator,
source data, ND-centroid root rule, beta-ratio orientation convention,
15-neighbor cosine graph and range-dependent fitting are preserved. PAGA
uses the same corrected graph.

Measured on expanded-v2, before/after this feature correction:

| Cell range | Islets in range | INS Spearman before → after | Cohort share of raw-DPT variance before → after |
|---|---:|---:|---:|
| 10–1902 | 2,696 | −0.169 → −0.288 | 44.6% → 2.7% |
| 25–1902 | 1,120 | −0.265 → −0.801 | 99.3% → 1.7% |
| 25–200 | 957 | −0.497 → −0.783 | Before: disconnected; after: 2.8% |

The old 25–200 correlation includes only 779 reachable original islets;
the corrected graph reaches all 957. These are descriptive islet-level
diagnostics, not subject-level significance tests. The original/addition
labeling and intensity-scale differences still require scientific validation;
removing retired categories does not establish full method equivalence.

The recent rendering/deferred-PAGA changes were checked separately: the old
and new calculation code produced identical DPT on identical inputs. The live
CSV matched a direct calculation within 9e-7, marker means matched within
3e-8, and the original subjects' stored marker means were exactly preserved.
The saved September 23 composition-axis export already had a high-insulin
tail at the 10-cell threshold. Older INS-rooted scVI columns describe a
different method and must not be used as expected values for this fit.

DPT measures distance from its chosen root; eigenvector signs cannot reverse
that distance. Its current root and beta-ratio convention do not guarantee a
monotonic INS curve, particularly for small islets. The correction changes
computed pseudotime values; the historical fitted values below are not the
expected results of the corrected 24-feature calculation.

Reproduce the comparison without modifying data:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=2 \
  python data/generation/tests/audit_live_trajectory_inputs.py \
  --data-root data/development/protein-expanded-20261003-v2 \
  --output tmp/trajectory-audit-20261014/feature-audit.json
```

### Linked islet inspection (2026-10-14)

The pseudotime scatter and both UMAPs share a subject + full islet-name key.
Hovering an islet previews it in all three plots; clicking pins it and opens
the existing segmentation/details card. Moving away restores the pinned
highlight. **Clear selection** and the details card's **Close** button clear it.
Display changes preserve the pin while the islet remains in the plotted data;
recalculating a range that excludes it clears the selection. An islet without
UMAP coordinates can still be highlighted in the scatter. PAGA and heatmaps
are not part of this interaction.

The UMAPs are interactive Plotly widgets, while their PNG downloads still use
the original ggplots. Browser-local SVG rings follow the actual plotted
coordinates, including scatter jitter, zoom and resize. Hover events do not
reach Shiny, recompute pseudotime, redraw the point cloud or change axis ranges.
Clicks use one server-validated selection route; coordinate-nearest matching
is not used. The interaction check is
[`check-trajectory-links.mjs`](../../deploy/browser/check-trajectory-links.mjs).

This file is the in-repo record of the **pseudotime accuracy audit (2026-07-20/21)**, plus
the follow-up measurements of 2026-08-14. Until then the audit's findings lived only in
session plan files and agent memory, so a reader of this repository had no way to learn that
it had happened — or which of its confident-sounding predecessors had been disproved.

Every number below was **measured**, not inferred. Where a claim was tested and failed, it is
recorded as failed rather than quietly dropped, because two of them keep getting re-proposed.

> **Current-release routing:** Sections 1–10 audit legacy H5AD pseudotime columns and
> experiments; those axes are retained as provenance artifacts but are no longer selectable
> in the reviewer UI. Section 11 is the historical record of the live composition fit.
> Section 13 is the authority for current reviewer behavior.

---

## 1. Ground truth for the shipped file

The frozen 15-subject H5AD (a `data/` file, absent from this checkout), re-measured 2026-08-14:

```
uns['neighbors']['params'] = {use_rep: 'X_scVI_harmony_pt', n_neighbors: 30, metric: 'cosine'}
uns['iroot']               = 703            (subject 6516, INS 0.663, 99.7th pct)
diffmap_evals[:5]          = [1.0, 0.9399, 0.9268, 0.9142, 0.9060]
```

| | intra (`dpt_pseudotime`) | combined (`dpt_pseudotime_combined`) |
|---|---|---|
| INS Spearman | −0.570 | −0.511 |
| GCG Spearman | 0.143 | 0.103 |
| SST Spearman | −0.206 | −0.225 |
| subject-mean ND / Aab+ / T1D | 0.3149 / 0.3668 / 0.3870 | 0.2317 / 0.2649 / 0.2853 |
| islet-mean ND / Aab+ / T1D | 0.3040 / 0.3634 / 0.3883 | 0.2245 / 0.2619 / 0.2867 |
| subject η² ND / Aab+ / T1D | 0.034 / 0.090 / 0.024 | 0.024 / 0.078 / 0.041 |

Intra vs combined agreement: **Spearman ρ = 0.846** — the two modes are *not* interchangeable,
and the Trajectory tab's "Pseudotime mode" selector is a real analytical choice, not a display
preference.

> **The committed docs were stale until 2026-08-14.** earlier agent notes described "raw
> `X_scVI_mean` (no Harmony)" with `n_neighbors=15`, INS −0.69 and GCG 0.274 — figures from a
> raw-scVI variant that never shipped. Verify against the file, not the prose.

---

## 2. Confirmed real

- **Subject identity dominates disease.** Subject η² = 0.0913 vs status η² = 0.0445 — a **2.05×**
  ratio. Any per-pseudotime display needs a per-subject control; Steenbuck et al. 2025 use a
  subject rug strip under the main panel (their Fig 5E).
- **ND vs Aab+ is never separable** at subject level (p = 0.111 / 0.421 / 0.155 across
  min-cells thresholds). **T1D drives the entire signal.** The UI must not imply a clean,
  evenly-spaced three-stage ordering — and indeed the Aab+→T1D step (0.020 subject-level) is
  under half the ND→Aab+ step (0.052).
- **External validation passes.** Subject-mean pseudotime vs β-cell fraction r = −0.850 (all
  islets) to **−0.949** (min_cells ≥ 25), against Bodenmiller's −0.74. Partly circular — the
  same panel produces both sides — as is theirs.

## 3. Claims from an earlier audit that measurement REFUTED

These are recorded because they are confident, plausible, and wrong. Do not re-litigate.

| Claim | Verdict |
|---|---|
| "ND<Aab+<T1D is essentially one subject" | **False.** Subject-level means stay monotonic; Spearman(subject mean, disease code) ρ = +0.680, p = 0.0053; **leave-one-subject-out: 0 of 15 break the ordering.** The validation *is* pseudoreplicated and was fixed on principle, but the conclusion holds. |
| "min_cells ≥ 25 nearly erases the separation" | **False, and backwards.** The subject-level trend *strengthens*: ρ +0.680 → +0.643 → **+0.813 (p = 0.0002, d = 3.95)**. |
| "No trajectory structure, it's a blob" | **Overstated.** λ₁/λ₂ = 1.0141 is weak, but there is a leading gap (1.74× the later ones). A caveat, not a blocker. |

## 4. Not viable — do not re-propose

- **Lead/lag (`ccf` + Granger).** Raw ccf peaks are trend artifacts (every marker trends
  monotonically); differencing *inverts* every estimate; finer binning does not converge
  (peaks wander +2, −3, +15, −1, +0). **Autocorrelation, not bin count, is binding**: AR1 =
  0.95 at 20 bins (n_eff ≈ 0), still only n_eff = 48 at 300 bins. Cell-level pseudotime would
  make this *worse* — cleaner bins mean higher autocorrelation and lower effective n. The real
  gap vs Bodenmiller is **88 subjects vs our 15**; their 7,025 ROIs is only 1.35× the islets of the frozen cohort. If ever revisited, gate empirically on a bin-count convergence check.
- **Cell-level β-cell pseudotime (literal Bodenmiller).** 28,221 β-cells vs their >300,000,
  and only **522 in T1D** — 413 from one subject, 3 from another. Confirmed **genuine biology,
  not a gating artifact**: T1D images are brighter on BActin and comparable on
  NaKATPase/BCatenin/panCK, with GCG higher; INS is the sole marker that collapses (~58×).
  (Groovy ground truth shows scimap still *exaggerates* that collapse ~2×.)
- **Lamian.** `compute_lamian_pseudotime()` was 157 lines with zero call sites; deleted in
  `1159ebe`. The app has no Lamian code path.

## 5. Known-imperfect, accepted

**The root is a medoid, and a medoid is the wrong shape for a root.** It is the center of mass
of the top-50 INS-high ND islets, so it sits at the **88.2nd percentile of DC1 — not a tip**.
DPT's unsigned distance therefore folds. Impact is tail-only: the 11.8% beyond the root is the
healthy ND tail and correctly receives *low* pseudotime; contamination is 3.3% of the top
quartile and 15.7% of the top 5%.

**Accepted, not fixed.** Slingshot would eliminate the problem structurally (arc length, no
root) and `data/generation/compute_pseudotime.R` is already a working destiny→slingshot template, but
switching is a method change requiring full revalidation, not a bug fix. Do not re-run for
this alone.

**Upstream contaminant, flagged not fixed.** `obsm['X_scVI_mean']` averages *all* islet-intra
cells with no phenotype mask (`islet_analysis/fixed_islet_aggregation.py:341-346`). 21.5% of
islet-intra cells are acinar, so the embedding feeding DPT is diluted by exocrine signal —
worst in T1D, where β-cells are scarcest. See [[phenotyping_gates_ground_truth]]: phenotyping
sits upstream of all of this.

---

## 6. Defects found and fixed

### App: the pseudotime axis was unstable (fixed)

`rank(pt)/n` ran **after** the `!is.na(value)` and `min_cells` filters, so the x-axis moved
whenever either changed — including merely switching the plotted Y-axis feature. Measured
displacement at min_cells = 25: **mean |Δrank| 0.179, max 0.357.**

Fixed by ranking **once**, over the full unfiltered islet set, in `traj_with_pseudotime()`
(`mod_trajectory_server.R`). `apply_pt_scale()` is shared by `traj_data_clean()` and
`traj_multi_feature_data()` so the scatter and the multi-feature heatmap cannot drift apart.
**Never re-rank a filtered subset.**

A Rank/Raw-DPT toggle was added, with the caveat that on the rank axis LOESS curvature and bin
density are artifacts of the transform (ranks are uniform by construction).

### App: the Trajectory CSV lied about its own filter (fixed 2026-08-14)

The provenance header read `input$traj_min_cells`, but the UI defines `ns("min_cells")`. The
input never existed, so the `%||% 1` fallback fired every time and the header **always**
reported "Min cells per islet: 1" regardless of the value applied to the rows. Same class as
the Statistics tab's silent min-cells no-op: a filter and its provenance line disagreeing.

Fixed, and both filter sites plus the header now route through `traj_min_cells_value()`, which
also closes the `NA`-from-a-cleared-`numericInput` crash (`%||%` catches NULL but not NA, so
`if (NA > 1)` aborted the reactive) that had already been fixed on the Statistics tab.

### Pipeline: two H5AD-integrity bugs (fixed 2026-08-14)

Neither affected the live app — it reads `dpt_pseudotime` from `.obs`, and nothing in
`pubapp/R/` or `build_h5ad_for_app.py` consumes `DC1` or `X_diffmap` — but both
misled anyone working from the saved file.

1. **`DC1`/`DC2` stored the trivial λ=1 eigenvector.** `X_diffmap[:,0]` is scanpy's stationary
   component: measured std **0.000814**, strictly positive (0.0112→0.0163), carrying no
   trajectory information. The real first component (column 1) has std 0.0138, ~17× larger.
   Now columns 1 and 2.
2. **`obsp` held the *combined* graph while `uns` advertised intra.** Step 5b's
   `sc.pp.neighbors` overwrites `obsp` in place, and the restore block put back `obs`, `obsm`
   and `uns` but never `obsp` — measured overlap 96.6% with the combined graph vs 34.6% with
   intra. **Re-running scanpy on the shipped file silently produced combined-mode results.**
   `obsp`, `iroot` and `diffmap_evals` are now stashed and restored with the rest.

The superseded `notebook/rebuild_trajectory.ipynb` still contains the original DC1 pattern.
It is not part of the pipeline; `data/generation/reaggregate_islets.py` is authoritative.

### Pipeline: Step 6 validation was itself pseudoreplicated (fixed 2026-08-14)

The gate aggregated **islets**, not subjects — the exact error the Statistics tab exists to
avoid — **never validated `dpt_pseudotime_combined` at all**, and printed a warning while
saving anyway, so a failure was invisible to automation.

Now: `_validate_trajectory()` runs `_validate_one_pseudotime()` over **both** modes; the
disease-ordering gate is computed on subject means (islet means still printed for reference);
intra-vs-combined agreement is reported; and `main()` exits **2** on failure. Outputs are still
written first — discarding a ~15-minute run makes the gate too expensive to keep.

⚠️ **The GCG gate is the weak one.** The 0.1 threshold is relaxed from an original 0.2, and
the shipped data clears it only narrowly — intra 0.143, **combined 0.103**. The relaxation
rests on a code comment asserting the genuine shared effect is ≈0.14; nothing independent
confirms that. The validator now prints `<-- NARROW` when the margin is under 0.05, and both
modes currently trip it.

---

## 7. Still open

- **`ALPHA_STRUCT = 0.15` is conditionally invalidated** by the pending CODEX re-phenotyping:
  3 of the 4 `STRUCT_PHENOTYPES` names disappear, and the structural block **shrinks silently**
  (a `print`, not an error). The sweep would need re-running — but `alpha_sweep.py`, cited at
  `reaggregate_islets.py:224` as its source, **has never existed** in the worktree or in git
  history. Re-deriving α means rewriting it from scratch.
- **The UI does not carry the audit's own conclusion.** Subject identity explains 2× the
  variance disease does and ND vs Aab+ is not separable, yet `docs/user-guide.md` still
  presents the trajectory as a clean three-stage progression. A subject rug strip under the
  scatter is the established convention.
- **`traj_validate()` is a misleading name** — it only checks that the selected feature exists
  in `var_names`. There is no in-app trajectory validation.
- **Combined mode's GCG margin (0.103)** is 0.003 above the gate. Worth watching on any rebuild.

## 8. How to re-verify

```bash
# Ground truth straight from the shipped file
python -c "
import anndata as ad, numpy as np
from scipy import stats
a = ad.read_h5ad('data/adata_ins_root.h5ad')  # (historical)
print(a.uns['neighbors']['params'])
pt = a.obs['dpt_pseudotime'].values; v = ~np.isnan(pt)
for m in ['INS','GCG']:
    i = list(a.var_names).index(m)
    print(m, round(stats.spearmanr(pt[v], a.X[v,i])[0], 3))
print('DC1 std', round(a.obsm['X_diffmap'][:,0].std(), 6))  # ~0.0138 after the fix
"

# Run the validation gates against any H5AD without rebuilding
python -c "
import importlib.util, anndata as ad
s = importlib.util.spec_from_file_location('r','data/generation/reaggregate_islets.py')
m = importlib.util.module_from_spec(s); s.loader.exec_module(m)
a = ad.read_h5ad('data/adata_ins_root.h5ad')  # (historical)
print('PASS' if m._validate_trajectory(a, list(a.var_names).index('INS')) else 'FAIL')
"
```

---

## 9. What features the pseudotime is actually computed on (Aug 2026)

Asked often enough to belong at the top of any pseudotime discussion, and the answer is not what
the axis labels suggest.

**Pseudotime is computed on a 10-dimensional scVI latent embedding, not on the 31 markers.**

```
single cells (2.6M x 31 markers, scVI-trained with batch covariates)
   |  mean of the 10-d scVI latent over the intra cells in each islet
   v
obsm['X_scVI_mean']            (5,214 x 10)   <- the ONLY input to the trajectory  # (historical)
   |  Harmony, batch = imageid (subject), theta = 0.1
   v
obsm['X_scVI_harmony_pt']      (5,214 x 10)  # (historical)
   |  sc.pp.neighbors(n_neighbors = 30, metric = 'cosine')
   |  sc.tl.diffmap(n_comps = 10)  ->  sc.tl.dpt()
   v
obs['dpt_pseudotime']
```

Consequences worth stating plainly:

- **The 31 markers enter only through scVI.** They are not fed to the diffusion map directly and
  they are not weighted or selected. Whatever scVI encoded is what the trajectory sees.
- **INS is used for the ROOT, not for the axis.** The root is the medoid, in the harmonized latent,
  of the top-50 ND islets ranked by mean INS (`K_ROOT = 50`). A single-islet `argmax(INS)` root was
  replaced because it is brittle to staining outliers. After that, INS has no further role.
- **The marker picked as the Y axis is display only.** It comes from `.X` (mean marker expression
  per islet) and does not participate in the pseudotime at all. `Spearman(pt, INS) = -0.570` on the
  shipped intra column is therefore a *validation* statistic, not a definition.
- **Cell-type proportions, morphology and structures do not enter the intra region pseudotime.**
  `obsm['phenotype_proportions']`, `obsm['phenotype_counts']` and `obsm['morphology']` are carried
  in the file but unused by Step 5. The `combined` mode is the exception: it concatenates the peri
  scVI latent plus z-scored structural blocks scaled by `ALPHA_STRUCT = 0.15`.
- **Each islet is a MEAN over its cells.** An islet of 3 cells and one of 1,902 cells are both a
  single point, weighted equally in the neighbor graph. This is the origin of the noise problem
  below.

## 10. Cell-count-stratified pseudotime (Aug 2026)

### Why

The shipped `dpt_pseudotime` is computed over all 5,214 islets at once, and 60.8% are aggregates of <= 10 cells whose mean scVI latent is correspondingly noisy. (historical) Measured:

```
spearman(dpt_pseudotime, total_cells) = -0.274      smaller islets -> higher pseudotime
islets with dpt > 0.6: median 7 cells               vs 10-11 in the bulk
min_cells >= 25 collapses the tail: frac(dpt>0.6) 3.97% -> 0.44%, max 1.00 -> 0.76
```

Because scanpy normalizes DPT by dividing by the maximum reachable distance, that tail sets the top
of the axis for everyone: **96.0% of islets land below 0.6**, and the bulk (to p95) occupies only
57.4% of the drawn axis.

### What was done

`data/generation/compute_split_pseudotime.py` recomputes DPT *within* each cell-count stratum, repeating
Step 5 exactly (Harmony theta=0.1 on `X_scVI_mean`, n_neighbors=30 cosine, diffmap n_comps=10),
including **re-deriving the root inside each stratum** — the all-islet root is not necessarily a
member of a stratum, and a root outside the graph makes DPT undefined.

New columns in the frozen H5AD (a `data/` file, absent from this checkout; NaN outside their stratum, which is what subsets the
plot — the app's ordinary `is.finite()` filters do it, so the axis and the point set cannot
disagree):

| column | stratum | n |
|---|---|---|
| `dpt_pseudotime_small` | `total_cells <= 10` | 3,171 |
| `dpt_pseudotime_large` | `total_cells > 10` | 2,043 |
| `cell_count_stratum` | `'small'` / `'large'` | 5,214 (historical) |

Parameters and per-stratum validation land in `uns['split_pseudotime']`. The shipped
`dpt_pseudotime` column is left **bit-identical** (verified by md5 against a backup); only the three
columns above are added and `obsm` is untouched.

### Results

```
                    all (shipped)   small (<=10)   large (>10)
n                        5,214          3,171          2,043  # (historical)
Spearman(pt, INS)       -0.570         -0.507         -0.664
Spearman(pt, GCG)       +0.143         +0.386         +0.169
Spearman(pt, SST)       -0.206         -0.211         -0.188
subject-mean ND           0.3149         0.3912         0.1654
subject-mean Aab+         0.3668         0.4662         0.1874
subject-mean T1D          0.3870         0.4890         0.2396
monotone ND<Aab+<T1D      yes            yes            yes
frac(pt > 0.6)          3.97%         17.75%          1.62%
bulk-to-p95 axis use    57.4%          67.0%          36.1%
```

**The real gain is signal, not axis usage.** Large islets give `Spearman(pt, INS) = -0.664` against
the all-islet -0.570 — the cleanest INS correlation this pipeline has produced, consistent with the
small-islet aggregates having diluted it. Small islets separately show a much stronger GCG
correlation (+0.386 vs +0.143), worth a look on its own. Both strata preserve the monotone
ND < Aab+ < T1D subject ordering.

**Splitting did NOT fix the axis compression, and for large islets it made it worse** (bulk-to-p95
36.1% vs 57.4%). That is the honest result: the compression is a property of scanpy's divide-by-max
normalization, which manufactures a long right tail in *any* stratum — the small islets were not
solely responsible. The axis-limits fix (clipping the *view* to ~p99 with `coord_cartesian()`,
leaving the data untouched) is orthogonal and still outstanding.

### >>> The strata are NOT on a common scale <<<

Each is an independent diffusion map: separate Harmony fit, separate root islet, separate
divide-by-max normalization. `small = 0.4` and `large = 0.4` do not mean the same thing. The app
enforces this rather than trusting the reader — `cmp_scale_warning` in `mod_trajectory_server.R`
renders a red banner whenever the two pseudotime cards show different strata, an amber one when
either shows a stratum, and the comparison card's CSV header carries the same warning.
**Compare shapes and orderings within a stratum; never merge the two columns onto one axis.**

## 11. The trajectory tab as it now stands (Aug 2026)

*Historical since 2026-12-04. The live diffusion fit, its root, the cell-count cutoff and the scanpy and destiny engines described in this section are not reachable from the app. Section 13 is the authority for the current axis.*

Consolidates what were sections 11-14 during the Aug 2026 rework. Read this, not the git history of
those sections.

### One pseudotime, no modes

The tab briefly carried five selectable pseudotime "modes" (intra / intra+peri scVI, two cell-count
strata, and a composition one). That is gone. Every extra mode was another axis whose numbers were
not comparable with the others', which is a garden-of-forking-paths surface rather than a feature,
and it invited exactly the cross-axis comparison the warning banners existed to forbid.

The one that survived is the **islet-composition diffusion map**, on measurement: rho -0.70 to -0.73
against intra beta-cell content above 25 cells/islet, versus -0.57 for the scVI variants, with the
least compressed axis of any option tried. It is *not* named after its source paper in the UI --
the method is described, not branded.

Method (Barlow et al., eLife 2024;13:RP100535, Methods -> "PAGA analysis"), all parameters theirs:

| step | value |
|---|---|
| features | cell-type counts, intra region + 20 µm peri, ÷ endocrine cells in the intra region, log1p |
| neighbors | cosine distance, 15 nearest |
| clustering | Leiden, resolution 1 |
| embedding | PAGA, then `sc.tl.draw_graph(init_pos = "paga")` = ForceAtlas2 |
| pseudotime axis | scanpy diffusion map + DPT; destiny DPT fallback when scanpy is unavailable |
| root | ND islet nearest the ND centroid in diffusion space |

`pubapp/python/paga_pseudotime.py` (real scanpy) with `R/barlow_pseudotime.R` (destiny) as
the fallback when scanpy is unreachable from reticulate. Both are diffusion pseudotime over the same
graph on the same features.

The main scatter computes the selected cohort's neighbor graph and DPT first. Leiden clustering,
PAGA abstraction, and ForceAtlas2 run only after the reviewer selects **Build and show PAGA layout**.
The selected feature table and neighbor graph are cached and reused between those steps (up to two
recent cell-count ranges), so opening the PAGA card does not rebuild the neighbor graph or DPT.

Two deliberate deviations, stated not hidden: their hand-picked "temporarily omit 25 islets in the
middle of the map" path-isolation step is **not** ported (unauditable, and undefinable on our data),
and the root is restricted to ND islets because the globally nearest islet to the ND centroid was
Aab+ at several thresholds, which anchors the axis in the wrong stage.

### Cells-per-islet is a RANGE, and it defines the axis

> **Superseded 2026-10-17 / 2026-10-18.** The `cell_range` slider and Recalculate button were removed at the
> owner's direction (2026-10-17). For one day the endocrine-object classes chosen above the tabs (Islet /
> Cluster / Single) defined the fitted cohort; fitted on all three, ρ(pseudotime, intra beta-cell ratio) was only
> −0.20 with the status medians barely separated, because one- to few-cell objects carry almost no composition.
> Since 2026-10-18 (owner: "Use 10 or more cells as the cutoff instead of a category") the trajectory fits every
> object with at least `TRAJ_MIN_CELLS` = 10 intra cells, whatever its class, and the class selector is hidden on
> the Trajectory tab. On the uniform v3 root that is 1,265 of 9,496 objects (1,242 Islets, 23 Clusters):
> ρ = −0.70, median pseudotime ND 0.31 < Aab+ 0.39 < T1D 0.75; PAGA takes 10 s. The section below is the
> historical record.

The old `min_cells` numericInput is replaced by a two-ended slider, `cell_range`, defaulting to
**10 - <largest islet>** (1,902 cells; read from the data by `traj_max_islet_cells()`, with a
literal fallback). 10 is Barlow's own exclusion threshold, and below it an islet's composition
vector is mostly sampling noise -- 60.8% of our islets are <= 10 cells.

The upper bound matters as much as the lower: the pseudotime is **refitted on whatever islets the
applied range selects**, so capping it isolates a size band instead of letting the few 1,000+
cell islets dominate the embedding. The slider moves in five-cell steps without recomputing;
**Recalculate trajectory** applies the pending range. Loaded and fitted islet counts appear next
to the slider. Until the button is pressed, plots and downloads retain the previous fit.

```
range        n      median pseudotime
10-1902    2,310         0.2525
25-1902      908         0.3825
10-200     2,181         0.2386
```

This is not the §6 axis-instability defect. That was the axis moving as a side effect of changing
the *Y-axis feature*, which nobody asked for; it still cannot happen and is regression-tested
(`all.equal` across a feature switch). Here the axis moves only when the islet set that defines it
changes on recalculation; a progress bar appears during the fit.

### Y axis: markers AND cell types, never one replacing the other

`traj_y_mode` switches the measure; both remain available at all times.

- **Marker expression** -- scVI-denoised mean from `.X`, the 31 markers.
- **Cell-type ratio** -- `log1p(cells of type T / intra endocrine cells)`, with a region
  control for **intra (default)** / peri / intra + peri. This is the default Y-axis measure.

Only the **retained** phenotypes are offered as ratio numerators: `barlow_ratio_types()` runs the
list through `phenotype_keep()`, so the nine retired labels (`Endocrine, Acinar, Endothelial,
T cell, Immune, Unknown, ECAD+, Structural, APCs`) never reappear -- 12 selectable types. Note
`Endocrine` remains the ratio **denominator**; it is retired as a plotted label, not as a
denominator.

Separate input ids per mode (`traj_feature` vs `traj_ratio_type`) so switching cannot leave a marker
name selected against ratio data, which would silently plot nothing. `traj_validate()` branches
before checking `var_names`, because cell-type names are deliberately not in the marker list.

The multi-feature heatmap initially selects INS, GCG, SST, CHGA, CD45, CD31, panCK and B3TUBB;
all 31 markers remain selectable. The scatter uses smaller points and wider vertical display
jitter to separate overlapping islets. Hover values and LOESS trends use the unjittered data;
the jitter does not change the fitted pseudotime or exported measurements.

**A ratio does not cure the zero pile-up** -- `log1p(0) = 0`, and Barlow's own Fig 2F has the same
problem. Counting intra + peri or raising the range floor can reduce it:

```
                 core, all   core+peri, all   core+peri, >=25 cells
Macrophage         0.644         0.235              0.042
Beta cell          0.615         0.610              0.307
CD8a Tcell         0.956         0.864              0.718
CD4 Tcell          0.993         0.969              0.927
```

The zero-percentage callout was removed from the tab; the measured comparison remains here for reference.

### PAGA force-directed layout

Barlow's Fig 2B/2E, and the plot that actually separates islets. A feature-vs-pseudotime scatter
cannot be de-overplotted by any transform because the pile-up is at exact zero; a 2-D graph
embedding spreads points by construction. Measured on the same 133x83 occupancy grid at n = 2,310:

```
                                   coverage   densest pixel   overplotted
PAGA force-directed layout           17.1%          3            34.8%
scatter: INS vs pseudotime           14.0%          8            55.0%
scatter: prop_Beta cell (Plot tab)   12.4%        125            84.0%
scatter: prop_CD8a (Plot tab)         2.8%        129            96.4%
```

Color by Pseudotime, Selected feature, Subject status, Leiden cluster or Subject. `coord_fixed()` and
blanked ticks: layout coordinates are unitless and isotropic, and only relative position means
anything. Rebuilds with the cell range, cached per range.

### Removed from this tab

- **Outlier exclusion** (checkbox, z slider, ghost-× layer, excluded-outlier table). With the
  pseudotime now refitted on the selected range, a second independent islet-dropping rule was a
  hidden interaction: which islets counted as outliers changed with the range, silently changing the
  embedding's input set. `trajectory_server()` still *accepts* `remove_outliers` /
  `outlier_threshold` because `app.R` passes them to every analysis module, but ignores them; the
  `traj_remove_outliers` / `traj_outlier_z` sync observers were removed from `app.R`.
- **The UMAP show/hide toggle.** The UMAP card is back to always visible, as before.
- **The second (comparison) pseudotime card.** Superseded by there being only one pseudotime.

### scanpy runtime

*Historical. The app reads registered values and starts no scanpy or destiny fit; see section 13, "What the app shows".*

Production installs the exact Python environment from `deploy/requirements-python.lock` and
selects it through `RETICULATE_PYTHON`. Local development may use another compatible environment.
Without scanpy, the axis falls back to destiny and the PAGA card reports that it is unavailable.
Without `fa2-modified`, scanpy can fall back to Fruchterman–Reingold; the card reports the resulting
layout key rather than hiding the change.

## 12. Restoration audit — 2026-09-23

Sections 1–11 above are restored verbatim from `000e970`. The default app's
R/Python sources and entry point are byte-identical to that revision. The
ignored `R/00_00_candidate_profile.R` had silently selected the September 18
schema-3 candidate: its browser showed 8,568 selected islets, zero trajectory
points, and no UMAP panels. That profile and the candidate-only helpers/tests
are now outside Shiny's auto-loaded directories. Schema 4 remains separate;
the owner requires exact preservation of original islet identities and values
before expansion, and revision/evaluation of the candidate contract.

The three canonical app artifacts remain unchanged and contain 15 subjects.
Independent backup copies and hashes are in
`data/_pre_restore_backup/20260923/manifest.json`. Original-source aggregation
reproduces all 5,214 islets' marker means, latent means, phenotype counts and proportions, morphology, cell counts and subject metadata exactly. (historical) The original
enriched-H5AD builder reproduces all shared values; the April enriched file
predates the August split columns. The original Barlow builder reproduces all
5,214 × 90 CSV values. No rebuilding or `.bak` substitution was necessary. (historical)

The read-only `data/generation/tests/audit_frozen_trajectory.py` verifies the documented
H5AD statistics and immutable file hashes. Re-measured subject/status eta-squared
are 0.09128898/0.04445529; intra INS/GCG/SST correlations are
−0.570334/0.143115/−0.205998. The documented ND/Aab+ p-values use an exact
**one-sided** subject-level Mann–Whitney test; their two-sided values are twice
as large and also nonsignificant.

**Contradiction to the historical metadata-fix claim in section 6:** the
preserved trajectory file and its August backup both still store `DC1`/`DC2`
from `X_diffmap` columns 0/1, not 1/2. This is a pre-existing documentation/data
discrepancy, not verified evidence that the on-disk fix was applied. Neither
the restored live composition axis nor its UMAP/heatmaps consumes these
columns. They were preserved rather than silently repaired or refitted.

The September 2025 Excel fallback also differs from current original TSVs in
historical `islet_union` target rows; intra/band rows and its other three sheets
match. Rebuilding would discard 13,140 saved union rows and change some union
measurements. The external subject-key workbook's primary columns now describe
a different cohort, so a blind Excel rebuild is unsafe for original metadata.

Live verification on `127.0.0.1:7777` passes all nine browser checks, including
all six rendered trajectory outputs and marker/ratio switches that leave the
axis unchanged. Raw composition-pseudotime results reproduce section 11:

| Intra-cell range | Islets | Median raw pseudotime |
|---|---:|---:|
| 10–1902 | 2,310 | 0.2524542212 |
| 25–1902 | 908 | 0.3825007379 |
| 10–200 | 2,181 | 0.2385783792 |

The median tolerance is half the last documented decimal (`0.00005`). The
six export checks compare UMAP coordinates and INS/GCG values directly to
the frozen H5AD, and ratio values to original intra-plus-peri counts divided
by floored endocrine counts; maximum errors are below `5e-14`. Independent
heatmap bin means/counts and clamped z-scores agree within `5e-15`.
The frozen-data audit passes 46 checks; testthat passes 192 assertions and
the relevant Python trajectory/data-loading suite passes 52 tests. Browser
and export harnesses are `deploy/browser/historical/check-frozen-trajectory.mjs` and
`data/generation/tests/audit_frozen_trajectory_exports.py`. Local reports, exports,
screenshots and test logs are under `tmp/restoration-20260923/`.

The ignored `www/local_images` symlink also pointed to the September 18
candidate. Its old target is quarantined alongside the profile. The local
static image route now uses the frozen `release-5809be4/data/images` bundle
under `tmp/ufrc-release-20260908/artifacts/`, containing exactly the original
15 subject images. These workstation routes are local configuration; no public
service deployment or candidate promotion is part of this checkpoint.

## 13. ND-referenced balanced pseudotime: method and December 4 registration, 2026-12-04

The values in this section are those of the December 4 registration. The served fit is the
generation9 refit of the same method (`output/v33-generation9-balanced-955321d`); section 14 gives the
December 7 refit beside these values, and section 15 the generation9 values.

The Trajectory tab shows one registered ordering, method id `nd_reference_balanced_percentile`.
It is an explicit score with fixed subject weights and fixed feature weights. The ordering uses no
graph and no root object. The score is a cross-sectional ordering; chronology is unknown.

This section states methods, definitions and measurements. It does not say what a measurement
means for disease.

### Registered files and sources of the numbers

The fit was built and registered in the work directory `output/v33_balanced_pseudotime_20261204/`.
The repository ignores `output/`, so these files are not tracked. The app reads the registered
tables from its data root, where `manifest.json` lists them with their sha256.

| File in the work directory | Content | sha256 |
|---|---|---|
| `analysis/workbook_object_scores.csv` | 4,635 rows, one per composition object. The trajectory fields are filled for the 2,039 objects on the axis and empty for the others. | `f67602e922b011a1a7144faa9595ea7517d7aa03904a90ae8eb5270e2fcbf018` |
| `analysis/workbook_donor_scores.csv` | 20 rows, one per subject | `7389c39710626e1841da61536684c4583aa0cd711a1d4f36ab4abf68b8d8614c` |
| `analysis/workbook_ready.json` | method, settings, guards, measurements, feature results, hashes | `5d59d53e649374917637a5d0b5a06c01e898c24e4ed7f975c69971c33b80f1ca` |
| `analysis-source/barlow_islet_features.csv` | source table of the fit, 5,011 rows | `7a7c30583cb98b6282b2576ecdba5f956a741d117076342fb9aba2e0b545c7c7` |

Every table below names its source with one of these short names.

| Short name | Source |
|---|---|
| ready | `analysis/workbook_ready.json`. A key is written like `measurements.tails`. |
| objects | `analysis/workbook_object_scores.csv`, the rows with `fitted` true |
| subjects | `analysis/workbook_donor_scores.csv` |
| yield | `analysis/yield_by_group_class.csv` and `analysis/yield_by_donor_class.csv` |
| verification | `analysis/trajectory_science_verification.json` |
| plan | The plan the owner approved on 2026-12-04. It is kept with the owner's session plans, not in this repository. Its numbers were measured on the retired fits or on a prototype. They are not registered. |

Counts (ready):

| Quantity | Value | Key |
|---|---:|---|
| Rows of the source table (anatomical Islets and EndocrineClusters) | 5,011 | `n_objects` |
| Composition objects (`eligible_pair_current` true) | 4,635 | `n_composition_objects` |
| Objects on the axis | 2,039 | `n_fitted` |
| Composition objects without a typed intra β cell, not on the axis | 2,596 | objects, `reason` |
| Subjects | 20 | `n_donors` |
| Objects on the axis by disease state | ND 1,167; Aab+ 775; T1D 97 | `fitted_by_status` |
| Reference | ND: 7 subjects, 1,167 objects | `reference` |

### Why the root-based graph fits were replaced

Two root-based graph fits were released to the development app on 2026-12-04. The plan measured
both from their served files (plan, "Context"):

| | Released 17:55 UTC (`29a1beb`) | Released 19:39 UTC (`a6b7b84`) |
|---|---|---|
| Objects scored | 2,039 | 1,683 (356 objects with a typed intra β cell left out) |
| Inputs | 61, each `log1p(count / intra endocrine cells)`, not standardized | 31 peri-only counts and overlaps |
| Largest inputs | peri Exocrine Acinar 50% and peri Exocrine Ductal 24% of the squared input norm | not given |
| Spearman of pseudotime with the endocrine cell count | −0.84 | −0.22 |
| Objects inside one 0.15-wide band of the axis | 72% | 50% |
| Spearman of pseudotime with the Endocrine Beta share, objects with 10 or more endocrine cells | +0.46 | +0.07 |
| Median of the subject medians, ND / Aab+ / T1D | 0.76 / 0.75 / 0.68 | 0.32 / 0.27 / 0.23 |
| Largest subject's share of the objects; share of the six T1D subjects | 22% (subject 6356); 4.8% | 23%; 4.6% |
| Zero point | one object, `6516_Islet_19` | one object, `112_Islet_41` |

The plan names five causes in `pubapp/python/paga_pseudotime.py` and the release fit scripts:

1. Every input was divided by the intra endocrine cell count, so peri inputs tracked object size.
   Measurement: Spearman −0.84 with the endocrine cell count in the first fit. The plan also gives
   Spearman −0.89 for the peri Exocrine Acinar ratio `log1p(cells / intra endocrine cells)` as a
   value that "tracks size".
2. Inputs were not standardized, so cosine distance followed the largest columns. Measurement: two
   peri inputs held 50% and 24% of the squared input norm.
3. Nothing was weighted by subject. Graph, scale and zero point followed the subjects with the most
   objects. Measurement: one subject held 22% of the objects and the six T1D subjects 4.8%.
4. Direction came from one root object. Measurement: in the root audit one end of the axis shared
   no objects with the full fit when subject 112, 6533 or 6549 was left out, and in 57 of 64
   subject-balanced refits.
5. Zeros shared by small objects counted as similarity. The plan gives no separate number for this
   cause.

The plan also records why another graph fit was not used. A diffusion pseudotime on standardized
inputs changed order when one subject was left out (Spearman 0.68) or one input was left out (0.56).
The order is therefore defined explicitly, with fixed subject weights and fixed feature weights.

A first version of the method compared each object with size-matched objects of all subjects. An
independent re-implementation found a size association inside subjects: Spearman of the score with
the endocrine cell count was −0.31 in ND subjects and +0.26 in T1D subjects (plan). The registered
method compares with ND subjects only. Its registered value inside ND subjects is +0.037 (ready, guard
`reference_donor_size_spearman_abs_mean`).

### The method

Input table: `barlow_islet_features.csv`, one row per anatomical Islet or EndocrineCluster. Columns
used: `qupath_object_id` (object UUID), `case_id`, `donor_status`, `eligible_pair_current`,
`n_endocrine_core`, `total_cells_core`, `total_cells_peri`, `core_area_um2`, `n_core_<class>` and
`n_peri_<class>`. Column names keep `core` and `peri`. The text says intra and peri (0–20 µm). The
registered object table carries `n_endocrine_core` as `n_typed_intra_endocrine` and `core_area_um2`
as `area_um2`.

1. **Objects.** Rows with `eligible_pair_current` true and `n_core_Beta cell` above 0, sorted by
   `qupath_object_id` in byte order. That is 2,039 objects from 20 subjects: ND 1,167, Aab+ 775,
   T1D 97. There is no minimum cell count.
2. **Nine fractions.** Endocrine inputs, intra: `n_core_X / n_endocrine_core` for Endocrine Beta,
   Endocrine Alpha, Endocrine Delta and Endocrine CHGA⁺ hormone-negative. Immune inputs, intra +
   peri (0–20 µm): `(n_core_X + n_peri_X) / (total_cells_core + total_cells_peri)` for T Cell
   CD8a⁺, T Cell CD4⁺, B Cell, Macrophage Gal3⁺ and Macrophage Gal3⁻.
3. **Weights.** The reference objects are the objects of ND subjects: 7 subjects, 1,167 objects. The
   reference weight of a reference object is 1 / (number of reference objects of its subject),
   divided by the sum over all reference objects. Each ND subject then totals 1/7. The subject weight
   of any object is 1 / (number of fitted objects of its subject), divided by the sum over all
   objects. Each subject then totals 1/20.
4. **Two size planes.** Each plane has two coordinates. Each coordinate is standardized over all
   fitted objects: subtract the mean and divide by the population SD (divisor n). Endocrine plane:
   (ln `n_endocrine_core`, ln `core_area_um2`). Immune plane:
   (ln(`total_cells_core` + `total_cells_peri`), ln `core_area_um2`). Distance is the squared
   Euclidean distance in the plane.
5. **Comparison set** of object i in a plane. Take the reference objects whose subject differs from
   the subject of i. An ND object therefore never meets its own subject, itself included. Order them
   by distance to i, nearest first, ties by UUID order. Keep the first 200. Exception, in the
   endocrine plane only: when `n_endocrine_core` of i is 1, 2 or 3 and at least 30 reference
   objects of other subjects have exactly that count, the comparison set is all of those objects,
   without the limit of 200.
6. **Percentile** of i for one input: p = (sum of the reference weights of set members with a
   smaller fraction + half the sum of the reference weights of set members with an equal fraction)
   / (sum of the reference weights of the set). Endocrine inputs use the endocrine plane's set.
   Immune inputs use the immune plane's set.
7. **Normal score.** z = the standard normal quantile of p, with p limited to [0.001, 0.999]. Then
   z is limited to [−3, 3].
8. **Centre.** c_j = the sum over the reference objects of reference weight × z_j. This is the ND
   mean of input j.
9. **Signed value.** s_j = (z_j − c_j) × direction_j. The direction is −1 for Endocrine Beta and +1
   for the other eight inputs.
10. **Half sums and scales.** g_E is the sum of the four endocrine s_j. g_I is the sum of the five
    immune s_j. The scale of a half is sqrt(Σ_i w_i (g_i − Σ_k w_k g_k)²) with the subject weights w.
    Half-score = g / scale. Registered scales: endocrine 2.5897, immune 3.2183 (ready,
    `half_scales`).
11. **Score** = (endocrine half-score + immune half-score) / 2, rounded to 9 decimals. 0 is the ND
    mean.
12. **Pseudotime** of i = the sum of the subject weights of objects with a smaller score + half the
    sum of the subject weights of objects with an equal score, itself included. The range is 0 to 1.

Diagnosis is used once, to name the ND reference subjects. The ordering has no graph and no root.

Direction, as a definition: with the other inputs held fixed, the score of an object is higher
when its Endocrine Beta share ranks lower, and when its fraction of any other input ranks higher,
among ND objects of similar size. The inputs of a half share one denominator, so one added or
removed cell changes several inputs at once. An added immune cell raises the fraction of its class
and lowers every other immune fraction that is above zero. `one_cell_shift` records the largest
combined change.

The settings are registered in ready, `settings`: 200 neighbours; exact matching of the endocrine
count up to 3 cells when at least 30 reference objects exist; percentile limits 0.001 and 0.999;
normal score limit 3; 9 decimals; reference status ND.

Inputs (ready: `inputs`, `measurements.input_share_of_score_variance`,
`measurements.leave_one_input_out_spearman`, `feature_results[].percent_objects_present`):

| Input | Source class | Column | Half | Direction | ND mean of the normal score | Share of the score variance | Spearman with the score when the input is left out | Objects holding the class (%) |
|---|---|---|---|---:|---:|---:|---:|---:|
| Endocrine Beta | `Beta cell` | `z_beta` | endocrine | −1 | −0.0427 | 0.209 | 0.9912 | 100.0 |
| Endocrine Alpha | `Alpha cell` | `z_alpha` | endocrine | +1 | +0.0832 | 0.162 | 0.9540 | 50.1 |
| Endocrine Delta | `Delta cell` | `z_delta` | endocrine | +1 | +0.0318 | 0.054 | 0.9586 | 54.8 |
| Endocrine CHGA⁺ hormone-negative | `CHGA+ hormone-negative` | `z_chga` | endocrine | +1 | +0.0602 | 0.075 | 0.9696 | 16.0 |
| T Cell CD8a⁺ | `CD8a Tcell` | `z_cd8a_t` | immune | +1 | +0.0844 | 0.178 | 0.9676 | 22.3 |
| T Cell CD4⁺ | `CD4 Tcell` | `z_cd4_t` | immune | +1 | +0.0926 | 0.105 | 0.9742 | 22.0 |
| B Cell | `B cell` | `z_b` | immune | +1 | +0.0249 | 0.048 | 0.9918 | 4.4 |
| Macrophage Gal3⁺ | `Macrophage_LGALS3+` | `z_macrophage_gal3_pos` | immune | +1 | +0.0924 | 0.092 | 0.9611 | 42.0 |
| Macrophage Gal3⁻ | `Macrophage_LGALS3-` | `z_macrophage_gal3_neg` | immune | +1 | +0.0595 | 0.077 | 0.9465 | 74.5 |

The share of the score variance is the input's share of the subject-weighted variance of the score.
The four endocrine shares sum to 0.500 and the five immune shares to 0.500. The two half-scores
have Spearman 0.035 across the objects (`measurements.spearman_between_halves`) and subject-weighted
correlation 0.276 (`measurements.donor_weighted_correlation_between_halves`).

Registered columns of the object table:

| Column | Definition |
|---|---|
| `pseudotime_raw` | the score of step 11 |
| `pseudotime_rank` | the pseudotime of step 12 |
| `score_endocrine`, `score_immune` | the two half-scores of step 10 |
| `donor_weight` | the subject weight of step 3, the object's share of the axis |
| `z_beta` to `z_macrophage_gal3_neg` | the nine normal scores of step 7, not centred |
| `few_endocrine_cells` | `n_endocrine_core` is 1 or 2 |
| `outside_nd_size_range` | `n_endocrine_core`, or the total of intra and peri cells, lies outside the lowest-to-highest range of the ND objects |
| `one_cell_shift` | the largest absolute change of the object's pseudotime when one of its cells is added, removed or called another input class, while its comparison sets, the reference fractions, the centres, the scales and every other object stay fixed |
| `paga_x`, `paga_y`, `paga_cluster` | the display graph (see below) |

`one_cell_shift` covers 16 changes (ready, `measurements.one_cell_changes`): one cell of each of
the five immune input classes added, one removed; one Endocrine Beta cell called Endocrine Alpha,
Endocrine Delta or Endocrine CHGA⁺ hormone-negative, where the object keeps at least one Endocrine
Beta cell; and one cell of those three classes called Endocrine Beta.

Checks of the registered values, made without the producer's code (verification):

| Check | Value | Key |
|---|---:|---|
| Distinct scores among the 2,039 objects | 2,036 | `distinct_scores` |
| Lowest and highest pseudotime | 0.000347 and 0.999038 | `pseudotime_range` |
| ND-weighted mean of the score | −9.4e-12 | `nd_weighted_mean_score` |
| Largest error of the pseudotime rebuilt from the score and the subject weights | 1.1e-16 | `max_abs_percentile_error` |
| Largest error of the half-scores rebuilt from the nine normal scores | 8.9e-16 | `max_abs_half_score_error` |
| Largest error of the ND means | 6.9e-17 | `max_abs_reference_mean_error` |

### Rebuild guards

The producer measures fourteen guards and exits with a non-zero status when one is outside its
limit. All fourteen passed (ready, `guards_passed`). The limits were set after seeing the values of
the first fit. They protect rebuilds only. They are not evidence that the order is right.

| Guard (ready, `guards`) | What is measured | Value | Limit |
|---|---|---:|---:|
| `leave_one_donor_out_min_spearman` | Each subject is left out in turn and everything is refitted. Lowest Spearman of the refitted score with the registered score over the remaining objects. | 0.9948 | ≥ 0.98 |
| `leave_one_donor_out_max_object_change` | Same refits. Largest change of one object's subject-balanced percentile among the remaining objects. | 0.1274 | ≤ 0.20 |
| `leave_one_donor_out_max_p95_change` | Same refits. Highest 95th percentile of that change over the 20 refits. | 0.0523 | ≤ 0.08 |
| `leave_one_input_out_min_spearman` | Each input is dropped in turn and its half is rescaled. Lowest Spearman with the registered score. | 0.9465 | ≥ 0.90 |
| `largest_input_share` | Largest share of one input in the subject-weighted variance of the score. | 0.2087 | ≤ 0.25 |
| `reference_donor_size_spearman_abs_mean` | Inside each ND subject: Spearman of the score with the typed intra endocrine cell count. Absolute value of the mean over the 7 ND subjects. | 0.0367 | ≤ 0.10 |
| `no_effect_rejection_rate` | No-effect simulation. Share of the 1,000 datasets with Kruskal-Wallis H on the subject medians above 5.991, the asymptotic 5% point for three groups. | 0.0450 | ≤ 0.08 |
| `no_effect_status_median_min` | Same simulation. Lowest of the three state means of the subject median pseudotime. | 0.4961 | ≥ 0.47 |
| `no_effect_status_median_max` | Same simulation. Highest of the three state means. | 0.5057 | ≤ 0.53 |
| `no_effect_size_class_min` | Same simulation. Lowest mean pseudotime among seven classes of the endocrine cell count (six from December 7, section 14). | 0.4760 | ≥ 0.45 |
| `no_effect_size_class_max` | Same simulation. Highest mean pseudotime among the seven classes (six from December 7). | 0.5340 | ≤ 0.55 |
| `variant_min_spearman` | Nine setting variants are refitted. Lowest Spearman with the registered score. | 0.9774 | ≥ 0.95 |
| `tail_min_donors` | The objects with pseudotime 0.05 or below, and those with 0.95 or above. Lower subject count of the two tails. | 6 | ≥ 5 |
| `tail_max_donor_share` | Same tails. Largest share of a tail's subject weight held by one subject. | 0.3601 | ≤ 0.50 |

Leaving one subject out (ready, `measurements.leave_one_donor_out`; 20 refits, 38,741 object-refits):

| State of the omitted subject | Refits | Lowest Spearman (omitted subject) | Largest change of one object | Highest 95th percentile of the change | Objects moved more than 0.10 | Objects moved more than 0.05 |
|---|---:|---:|---:|---:|---:|---:|
| ND | 7 | 0.9948 (112) | 0.127 | 0.052 | 6 | 332 |
| Aab+ | 7 | 0.9997 (6521) | 0.035 | 0.014 | 0 | 0 |
| T1D | 6 | 0.9996 (6533) | 0.040 | 0.017 | 0 | 0 |

The six objects that moved more than 0.10 are in the refits without subject 112 (2), 6356 (3) and
6479 (1).

Setting variants (ready, `measurements.setting_variants`). The registered fit has H = 8.08.

| Setting changed | Spearman with the registered score | Kruskal-Wallis H on the subject medians |
|---|---:|---:|
| 150 neighbours | 0.9972 | 8.08 |
| 300 neighbours | 0.9969 | 8.67 |
| exact matching up to 2 endocrine cells | 0.9992 | 8.08 |
| exact matching up to 5 endocrine cells | 0.9991 | 8.34 |
| no exact matching | 0.9968 | 8.08 |
| size is the cell count only | 0.9967 | 8.62 |
| z-score in place of the percentile | 0.9774 | 8.63 |
| immune fractions of typed cells | 0.9979 | 8.62 |
| immune cells in peri only | 0.9857 | 8.93 |

No-effect simulation (ready, `measurements.no_effect_simulation`; 1,000 datasets). Every object
keeps its typed intra endocrine cell count and its total of intra and peri cells. Its endocrine
cells are drawn from the class proportions pooled over all fitted objects, redrawn until the object
holds an Endocrine Beta cell. Its immune cells are drawn from the pooled proportions of the five
immune classes among all intra and peri cells. No subject effect and no disease effect exists in
these datasets.

| | ND | Aab+ | T1D |
|---|---:|---:|---:|
| Mean subject median pseudotime | 0.496 | 0.506 | 0.496 |

| Typed intra endocrine cells | 1 | 2 | 3 to 5 | 6 to 10 | 11 to 30 | 31 to 100 | more than 100 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Mean pseudotime (subject-weighted) | 0.476 | 0.492 | 0.500 | 0.499 | 0.490 | 0.490 | 0.534 |

Tails (ready, `measurements.tails`):

| Tail | Objects | Subjects | Largest share of the tail held by one subject |
|---|---:|---:|---:|
| Pseudotime 0.05 or below | 110 | 12 | 0.278 |
| Pseudotime 0.95 or above | 22 | 6 | 0.360 |

### Limits of the axis

1. **Endocrine Beta composition is half of the score by design, so the Beta trend along the axis
   is built in.** The four endocrine shares of an object sum to one. Spearman of pseudotime with
   the Endocrine Beta share is −0.658 over all objects and −0.745 over the 903 objects with 10 or
   more typed intra endocrine cells (ready, `measurements.beta_share`; the count 903 is from
   objects). Median Endocrine Beta share of those 903 objects in ten equal groups ordered by their
   pseudotime:

   | Pseudotime decile | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
   |---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
   | Median Endocrine Beta share | 0.900 | 0.765 | 0.651 | 0.603 | 0.576 | 0.531 | 0.464 | 0.452 | 0.372 | 0.274 |

2. **One cell can move a small object far.** The median `one_cell_shift` is 0.217 (ready,
   `measurements.flags.median_one_cell_shift`). Its quartiles are 0.150 and 0.296, its maximum is
   0.472, and 89.7% of the objects have a value above 0.10 (objects). By kind of change (ready,
   `measurements.one_cell_changes`):

   | Change | Objects where the change is possible | Median change of pseudotime | Objects moving more than 0.10 (%) |
   |---|---:|---:|---:|
   | One T Cell CD8a⁺ cell added | 2,039 | +0.102 | 50.7 |
   | One T Cell CD8a⁺ cell removed | 455 | −0.067 | 33.2 |
   | One T Cell CD4⁺ cell added | 2,039 | +0.105 | 52.4 |
   | One T Cell CD4⁺ cell removed | 448 | −0.076 | 36.2 |
   | One B Cell added | 2,039 | +0.184 | 83.0 |
   | One B Cell removed | 89 | −0.096 | 48.3 |
   | One Macrophage Gal3⁺ cell added | 2,039 | +0.070 | 28.5 |
   | One Macrophage Gal3⁺ cell removed | 856 | −0.057 | 20.9 |
   | One Macrophage Gal3⁻ cell added | 2,039 | +0.031 | 3.9 |
   | One Macrophage Gal3⁻ cell removed | 1,519 | −0.029 | 4.1 |
   | One Endocrine Beta cell called Endocrine Alpha | 1,671 | +0.068 | 42.0 |
   | One Endocrine Alpha cell called Endocrine Beta | 1,021 | −0.026 | 16.8 |
   | One Endocrine Beta cell called Endocrine Delta | 1,671 | +0.059 | 38.3 |
   | One Endocrine Delta cell called Endocrine Beta | 1,117 | −0.036 | 20.3 |
   | One Endocrine Beta cell called Endocrine CHGA⁺ hormone-negative | 1,671 | +0.187 | 73.3 |
   | One Endocrine CHGA⁺ hormone-negative cell called Endocrine Beta | 326 | −0.101 | 50.0 |

   Median change by the object's typed intra endocrine cell count, with the number of objects in
   brackets (same key, `by_endocrine_count`):

   | Change | 2 endocrine cells | 3 to 5 | 6 to 10 | 11 to 30 | more than 30 |
   |---|---:|---:|---:|---:|---:|
   | One Endocrine Beta cell called Endocrine Alpha | +0.365 (252) | +0.211 (324) | +0.097 (235) | +0.042 (360) | +0.009 (500) |
   | One Endocrine Alpha cell called Endocrine Beta | −0.367 (30) | −0.171 (107) | −0.089 (124) | −0.038 (261) | −0.009 (499) |
   | One Endocrine Beta cell called Endocrine Delta | +0.331 (252) | +0.178 (324) | +0.084 (235) | +0.040 (360) | +0.013 (500) |
   | One Endocrine Delta cell called Endocrine Beta | −0.333 (53) | −0.170 (159) | −0.075 (132) | −0.041 (278) | −0.013 (495) |
   | One Endocrine Beta cell called Endocrine CHGA⁺ hormone-negative | +0.408 (252) | +0.302 (324) | +0.237 (235) | +0.145 (360) | +0.071 (500) |
   | One Endocrine CHGA⁺ hormone-negative cell called Endocrine Beta | −0.430 (17) | −0.315 (28) | −0.196 (16) | −0.171 (60) | −0.051 (205) |

3. **Objects with one endocrine cell are ordered by the immune half alone, and small objects
   cannot reach the ends of the axis.** 142 objects have one typed intra endocrine cell. That cell
   is an Endocrine Beta cell, and so is the one endocrine cell of every reference object they are
   compared with. All four endocrine percentiles are then 0.5. The 142 objects share one endocrine
   half-score, −0.0841, and their order follows the immune half-score exactly (Spearman 1.000).
   494 objects (24.2%) carry the flag `few_endocrine_cells` (ready, `measurements.flags`). By
   endocrine cell count (objects):

   | Typed intra endocrine cells | Objects | Lowest pseudotime | Highest pseudotime | Distinct endocrine half-scores | Median `one_cell_shift` |
   |---|---:|---:|---:|---:|---:|
   | 1 | 142 | 0.164 | 0.882 | 1 | 0.212 |
   | 2 | 352 | 0.088 | 0.942 | 24 | 0.386 |
   | 3 to 5 | 412 | 0.022 | 0.912 | 254 | 0.292 |
   | 6 to 10 | 258 | 0.007 | 0.964 | 257 | 0.227 |
   | 11 to 30 | 367 | 0.001 | 0.989 | 367 | 0.183 |
   | 31 to 100 | 316 | 0.000 | 0.999 | 316 | 0.172 |
   | more than 100 | 192 | 0.032 | 0.997 | 192 | 0.115 |

   The 110 objects with pseudotime 0.05 or below have at least 3 typed intra endocrine cells. The
   22 objects with pseudotime 0.95 or above have at least 6 (objects).

4. **In Aab+ and T1D subjects the score rises with object size.** Spearman of the score with the
   typed intra endocrine cell count inside each subject with 10 or more objects (ready,
   `measurements.size_association_within_donor`, `spearman_endocrine_count`):

   | State | Subjects with 10 or more objects | Mean Spearman | Lowest | Highest |
   |---|---:|---:|---:|---:|
   | ND | 7 | +0.037 | −0.182 | +0.301 |
   | Aab+ | 7 | +0.223 | −0.205 | +0.625 |
   | T1D | 3 | +0.569 | +0.401 | +0.830 |

   The subject table under limit 6 gives each subject's value. The plan reports that "a simulated
   shift of equal size at every object size gives +0.85: more cells give more resolution"
   (prototype; not registered).

5. **Immune classes are absent from many objects, so those inputs mostly record presence.** The
   last column of the inputs table gives the share of objects holding each class. The five immune
   classes are absent from 25.5% (Macrophage Gal3⁻) to 95.6% (B Cell) of the objects.

6. **Each subject is 1/20 of the axis, so subjects with few objects span a wide stretch per object.**
   An object's share of the axis is 1 / (20 × the objects of its subject). The 19 objects of T1D
   subjects 6550, 6551 and 6563 span 3/20 of the axis. The 454 objects of ND subject 6356 span 1/20.
   Subjects hold 5 to 454 objects, median 65.5 (subjects; ready, `retained_share_by_donor` and
   `measurements.size_association_within_donor`):

   | Subject | State | Objects on the axis | Eligible objects | Retained share | Share of the axis per object | Median pseudotime (quartiles) | Spearman of the score with the endocrine cell count |
   |---|---|---:|---:|---:|---:|---|---:|
   | 112 | ND | 273 | 359 | 0.760 | 0.00018 | 0.465 (0.246 to 0.642) | +0.301 |
   | 6090 | Aab+ | 188 | 257 | 0.732 | 0.00027 | 0.458 (0.294 to 0.621) | +0.020 |
   | 6232 | ND | 83 | 145 | 0.572 | 0.00060 | 0.518 (0.298 to 0.699) | +0.271 |
   | 6356 | ND | 454 | 573 | 0.792 | 0.00011 | 0.338 (0.191 to 0.519) | +0.078 |
   | 6450 | Aab+ | 26 | 253 | 0.103 | 0.00192 | 0.803 (0.741 to 0.920) | +0.500 |
   | 6479 | ND | 114 | 169 | 0.675 | 0.00044 | 0.260 (0.149 to 0.419) | −0.064 |
   | 6505 | Aab+ | 191 | 312 | 0.612 | 0.00026 | 0.430 (0.281 to 0.639) | +0.111 |
   | 6516 | ND | 92 | 155 | 0.594 | 0.00054 | 0.206 (0.067 to 0.437) | +0.010 |
   | 6520 | T1D | 21 | 199 | 0.106 | 0.00238 | 0.534 (0.436 to 0.731) | +0.401 |
   | 6521 | Aab+ | 18 | 137 | 0.131 | 0.00278 | 0.798 (0.646 to 0.854) | +0.625 |
   | 6533 | T1D | 39 | 322 | 0.121 | 0.00128 | 0.839 (0.659 to 0.931) | +0.477 |
   | 6534 | T1D | 18 | 460 | 0.039 | 0.00278 | 0.727 (0.523 to 0.970) | +0.830 |
   | 6538 | Aab+ | 72 | 104 | 0.692 | 0.00069 | 0.204 (0.040 to 0.493) | −0.205 |
   | 6539 | ND | 92 | 116 | 0.793 | 0.00054 | 0.286 (0.120 to 0.418) | −0.157 |
   | 6548 | ND | 59 | 87 | 0.678 | 0.00085 | 0.192 (0.088 to 0.389) | −0.182 |
   | 6549 | Aab+ | 221 | 313 | 0.706 | 0.00023 | 0.384 (0.202 to 0.599) | +0.178 |
   | 6550 | T1D | 7 | 97 | 0.072 | 0.00714 | 0.797 (0.365 to 0.857) | not computed |
   | 6551 | T1D | 5 | 191 | 0.026 | 0.01000 | 0.896 (0.874 to 0.931) | not computed |
   | 6558 | Aab+ | 59 | 101 | 0.584 | 0.00085 | 0.533 (0.360 to 0.676) | +0.335 |
   | 6563 | T1D | 7 | 285 | 0.025 | 0.00714 | 0.426 (0.292 to 0.644) | not computed |

   "Eligible objects" are the subject's composition objects. "Retained share" is objects on the axis
   divided by eligible objects.

7. **Some objects lie outside the ND size range.** 23 objects carry the flag
   `outside_nd_size_range`: 16 from Aab+ subjects and 7 from T1D subjects (ready, `measurements.flags`;
   the split by state is from objects). 15 of them have more typed intra endocrine cells than any
   ND object; the ND range is 1 to 448. All 23 lie outside the ND range of intra plus peri cells,
   5 to 677: 21 above it and 2 below it. They are ranked against the nearest ND objects in the
   size plane, which are the largest or the smallest ND objects.

8. **Peri regions of neighbouring objects overlap.** The plan reports that 38% of the objects share
   a peri cell with another object of the cohort (not registered). Such a cell is counted in the
   peri cells of both objects.

9. **Only objects with a typed intra β cell are on the axis.** Share of the composition objects on
   the axis (yield):

   | State | Object class | Eligible objects | Objects on the axis | On the axis (%) |
   |---|---|---:|---:|---:|
   | ND | Islet | 448 | 441 | 98.4 |
   | ND | Cluster | 1,156 | 726 | 62.8 |
   | ND | both | 1,604 | 1,167 | 72.8 |
   | Aab+ | Islet | 462 | 382 | 82.7 |
   | Aab+ | Cluster | 1,015 | 393 | 38.7 |
   | Aab+ | both | 1,477 | 775 | 52.5 |
   | T1D | Islet | 226 | 49 | 21.7 |
   | T1D | Cluster | 1,328 | 48 | 3.6 |
   | T1D | both | 1,554 | 97 | 6.2 |
   | all | Islet | 1,136 | 872 | 76.8 |
   | all | Cluster | 3,499 | 1,167 | 33.4 |
   | all | both | 4,635 | 2,039 | 44.0 |

   Subject 6533 holds 24 of the 49 T1D Islets on the axis (yield by subject).

10. **The disease-state p values are descriptive.** The inputs, their directions, the reference and
    the weights were chosen with the group medians visible. See the next subsection.

### Disease-state measurements

These are measurements. The registered note reads: "Reported, not used to choose or gate anything.
The design was chosen with the group medians visible." (ready, `measurements.disease_states.note`).

Each subject contributes one value, the median pseudotime of its objects (ready,
`measurements.disease_states.donor_median_by_status`):

| State | Subjects | Median of the subject medians | Lowest subject median | Highest subject median |
|---|---:|---:|---:|---:|
| ND | 7 | 0.286 | 0.192 | 0.518 |
| Aab+ | 7 | 0.458 | 0.204 | 0.803 |
| T1D | 6 | 0.762 | 0.426 | 0.896 |

Kruskal-Wallis test on the 20 subject medians, and the same test on the subject medians of each
half-score (ready, `measurements.relabelling_test`). In each of 20,000 draws the disease labels of
the subjects are reassigned at random, the ND reference is chosen again from the new labels and
everything is refitted. p = (draws reaching the observed H + 1) / (draws + 1).

| Statistic on the 20 subject medians | Observed H | Relabelled draws reaching it | Relabelling p |
|---|---:|---:|---:|
| Pseudotime | 8.080 | 173 of 20,000 | 0.0087 |
| Endocrine half-score | 4.060 | 1,973 of 20,000 | 0.0987 |
| Immune half-score | 6.337 | 464 of 20,000 | 0.0232 |

Of the 1,000 no-effect datasets, 1.4% reached H = 8.080 (ready,
`measurements.no_effect_simulation.share_reaching_observed_h`).

Exact two-sided Mann-Whitney tests on the subject medians of pseudotime (ready,
`measurements.disease_states.pairwise_exact_mann_whitney`):

| Pair | Exact Mann-Whitney p | Holm-adjusted p |
|---|---:|---:|
| ND and Aab+ | 0.1282 | 0.2564 |
| ND and T1D | 0.0047 | 0.0140 |
| Aab+ and T1D | 0.1807 | 0.2564 |

The same record also holds the asymptotic Kruskal-Wallis p, the Spearman correlation of the state
order with the subject medians and the share of objects below 0.5 by state.

### What the axis supports

One test per feature is registered against the score (ready, `feature_results`, 30 rows;
`feature_roles`).

**Applicable features.** Seven classes in three regions, 21 rows: Exocrine Acinar, Exocrine
Ductal, Endothelium Blood Vessel, Endothelium Lymphatic, Fibroblast, Neural and Stromal, each in
intra, peri (0–20 µm) and intra + peri (0–20 µm). The fraction of a class is its count in the
region divided by the region's cells outside the five immune input classes.

**Inputs.** The nine inputs are tested against the other half only: an endocrine input against the
immune half-score, an immune input against the endocrine half-score. An input's trend along the
whole score is built in and is not tested.

**Not tested** (ready, `feature_roles.not_tested`):

| Feature | Registered reason |
|---|---|
| Marker object means | "The mean over intra cells is fixed largely by the input classes." |
| INS intensity | "Not acquired for quantitative comparison (owner, 2026-10-26)." |
| Unresolved identity, Panel undetected | "A disposition, not a cell class." |
| Endocrine, Immune, Vascular | "Generic labels without a subtype." (December 4 registered text) |

For the marker means the plan adds two measurements: a median 96% of an object's intra cells belong
to the input classes, and a surrogate built from class shares alone reproduced 10 of 19 marker
results (not registered).

**The test.**

1. The fraction is ranked as in steps 4 to 7, in the plane (ln denominator, ln `core_area_um2`),
   against the 200 nearest ND objects of other subjects. It becomes a normal score. An input uses its
   own normal score z_j.
2. In each subject with at least 15 objects, at least 5 of them holding the class: the partial
   correlation between that normal score and the score. Both are residualized by least squares on
   an intercept, ln(total cells intra + peri) and ln(`core_area_um2`).
3. Across subjects, at least 10 are needed: the median coefficient, the number of subjects with the
   sign of the median, the two-sided Wilcoxon signed-rank p, and the Benjamini-Hochberg q over all
   estimable rows.

**Calibration** (plan; prototype, not registered). On simulated classes unrelated to the score the
test rejected 0 to 5%. A plain within-subject Spearman test rejected up to 94%. That holds when the
class count scales with the stated denominator. When it scaled with all peri cells, rejection
reached 9 to 68%. The denominator is printed on the plot and in the CSV.

**Coverage.** T1D subjects 6550, 6551 and 6563 hold 7, 5 and 7 objects (subjects), below the minimum of
15. At most 3 of the 6 T1D subjects enter a test. The estimable rows rest on 12 to 17 subjects, 0 to 3
of them T1D.

**Result counts.** 17 of the 21 applicable rows are estimable. Endothelium Lymphatic in the three
regions and Neural in intra are not. 8 of the 9 input rows are estimable. B Cell is not. The
smallest q among the 25 estimable rows is 0.454, shared by six rows. No row has q below 0.05. The
smallest p is 0.023.

| Class | Region | Tested against | Objects holding the class (%) | Subjects (T1D) | Median r | Subjects with the sign of the median | p | q |
|---|---|---|---:|---:|---:|---:|---:|---:|
| Exocrine Acinar | intra | score | 29.7 | 17 (3) | +0.027 | 9 | 0.378 | 0.727 |
| Exocrine Ductal | intra | score | 7.4 | 14 (2) | +0.064 | 9 | 0.268 | 0.608 |
| Endothelium Blood Vessel | intra | score | 17.2 | 17 (3) | +0.002 | 9 | 0.927 | 1.000 |
| Endothelium Lymphatic | intra | score | 0.5 | 0 (0) | not estimable | | | |
| Fibroblast | intra | score | 9.6 | 12 (0) | +0.054 | 10 | 0.064 | 0.454 |
| Neural | intra | score | 2.4 | 3 (0) | not estimable | | | |
| Stromal | intra | score | 11.8 | 15 (1) | +0.065 | 9 | 0.151 | 0.541 |
| Exocrine Acinar | peri (0–20 µm) | score | 98.9 | 17 (3) | −0.056 | 10 | 0.098 | 0.454 |
| Exocrine Ductal | peri (0–20 µm) | score | 96.5 | 17 (3) | −0.063 | 9 | 0.678 | 1.000 |
| Endothelium Blood Vessel | peri (0–20 µm) | score | 37.5 | 17 (3) | −0.021 | 9 | 0.818 | 1.000 |
| Endothelium Lymphatic | peri (0–20 µm) | score | 1.5 | 2 (1) | not estimable | | | |
| Fibroblast | peri (0–20 µm) | score | 57.6 | 17 (3) | +0.035 | 12 | 0.109 | 0.454 |
| Neural | peri (0–20 µm) | score | 19.1 | 17 (3) | +0.040 | 10 | 0.579 | 1.000 |
| Stromal | peri (0–20 µm) | score | 62.0 | 17 (3) | +0.012 | 9 | 0.818 | 1.000 |
| Exocrine Acinar | intra + peri (0–20 µm) | score | 99.0 | 17 (3) | −0.110 | 11 | 0.023 | 0.454 |
| Exocrine Ductal | intra + peri (0–20 µm) | score | 96.5 | 17 (3) | −0.081 | 12 | 0.207 | 0.562 |
| Endothelium Blood Vessel | intra + peri (0–20 µm) | score | 42.6 | 17 (3) | −0.026 | 11 | 0.818 | 1.000 |
| Endothelium Lymphatic | intra + peri (0–20 µm) | score | 2.0 | 3 (1) | not estimable | | | |
| Fibroblast | intra + peri (0–20 µm) | score | 59.7 | 17 (3) | +0.046 | 10 | 0.225 | 0.562 |
| Neural | intra + peri (0–20 µm) | score | 20.4 | 17 (3) | +0.006 | 9 | 0.890 | 1.000 |
| Stromal | intra + peri (0–20 µm) | score | 63.8 | 17 (3) | +0.012 | 10 | 1.000 | 1.000 |
| Endocrine Beta (input) | intra | immune half-score | 100.0 | 17 (3) | +0.002 | 9 | 1.000 | 1.000 |
| Endocrine Alpha (input) | intra | immune half-score | 50.1 | 17 (3) | −0.003 | 10 | 0.890 | 1.000 |
| Endocrine Delta (input) | intra | immune half-score | 54.8 | 17 (3) | +0.028 | 10 | 0.747 | 1.000 |
| Endocrine CHGA⁺ hormone-negative (input) | intra | immune half-score | 16.0 | 14 (3) | −0.040 | 10 | 0.194 | 0.562 |
| T Cell CD8a⁺ (input) | intra + peri (0–20 µm) | endocrine half-score | 22.3 | 17 (3) | −0.009 | 9 | 0.963 | 1.000 |
| T Cell CD4⁺ (input) | intra + peri (0–20 µm) | endocrine half-score | 22.0 | 16 (3) | −0.016 | 10 | 0.375 | 0.727 |
| B Cell (input) | intra + peri (0–20 µm) | endocrine half-score | 4.4 | 5 (2) | not estimable | | | |
| Macrophage Gal3⁺ (input) | intra + peri (0–20 µm) | endocrine half-score | 42.0 | 17 (3) | +0.071 | 11 | 0.109 | 0.454 |
| Macrophage Gal3⁻ (input) | intra + peri (0–20 µm) | endocrine half-score | 74.5 | 17 (3) | −0.047 | 12 | 0.040 | 0.454 |

The registered reason for every row that is not estimable is "fewer than 10 subjects with at least
15 objects and 5 objects where the class is present".

### One axis over all object sizes, and section 10

Section 10 forbids putting `dpt_pseudotime_small` and `dpt_pseudotime_large` on one axis. Each was
an independent diffusion map with its own Harmony fit, its own root and its own divide-by-max
normalization. Equal values in the two columns were not comparable. That rule stands for those
columns.

The balanced score is one fit:

- One object set. All 2,039 objects are scored together. No stratum is fitted separately.
- One reference. Every input of every object is ranked against objects of the same seven ND subjects.
- One centre per input and one scale per half, computed over all objects (steps 8 and 10).
- One percentile over all objects with one set of subject weights (step 12).

Object size is handled inside the comparison sets (steps 4 and 5). An object is ranked against ND
objects of similar cell count and area. The exact-count rule for objects with 1 to 3 endocrine
cells changes which reference objects are in the set. It does not create a second scale: the
percentile, the centre and the scale are computed as for every other object.

Registered checks of this handling (ready):

| Check | Value | Key |
|---|---:|---|
| Mean pseudotime in the seven endocrine-count classes when no effect exists (December 7: six classes, 0.486 to 0.529) | 0.476 to 0.534 | `measurements.no_effect_simulation.mean_pseudotime_by_endocrine_count` |
| Spearman with the registered score: exact matching up to 2 cells, up to 5 cells, none | 0.9992, 0.9991, 0.9968 | `measurements.setting_variants` |
| Spearman with the registered score when the size plane holds the cell count only | 0.9967 | `measurements.setting_variants` |
| Mean Spearman of the score with the endocrine cell count inside ND subjects | +0.037 | `guards.reference_donor_size_spearman_abs_mean` |

One axis does not give the same resolution at every size. Limits 2, 3 and 4 above state what
differs for small objects.

### How to rebuild

The tracked files are the producer, `data/generation/uniform/balanced_pseudotime.py`, and the independent
reconstruction, `data/generation/uniform/reconstruct_balanced_pseudotime.R`. The wrappers named below
(`run_pinned.sh`, `run_fits.sh`, `fit.py`, `register.py`, `verify_fit.py`) are tracked at
`data/generation/uniform/v33/generation/pseudotime/` (last changed `7dd8a19`).

1. **Fit in the pinned image.** `data/generation/uniform/v33/generation/pseudotime/run_pinned.sh` starts image
   `e14329ba52d81dc85f65e6fd13023a8bb0ac47cbfd9ee37c04ad8681ea4068c2` with
   `podman run --network none --read-only`, one thread for OpenMP, OpenBLAS, MKL and numba, and 14
   worker processes (`BALANCED_WORKERS`). The source table and the producer are mounted read-only.
   `fit.py` asserts scanpy 1.12.3, fa2-modified 0.4 and the sha256 of the source table. It then
   calls the producer's `main()` with the arguments of this command:

   ```bash
   python data/generation/uniform/balanced_pseudotime.py \
     --features barlow_islet_features.csv --out <dir> --graph --workers 14
   ```

   The producer writes `balanced_object_scores.csv`, `balanced_donors.csv`,
   `balanced_features.csv` and `balanced_ready.json` into `analysis/fit/`. It prints
   `guards passed` and exits 0, or prints `GUARDS OUTSIDE THEIR LIMITS:` with the guard names and
   exits 1. The registered run took 3 min 44 s (`analysis/fit/run.log`). The producer's inputs, outputs and options are described in `data/generation/balanced_pseudotime.py`.
2. **Register.** `python data/generation/register.py register nd_reference_balanced_percentile` checks the
   hashes of the inputs, of the fit files and of the producer, and requires every guard to have
   passed. It writes the eight workbook tables and `workbook_ready.json` into `analysis/`. Three
   tables change: objects, subjects and the subject model. Five are copied byte for byte from the
   predecessor release: `workbook_leiden_stability.csv`, `workbook_endpoints.csv`,
   `workbook_contrasts.csv`, `workbook_cluster_composition.csv` and `workbook_marker_profiles.csv`.
   The object roster, the UMAP, the composition Leiden clusters and the endocrine fractions are
   the predecessor's.
3. **Verify.** `python data/generation/verify_fit.py` reopens the registered files without the producer's
   code. It writes `trajectory_science_verification.json` and the two yield tables. Its registered
   checks: counts; cohort recounted from the source table; excluded objects empty; equal subject
   totals; percentile rebuilt from score and weights; halves rebuilt from the nine input scores;
   zero is the ND mean; roster, UMAP, Leiden and fractions equal the predecessor; five unchanged
   tables byte-identical.
4. **Reconstruct independently.**

   ```bash
   Rscript data/generation/uniform/reconstruct_balanced_pseudotime.R \
     --features barlow_islet_features.csv \
     --objects workbook_object_scores.csv \
     --donors workbook_donor_scores.csv \
     --ready workbook_ready.json \
     --out receipt.json [--model workbook_model.csv]
   ```

   The script recomputes the method from the source table in base R with jsonlite. It shares no
   code with the producer. It compares its values with the registered tables by object UUID and by
   subject at a tolerance of 1e-9, prints one line per comparison and writes a receipt. With
   `--model` it also compares the subject-level model table. Exit status: 0 when every comparison
   passes, 1 when one fails or the method cannot be applied, 2 on a usage error. It does not
   compare the display graph, the composition embedding, the five unchanged tables, the subject
   metadata, or the measurements that rest on random draws or on other settings. The receipt lists
   what was not compared. The script rounds its score to 9 decimals, as step 11 does, before it
   computes the pseudotime. A run against the registered files on 2026-12-04 passed every
   comparison.

Random draws. The score and the pseudotime use no random numbers. The relabelling test (20,000
draws) and the no-effect simulation (1,000 datasets) use seed 20261204 (ready, `settings`). The
draws are split into 40 fixed chunks with one seed stream each, so the result does not depend on
the number of workers. The display graph is fitted on one thread with `random_state = 0`.

Software of the registered fit (ready, `fit.software` and `display_graph.software`): Python 3.12.3,
numpy 2.3.5, pandas 2.3.3, scipy 1.16.3; scanpy 1.12.3, anndata 0.12.6, igraph 1.0.0, leidenalg
0.12.0, fa2-modified 0.4.

The December 7 refit (section 14) ran the same four steps on the reprocessed generation with
`data/generation/uniform/v33/generation/pseudotime/run_pseudotime.sh`, from committed code.

### The display graph and what it is not

The PAGA card draws a registered picture of the two half-scores. The producer builds it with
`--graph` (ready, `display_graph`):

| Step | Setting |
|---|---|
| Input | the two half-scores of the 2,039 objects |
| Neighbour graph | 15 nearest neighbours, Euclidean distance |
| Clusters | Leiden at resolution 1: 26 clusters |
| Abstraction | PAGA on those clusters: 65 cluster links |
| Layout | ForceAtlas2 started from the PAGA positions (`X_draw_graph_fa`), fitted on one thread |
| Registered columns | `paga_x`, `paga_y`, `paga_cluster` |

| Measurement of the picture | Value | Key |
|---|---:|---|
| Mean share of an object's 15 nearest neighbours in half-score space that are also among its 15 nearest in the layout | 0.729 | `share_of_neighbours_kept_on_screen` |
| R² of a plane fitted to the score over the two layout coordinates | 0.786 | `r_squared_score_on_layout` |

What it is not:

- It does not order the objects. The order is the score alone.
- It is not evidence for the score. It is drawn from the score's own two components. The
  registered note reads: "A picture of the two half-scores. It does not order the objects and is
  not evidence for the score."
- Its clusters are Leiden clusters of the two half-scores. They are not the composition Leiden
  clusters of the UMAP cards (`leiden_cluster`, registered resolution 0.8).
- It has no root, no arrow and no pinned object.
- Its coordinates have no units. Only relative position can be read.

### What the app shows

The app reads the registered values and fits nothing. The interfaces are described in
[`statistics.md`](statistics.md). In short:

- `trajectory_registered()` in `R/paga_layout.R` is the only way the app obtains pseudotime or the
  layout. It returns the table of `workbook_default_graph()` in `R/workbook_analysis.R`, or NULL
  when the registered files are absent. It never starts a fit.
- The x axis is the pseudotime ("Subject-balanced percentile", the default) or the score ("Score").
- The y axis is the cell-type ratio (the default) or a marker mean; the cell-type fraction choice
  was removed (`9b9d8eb`). The line under the scatter always reads "Marker means and cell-type
  ratios are not tested against the score."
- The status line gives the eligible objects, the objects on the axis and the subjects: 3,713, 1,876
  and 19 on the served generation9 registration (4,635, 2,039 and 20 on December 4).
- The hover of a point adds its largest one-cell shift and its two flags.
- Trend lines, the status strips and the heatmap use the subject weights.
- "Pseudotime by subject" shows one box per subject with the subject median and the subject's retained
  share.
- The PAGA card shows the display graph above. No root is marked.
- `python/paga_pseudotime.py`, the destiny fit `compute_barlow_pseudotime()` in
  `R/barlow_pseudotime.R`, and `compute_scanpy_pseudotime()` and `compute_paga_layout()` in
  `R/paga_layout.R` remain in the tree as the unused live engine. Nothing reachable from `app.R`
  or a module calls them. `barlow_features()` in `R/barlow_pseudotime.R` stays in use: it serves
  the feature table of the cell-type fractions and ratios.

## 14. December 7 refit under the endocrine object class rule, 2026-12-07

This refit was served until the generation9 registration of 2026-12-09 (section 15). The method, its settings, its seed and its guards are those of section 13; section 13 keeps the values of the December 4 registration. This section gives the values of both registrations side by side. It states methods, definitions and measurements. It does not say what a measurement means for disease.

### What changed

- **Object classes (owner rule, 2026-12-07).** An object's class is assigned from its intra cells that pass cell QC and are typed Beta, Alpha, Delta or CHGA⁺ hormone-negative: none, no class (disposition `no_qc_endocrine_cell`; kept in the object call and the QuPath project, not served); one, EndocrineSingle; two or more, Islet when the core area is at least 962 µm², otherwise EndocrineCluster. The served December 4 classes counted all cell outlines. `docs/data-reference.md` gives the rule and the before-and-after counts. The source table of the fit holds the anatomical Islets and EndocrineClusters, so it has 3,851 rows instead of 5,011.
- **Objects cut by the acquisition edge (owner decision, 2026-12-07).** The 304 objects whose core the corrected edge audit marks incomplete keep their December 4 class in the scientific tables and are neither counted nor served. None of them was a composition object on December 4: an incomplete intra region already excluded each one. They leave the source table of the fit and the denominator of `chga_hormone_negative`.
- **One-cell size class dropped (owner decision, 2026-12-07).** No Islet or EndocrineCluster holds one QC-passing endocrine cell, so the no-effect simulation's class of objects with one endocrine cell is empty; it was removed rather than left empty. Six classes remain: 2, 3 to 5, 6 to 10, 11 to 30, 31 to 100 and more than 100. The guard limits are unchanged.
- **Ties at the score precision (correction).** The rank statistics between subjects (Kruskal-Wallis H, the status-order Spearman and the exact Mann-Whitney tests) use subject medians rounded to the score's 9 decimals, in the producer and in the reconstruction. Before, two subject medians equal at that precision could be split by a rounding difference of about 1e-16 and ranked apart. The reconstruction also lists size associations for subjects with 10 or more objects, as the method states; it had used 15.
- **Effect of the two producer changes alone.** The December 7 producer was run on the December 4 source table. The eight workbook tables are byte-identical to the December 4 registration. Its receipt differs in the producer and fit hashes, in the no-effect size-class minimum (the one-cell class held the lowest mean, 0.4760; without it the minimum is 0.4896), and in the relabelling test's null draws: the endocrine-half Kruskal-Wallis H was reached by 1,963 instead of 1,973 of 20,000 draws (p 0.0982 instead of 0.0987), and the null means changed in the fourth to sixth decimal.

### Registered files

The refit was built and registered in the generation's `pseudotime/analysis/` (the December 7 work directory is not present in this checkout) by `data/generation/uniform/v33/generation/pseudotime/run_pseudotime.sh`.

| File | Content | sha256 |
|---|---|---|
| `analysis/workbook_object_scores.csv` (historical) | 3,850 rows, one per composition object | `d39f371f6bae6a76a38b3720d814d4dcd6c82ee7ef25a793aafea2898bb96170` |
| `analysis/workbook_donor_scores.csv` | 20 rows, one per subject | `2c9c7aeda76a7c4c5338b49665efd201e29dc81149229ad1571d967bd777b574` |
| `analysis/workbook_ready.json` | method, settings, guards, measurements, feature results, hashes | `fb4da41bd3ab35f5fa8783a68f61043ef9e18cc585fb22c95c6835a0a18cac43` |
| `analysis-source/barlow_islet_features.csv` | source table of the fit, 3,851 rows | `50f1e1f007ce8d0a2242060aabe7020414ae641ab1ef7c3233cfe9f158abc49f` |

### Counts (ready)

| Quantity | December 4 | December 7 | Key |
|---|---|---|---|
| Rows of the source table (anatomical Islets and EndocrineClusters) | 5,011 | 3,851 | `n_objects` |
| Composition objects (`eligible_pair_current` true) (historical) | 4,635 | 3,850 | `n_composition_objects` |
| Objects on the axis (historical) | 2,039 | 1,897 | `n_fitted` |
| Objects on the axis, ND | 1,167 | 1,086 | `fitted_by_status` |
| Objects on the axis, Aab+ | 775 | 730 | `fitted_by_status` |
| Objects on the axis, T1D | 97 | 81 | `fitted_by_status` |
| Reference: ND subjects, objects | 7, 1,167 | 7, 1,086 | `reference` |
| Physically eligible tissue cells | 3,151,781 | 3,151,781 | `physically_eligible_tissue_cells` |
| Named intra endocrine cells of the composition objects | 105,433 | 94,331 | `named_intra_endocrine_cells` |

### Checks of the registered values (verification)

| Check | December 4 | December 7 | Key |
|---|---:|---:|---|
| Distinct scores | 2,036 | 1,892 | `distinct_scores` |
| Lowest pseudotime | 0.000347 | 0.000368 | `pseudotime_range` |
| Highest pseudotime | 0.999038 | 0.998864 | `pseudotime_range` |
| ND-weighted mean of the score | -9.4e-12 | -4.4e-12 | `nd_weighted_mean_score` |
| Largest error of the rebuilt pseudotime | 1.1e-16 | 1.1e-16 | `max_abs_percentile_error` |
| Largest error of the rebuilt half-scores | 8.9e-16 | 8.9e-16 | `max_abs_half_score_error` |
| Largest error of the ND means | 6.9e-17 | 1.4e-16 | `max_abs_reference_mean_error` |

The independent reconstruction (`data/generation/uniform/reconstruct_balanced_pseudotime.R`) passed 104 of 104 comparisons at a tolerance of 1e-09 (`independent_reconstruction.json`).

### Rebuild guards (ready, `guards`)

All fourteen guards passed in both registrations. The limits are unchanged.

| Guard | December 4 | December 7 | Limit |
|---|---:|---:|---|
| `leave_one_donor_out_min_spearman` | 0.9948 | 0.9949 | ≥ 0.98 |
| `leave_one_donor_out_max_object_change` | 0.1274 | 0.1246 | ≤ 0.2 |
| `leave_one_donor_out_max_p95_change` | 0.0523 | 0.0501 | ≤ 0.08 |
| `leave_one_input_out_min_spearman` | 0.9465 | 0.9484 | ≥ 0.9 |
| `largest_input_share` | 0.2087 | 0.2090 | ≤ 0.25 |
| `reference_donor_size_spearman_abs_mean` | 0.0367 | 0.0483 | ≤ 0.1 |
| `no_effect_rejection_rate` | 0.0450 | 0.0560 | ≤ 0.08 |
| `no_effect_status_median_min` | 0.4961 | 0.4916 | ≥ 0.47 |
| `no_effect_status_median_max` | 0.5057 | 0.5030 | ≤ 0.53 |
| `no_effect_size_class_min` | 0.4760 | 0.4859 | ≥ 0.45 |
| `no_effect_size_class_max` | 0.5340 | 0.5287 | ≤ 0.55 |
| `variant_min_spearman` | 0.9774 | 0.9793 | ≥ 0.95 |
| `tail_min_donors` | 6 | 5 | ≥ 5 |
| `tail_max_donor_share` | 0.3601 | 0.4255 | ≤ 0.5 |

`no_effect_size_class_min` and `no_effect_size_class_max` are taken over seven classes on December 4 and over six on December 7.

### Leaving one subject out (ready, `measurements.leave_one_donor_out`)

December 4: 20 refits, 38,741 object-refits. December 7: 20 refits, 36,043 object-refits.

| State of the omitted subject | Refits | Lowest Spearman (omitted subject) | Largest change of one object | Highest 95th percentile of the change | Objects moved more than 0.10 | Objects moved more than 0.05 |
|---|---:|---:|---:|---:|---:|---:|
| ND, December 4 | 7 | 0.9948 (112) | 0.127 | 0.052 | 6 | 332 |
| ND, December 7 | 7 | 0.9949 (112) | 0.125 | 0.050 | 3 | 289 |
| Aab+, December 4 | 7 | 0.9997 (6521) | 0.035 | 0.014 | 0 | 0 |
| Aab+, December 7 | 7 | 0.9997 (6521) | 0.040 | 0.014 | 0 | 0 |
| T1D, December 4 | 6 | 0.9996 (6533) | 0.040 | 0.017 | 0 | 0 |
| T1D, December 7 | 6 | 0.9995 (6533) | 0.044 | 0.018 | 0 | 0 |

### Setting variants (ready, `measurements.setting_variants`)

| Setting changed | Spearman, December 4 | Spearman, December 7 | H, December 4 | H, December 7 |
|---|---:|---:|---:|---:|
| 150 neighbours | 0.9972 | 0.9968 | 8.08 | 7.05 |
| 300 neighbours | 0.9969 | 0.9968 | 8.67 | 7.56 |
| exact matching up to 2 endocrine cells | 0.9992 | 0.9993 | 8.08 | 8.08 |
| exact matching up to 5 endocrine cells | 0.9991 | 0.9991 | 8.34 | 8.13 |
| no exact matching | 0.9968 | 0.9977 | 8.08 | 8.08 |
| size is the cell count only | 0.9967 | 0.9962 | 8.62 | 7.83 |
| z-score in place of the percentile | 0.9774 | 0.9793 | 8.63 | 7.81 |
| immune fractions of typed cells | 0.9979 | 0.9982 | 8.62 | 7.81 |
| immune cells in peri only | 0.9857 | 0.9865 | 8.93 | 7.81 |

### No-effect simulation (ready, `measurements.no_effect_simulation`)

| Quantity | December 4 | December 7 |
|---|---:|---:|
| Mean subject median pseudotime, ND | 0.496 | 0.492 |
| Mean subject median pseudotime, Aab+ | 0.506 | 0.502 |
| Mean subject median pseudotime, T1D | 0.496 | 0.503 |
| Datasets | 1,000 | 1,000 |
| Rejection rate (H above 5.991) | 0.045 | 0.056 |
| Share of datasets reaching the observed H | 0.014 | 0.025 |
| Mean status-order Spearman | 0.010 | 0.048 |

| Typed intra endocrine cells | Mean pseudotime, December 4 | Mean pseudotime, December 7 |
|---|---:|---:|
| 1 | 0.476 | class removed |
| 2 | 0.492 | 0.492 |
| 3 to 5 | 0.500 | 0.496 |
| 6 to 10 | 0.499 | 0.496 |
| 11 to 30 | 0.490 | 0.488 |
| 31 to 100 | 0.490 | 0.486 |
| more than 100 | 0.534 | 0.529 |

### Tails (ready, `measurements.tails`)

| Tail | Objects, Dec 4 | Objects, Dec 7 | Subjects, Dec 4 | Subjects, Dec 7 | Largest subject share, Dec 4 | Largest subject share, Dec 7 |
|---|---:|---:|---:|---:|---:|---:|
| Pseudotime 0.05 or below | 110 | 100 | 12 | 12 | 0.278 | 0.295 |
| Pseudotime 0.95 or above | 22 | 18 | 6 | 5 | 0.360 | 0.425 |

### Disease-state measurements (ready, `measurements.disease_states`)

| State | Subjects | Median of the subject medians (range), Dec 4 | Median of the subject medians (range), Dec 7 | % objects below 0.5, Dec 4 | % objects below 0.5, Dec 7 |
|---|---:|---:|---:|---:|---:|
| ND | 7 | 0.286 (0.192–0.518) | 0.276 (0.186–0.495) | 70.4 | 71.5 |
| Aab+ | 7 | 0.458 (0.204–0.803) | 0.443 (0.183–0.852) | 58.7 | 59.9 |
| T1D | 6 | 0.762 (0.426–0.896) | 0.819 (0.333–0.881) | 25.8 | 19.8 |

| Measurement | December 4 | December 7 |
|---|---:|---:|
| Kruskal-Wallis H on the subject medians | 8.080 | 7.556 |
| Asymptotic p | 0.0176 | 0.0229 |
| Exact Mann-Whitney p, ND vs Aab+ (Holm) | 0.1282 (0.2564) | 0.1649 (0.3298) |
| Exact Mann-Whitney p, ND vs T1D (Holm) | 0.0047 (0.0140) | 0.0047 (0.0140) |
| Exact Mann-Whitney p, Aab+ vs T1D (Holm) | 0.1807 (0.2564) | 0.2343 (0.3298) |

### Relabelling test (ready, `measurements.relabelling_test`)

Subject disease states relabelled 20,000 times (December 4: 20,000).

| Statistic | Observed, Dec 4 | Observed, Dec 7 | Draws reaching it, Dec 4 | Draws reaching it, Dec 7 | p, Dec 4 | p, Dec 7 |
|---|---:|---:|---:|---:|---:|---:|
| Kruskal-Wallis H | 8.0803 | 7.5558 | 173 | 231 | 0.0087 | 0.0116 |
| Status-order Spearman | 0.6521 | 0.6306 | 20 | 29 | 0.0010 | 0.0015 |
| Kruskal-Wallis H, endocrine half | 4.0598 | 4.0025 | 1,973 | 2,031 | 0.0987 | 0.1016 |
| Kruskal-Wallis H, immune half | 6.3367 | 8.0510 | 464 | 157 | 0.0232 | 0.0079 |

### One-cell changes (ready, `measurements.one_cell_changes`)

| Change | Objects, Dec 4 | Objects, Dec 7 | Median change, Dec 4 | Median change, Dec 7 | % moving > 0.10, Dec 4 | % moving > 0.10, Dec 7 |
|---|---:|---:|---:|---:|---:|---:|
| one CD8a Tcell added (historical) | 2,039 | 1,897 | +0.102 | +0.097 | 50.7 | 47.7 |
| one CD8a Tcell removed | 455 | 435 | -0.067 | -0.067 | 33.2 | 31.5 |
| one CD4 Tcell added (historical) | 2,039 | 1,897 | +0.105 | +0.098 | 52.4 | 48.7 |
| one CD4 Tcell removed | 448 | 429 | -0.076 | -0.075 | 36.2 | 31.0 |
| one B cell added (historical) | 2,039 | 1,897 | +0.184 | +0.174 | 83.0 | 84.2 |
| one B cell removed | 89 | 84 | -0.096 | -0.090 | 48.3 | 46.4 |
| one Macrophage_LGALS3+ added (historical) | 2,039 | 1,897 | +0.070 | +0.066 | 28.5 | 22.3 |
| one Macrophage_LGALS3+ removed | 856 | 816 | -0.057 | -0.055 | 20.9 | 16.7 |
| one Macrophage_LGALS3- added (historical) | 2,039 | 1,897 | +0.031 | +0.030 | 3.9 | 2.2 |
| one Macrophage_LGALS3- removed | 1,519 | 1,434 | -0.029 | -0.028 | 4.1 | 2.0 |
| one Beta cell called Alpha cell | 1,671 | 1,671 | +0.068 | +0.065 | 42.0 | 41.2 |
| one Alpha cell called Beta cell | 1,021 | 1,021 | -0.026 | -0.024 | 16.8 | 16.6 |
| one Beta cell called Delta cell | 1,671 | 1,671 | +0.059 | +0.058 | 38.3 | 37.9 |
| one Delta cell called Beta cell | 1,117 | 1,117 | -0.036 | -0.034 | 20.3 | 19.7 |
| one Beta cell called CHGA+ hormone-negative | 1,671 | 1,671 | +0.187 | +0.178 | 73.3 | 72.8 |
| one CHGA+ hormone-negative called Beta cell | 326 | 326 | -0.101 | -0.096 | 50.0 | 48.5 |

### Other registered measurements (ready, `measurements`)

| Measurement | December 4 | December 7 | Key |
|---|---:|---:|---|
| Spearman between the two half-scores | 0.0353 | 0.0393 | `spearman_between_halves` |
| Subject-weighted correlation between the halves | 0.2761 | 0.2801 | `donor_weighted_correlation_between_halves` |
| Spearman with the Beta share, all objects | -0.6585 | -0.6980 | `beta_share` |
| Spearman with the Beta share, 10 or more endocrine cells | -0.7446 | -0.7415 | `beta_share` |
| Objects flagged: few endocrine cells | 494 | 352 | `flags.few_endocrine_cells` |
| Objects flagged: outside the ND size range | 23 | 22 | `flags.outside_nd_size_range` |
| Objects flagged: outside the ND endocrine-count range | 15 | 15 | `flags.outside_nd_endocrine_count_range` |
| Objects flagged: outside the ND all-cell range | 23 | 22 | `flags.outside_nd_all_cell_range` |
| ND endocrine-count range | 1–448 | 2–448 | `flags` |
| Median one-cell shift | 0.217 | 0.206 | `flags` |

### Retained share by subject (ready, `retained_share_by_donor`)

The "Pseudotime by subject" card gives each subject's objects on the axis over the subject's composition objects (eligible Islets and EndocrineClusters). Singles are in neither count.

| Subject | State | On the axis / composition objects, Dec 4 | %, Dec 4 | On the axis / composition objects, Dec 7 | %, Dec 7 |
|---|---|---:|---:|---:|---:|
| 112 | ND | 273 / 359 | 76.0 | 258 / 326 | 79.1 |
| 6232 | ND | 83 / 145 | 57.2 | 80 / 126 | 63.5 |
| 6356 | ND | 454 / 573 | 79.2 | 422 / 505 | 83.6 |
| 6479 | ND | 114 / 169 | 67.5 | 103 / 144 | 71.5 |
| 6516 | ND | 92 / 155 | 59.4 | 87 / 133 | 65.4 |
| 6539 | ND | 92 / 116 | 79.3 | 81 / 92 | 88.0 |
| 6548 | ND | 59 / 87 | 67.8 | 55 / 75 | 73.3 |
| 6090 | Aab+ | 188 / 257 | 73.2 | 178 / 221 | 80.5 |
| 6450 | Aab+ | 26 / 253 | 10.3 | 22 / 192 | 11.5 |
| 6505 | Aab+ | 191 / 312 | 61.2 | 177 / 262 | 67.6 |
| 6521 | Aab+ | 18 / 137 | 13.1 | 15 / 120 | 12.5 |
| 6538 | Aab+ | 72 / 104 | 69.2 | 68 / 93 | 73.1 |
| 6549 | Aab+ | 221 / 313 | 70.6 | 213 / 283 | 75.3 |
| 6558 | Aab+ | 59 / 101 | 58.4 | 57 / 88 | 64.8 |
| 6520 | T1D | 21 / 199 | 10.6 | 17 / 148 | 11.5 |
| 6533 | T1D | 39 / 322 | 12.1 | 35 / 237 | 14.8 |
| 6534 | T1D | 18 / 460 | 3.9 | 14 / 356 | 3.9 |
| 6550 | T1D | 7 / 97 | 7.2 | 6 / 73 | 8.2 |
| 6551 | T1D | 5 / 191 | 2.6 | 5 / 152 | 3.3 |
| 6563 | T1D | 7 / 285 | 2.5 | 4 / 224 | 1.8 |

### Sources

| Registration | `workbook_ready.json` sha256 | Verification sha256 |
|---|---|---|
| December 4 | `5d59d53e649374917637a5d0b5a06c01e898c24e4ed7f975c69971c33b80f1ca` | `8778e6f7988eadee15efb9e7259ed55361492bdecc46ab11fd0f377af47a76f1` |
| December 7 | `fb4da41bd3ab35f5fa8783a68f61043ef9e18cc585fb22c95c6835a0a18cac43` | `f1c24034c4a7ba5fab259a5c07f4bedb9f2121b4716b42899c9ab321e7e15eda` |

## 15. Generation9 registration, served 2026-12-09

Served: the generation9 registration of `nd_reference_balanced_percentile` (2026-12-09; 1,876 of 3,713 objects, 19 subjects), in data `v33-data-20261209-bd4db94dec53` (generation9, candidate `955321d`, schema 5) of release `split-v33-prod-bd4db94dec53-9b9d8ebd`. The values below are those of `output/v33-generation9-balanced-955321d/analysis/workbook_ready.json` (sha256 `b054d248…`, the same in the fit and in the release). The method, its settings, its seed and its guards are those of section 13. Section 13 keeps the December 4 values and section 14 the December 7 values. This section states definitions and measurements. It does not say what a measurement means for disease.

### Counts (ready)

| Quantity | Generation9 | Key |
|---|---:|---|
| Rows of the source table | 3,714 | `n_objects` |
| Composition objects | 3,713 | `n_composition_objects` |
| Objects on the axis | 1,876 | `n_fitted` |
| Objects on the axis, ND | 1,081 | `fitted_by_status` |
| Objects on the axis, Aab+ | 718 | `fitted_by_status` |
| Objects on the axis, T1D | 77 | `fitted_by_status` |
| Reference: ND subjects | 7 | `reference` |
| Subjects on the axis | 19 | `n_donors` |
| Named intra endocrine cells of the composition objects | 95,080 | `named_intra_endocrine_cells` |

Each of the 19 subjects is 1/19 of the axis, whatever its number of objects. The fitted objects per subject range from 6 to 419 (`workbook_donor_scores.csv`, `n_objects`). Subject 6563 has 0 of 200 on the axis (`retained_share_by_donor`). The disease-state table (`measurements.disease_states`) has 5 T1D subjects; its Kruskal-Wallis H is 9.882 on the 19 subject medians.

### Display graph and guards

The registered display graph has 27 clusters and 65 links; 0.731 of the neighbours are kept and R² is 0.802. All 14 guards passed.

### What the app shows

- The x axis is the pseudotime ("Subject-balanced percentile", the default) or the score ("Score").
- The y axis is the cell-type ratio (the default) or a marker mean; there is no fraction choice.
- The status line reads `3,713 eligible objects | 1,876 on the axis (at least one typed intra β cell) | 19 subjects, each 1/19 of the axis`.
- "Pseudotime by subject" shows one box per subject with the subject median and the subject's retained share.
- The PAGA panels have no clinical or demographic colourings.
- Point size defaults to 3.7 and the confidence band on the trend lines is on.

### Not yet tabulated here

The remaining measurement tables of section 14 (checks of the registered values, leaving one subject out, setting variants, no-effect simulation, tails, relabelling test, one-cell changes, other measurements, retained share by subject) have no generation9 column in this document yet; read them from the `workbook_ready.json` named above.
