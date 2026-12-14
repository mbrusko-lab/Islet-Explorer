# Typing revision — 2026-11-05

Owner direction (2026-11-05): "The phenotyping has become convoluted and overly complex while underperforming. While
improving cell typing accuracy in human pancreas, revise the workflow and specific cell types identified", with two
rule corrections in the attached transcript (`~/Documents/PancFloydTyping.txt`): "Need to stop defining in Other by
CD31, B3TUBB, and GAP43, these get brought in after the centroid-in-annotations check" and "CD31 should not be used to
identify hematopoietic cells", and the direction to "finalize typing with approved rules" after the traced
GCG+/CHGA+ islet-core cell (`Aab_6450` `9c6b324c-a4f9-438b-a335-3749b32d67ce`) was deployed as Exocrine.

This revision is a historical 2026-11-05 diagnostic; current rules are in [cell eligibility](cell_eligibility_and_type_resolution_20261202.md) and [data provenance](../data/DATA_PROVENANCE.md). Nothing deployed changes until the
owner accepts a fresh HPG candidate; the preview below is a read-only local diagnostic under the workflow guide's
local-analysis rule.

## Measured failure inventory (deployed v2, 3,199,606 eligible cells)

| Finding | Count | Source |
|---|---|---|
| Natural named-endocrine cells demoted by the exact-v19-membership reconciliation | 2,472 (Exocrine 835, Unclassified 1,637), all hormone-positive, tag `endocrine_marker_positive` | component_selection_audit.json; docs/unclassified_component_review_20261103.json |
| Hormone-canary-positive cells (INS/GCG/SST) with a non-endocrine deployed label | 19,954 (Exocrine 8,607, Tissue 2,818, Unclassified 1,312, Doublet 940, Endothelium Blood Vessel 936, ...) | authoritative natural identity + deployed cell_types |
| T/B/Macrophage-labeled cells that are CD45-negative at the plain level | 58,961 of 228,818 (25.8%); 52.1% of CD68-CD163+LGALS3-CD4- | same |
| Macrophage-labeled cells with CD3e/CD8a canary signal; T-labeled with CD68/CD163 canary signal | 2,715; 4,070 (12.7% of CD8a Tcell) | same |
| CD31 carried as hematopoietic support (registry `shared_by`) and excluded from its own canary null | every CD31-positive cell's hematopoietic depth; `null_reference='Epithelial'` on all 20 images | registry CSV; canary_levels.csv |
| Nerve structure calls denied because GAP43 (a fellow Nerve marker) outranked B3TUBB | 392 cells (measured by the preview) | preview |
| Natural unnamed endocrine-object cells carrying their object's name | 7,798 (Islet 5,171, EndocrineCluster 1,712, EndocrineSingle 915) | component audit |

The reconciliation layer (exact v19 named membership, dual-pass resolution, endocrine barring) was an agent choice
under the 2026-11-02 delegation, not an owner ruling; the ledger marks it as such.

## The five revision decisions

| # | Decision | Implementing change | Provenance |
|---|---|---|---|
| R1 | No exact-v19-membership reconciliation in the revision candidate: natural current-rule labels stand | run identity.py without a `component_selection.json` binding (the overlay activates only by that manifest) | owner 2026-11-05 "finalize typing with approved rules"; the pin was an agent choice |
| R2 | CD31 carries no hematopoietic support, and leukocytes join CD31's canary null | registry CSV: CD31 `shared_by` emptied (canary.py derives both effects from that one cell) | owner 2026-11-05 verbatim ruling |
| R3 | T and Macrophage naming require CD45 positivity; a CD45-negative cell with T/myeloid markers keeps `Hematopoietic CD45-` (status `no_lineage_named`) | registry CSV: `requires=CD45` on CD3e, CD68, CD163 (the mechanism the owner's B-cell option (a) already uses) | agent choice under the 10-28 validation-criteria delegation; canonical: every leukocyte is CD45+ |
| R4 | An endocrine-object cell the rules leave unnamed is exported as explicit `Unclassified` (tag `endocrine_object_unnamed`; start class, status, tags retained), never under its object's name | identity.py, non-component runs | owner 2026-11-02 "there should never be unnamed endocrine definitions"; matches the deployed Unclassified display contract and the release validator |
| R5 | A structure call's top-marker comparison skips defining siblings of its own structure-only compartment that name no structure themselves — GAP43 no longer denies the B3TUBB Nerve call | identity.py structure step | owner 2026-11-05 "these get brought in after the centroid-in-annotations check" (method repair) |

The revision candidate also runs without the natural pass's v19 structure protection (that protection existed to hold
the pinned membership). Measured effect: exactly 1 cell.

**Unchanged, by owner ruling:** start class from the parent object; endocrine names only inside endocrine objects
(outside them hormone evidence stays a tag, per the 10-28 tile review); unique-highest-scaled-hormone naming; the
canary competition, margin 1, minimum depth 2, and the brightness + 0.15 interior-coverage tie rule; structure-only
Neural/Endothelial with the centroid / majority-area / marker-positive / top-marker conditions and Blood vessel >
Nerve > Lymphatic precedence; DG Lymphatic; despeckled REDSEA whole-cell positivity per image (Ki67 nucleus, membrane
folds only for differentiating CD3e/CD68/CD163/ECAD); macrophage profile labels; higher-marker T subtyping; B-cell
rule; no default class and no naming by top marker; conflict and doublet retention; calibration/context binding for
structure-only revisions. The mixed-measurement inventory (membrane folds vs whole-cell flags vs uncompensated-pixel
interior coverage) is owner-sanctioned and documented in the deep-read notes; no change.

## Preview method and self-test

`output/typing_revision_20261105/preview_revision.py` recomputes every cell's label from the stored evidence of the
authoritative natural v20 run (`output/v19_v20_component_comparison_20261102/endocrine/authoritative_run/typing/identity/`),
the archived v19 context (Nerve/Capillary geometry is identical across v19/v20; the archived v19 `levels.csv` carries
the deployed hormone rows), and the edited registry, reusing `identity.py`'s own `build_plan`/`placed` functions.

**Self-test: replaying the unrevised policy reproduces the natural labels for 3,199,606 of 3,199,606 cells (zero
mismatches)**, with coverage-settled ties and the DG Lymphatic structure calls adopted from the natural output
(their inputs are not on this workstation). Preview approximations, all tagged per cell and counted:

- 456 equal-depth ties whose depths changed under R2 cannot be settled without interior coverage: they keep the
  conflict label and the tag `tie_pending_coverage`; the HPG rerun settles them with the real tie rule.
- 39 cells newly named endocrine take their hormone subtype from an approximate per-image scale (archived v19 hormone
  levels + the base run's REDSEA p99.9); tag `subtype_scale_preview`.
- New Lymphatic structure calls on formerly protected cells cannot be previewed (DG context is HPG-side); the deployed
  hormone-canary Endothelium Lymphatic count is 49-50, bounding the effect.
- The stricter CD31 canary level (leukocytes in its null) changes only bookkeeping after R2 (CD31 supports no
  competition and the Blood-vessel call uses plain positivity), so the preview labels are exact with respect to it.

## Measured preview results (all 20 images)

| Metric | Deployed v2 | Revised preview |
|---|---|---|
| Named endocrine (4 types) | 110,721 | 113,144 (natural 113,116 + 39 newly named − 11: 10 hormone-positive ties pending coverage, 1 structure call) |
| Reconciliation demotions restored | — | 2,499 (incl. the traced cell: Exocrine → Alpha cell) |
| Endocrine labels outside endocrine objects | 0 | 0 |
| Hormone-canary cells not labeled endocrine | 19,954 | 17,954 (none Unclassified; Exocrine 7,874 — mostly `endocrine_outside_object` per the 10-28 ruling) |
| CD45-negative T/B/Macrophage labels | 58,961 (25.8%) | **0** |
| Hematopoietic CD45- (visible demotions) | 44,684 | 101,789 |
| Macrophage-labeled with T canary signal | 2,715 | 2,318 |
| T-labeled with myeloid canary signal | 4,070 | 3,791 |
| Conflicts / Doublets | 9,213 / 1,319 | 10,673 / 1,298 (456 ties pending coverage) |
| Unclassified | 7,398 | 7,799 (all unnamed endocrine-object members; none hormone-positive) |
| Object-class labels (Islet/EndocrineCluster/EndocrineSingle) | 0 (via pin) | 0 (via R4) |
| Neural | 17,372 | 17,733 (+392 GAP43-denied Nerve calls recovered, −31 object-residual) |
| Endothelium Blood Vessel / Lymphatic | 47,382 / 2,708 | 47,319 / 2,705 (= natural) |
| Tissue residual | 716,451 | 716,221 |
| Total label changes | — | 66,524 vs deployed; 69,368 vs natural |

Regression checks: the traced cell `9c6b324c…` (Aab_6450) is **Alpha cell** (deployed: Exocrine); the owner's repaired
T-cell case `1b2c9da1…` stays **CD8a Tcell** (CD45-positive). Per-image tables and full transition matrices:
`output/typing_revision_20261105/revision_summary.json`; per-cell labels:
`output/typing_revision_20261105/revised_labels/<image>.parquet`.

## Revised exported type list

Beta cell, Alpha cell, Delta cell, CHGA+ hormone-negative (inside endocrine objects only); Exocrine; CD8a Tcell,
CD4 Tcell, T cell (interim, owner decision pending on subtype-markerless T cells); B cell; the 12
CD68±CD163±Macrophage_LGALS3±CD4± profiles; Stromal; Endothelium Blood Vessel; Endothelium Lymphatic; Neural;
Hematopoietic CD45+; Hematopoietic CD45-; Conflict X/Y; Doublet suspected; Tissue (unnamed residual);
Unclassified (unnamed endocrine-object members, evidence retained). No label is new; membership shifts as measured
above. Owner decision inputs, reported without interpretation:

- Exocrine split (Ductal/Acinar) after the final run (Senior 09-18 premise differs on this panel): CK19 is positive in
  30.2% of revised Exocrine cells.
- R3 scope: the uniform CD45 requirement demotes 2,301 CD8a Tcell, 648 CD4 Tcell, 1,355 T cell and 53,672
  macrophage-profile cells (57,976 in all, by natural label under the 2026-11-06 carrier alignment; per-image samples
  in the review list). Scoping it to Myeloid only is one
  registry cell per T marker if the owner prefers after QuPath review.

## Acceptance path (per the standing HPG rule)

1. Owner QuPath review of the preview strata: `output/typing_revision_20261105/review_list/` —
   `restored_endocrine.csv` (all 2,499, incl. the traced cell), `cd45_demotions_sample.csv` (30 per image),
   `nerve_recovered.csv` (392), `newly_named_endocrine.csv` (37), `structure_hits_formerly_protected.csv` (1),
   `tie_pending_coverage.csv` (456), `hormone_canary_structure_labels.csv` (sampled) — coordinates are `x_um`/`y_um`
   against the deployed v2 QuPath project.
2. On approval: deliver the changed files (registry CSV, identity.py, ledger, this spec) to HPG per the
   changed-file rule; fresh candidate run from the sealed inputs: `canary.py` (CD31 rows change) and `identity.py`
   (no component binding) — `levels.py`, `area_coverage.py`, context and REDSEA are unchanged by this revision.
3. Review project via `review_project.py`; assembly declares `label_groups` with the four-name endocrine group
   (satisfies `validate_release_label_groups()`: no object-class labels, no boundary labels, Unclassified never
   endocrine); the owner's acceptance precedes any build/stage/promote.

Out of scope here, unchanged and still open: the corrected-cell measurement question (948 negative objects, REDSEA/
median-filter effects, near-zero-overlap Single assignments) documented in
[the classifier discrepancy trace](endocrine_classifier_discrepancy_20261102.md) — a separate owner-directed
reconciliation; and the DuckDB production remediation window (2026-11-10 UTC).

## 2026-11-06 — corrected cell-type names and marker-literature alignment

Owner, 2026-11-06: "I told you to correct the cell names" — the 2026-11-05 "revise the workflow and specific cell
types identified" covers the exported type list itself, which the first preview had left at the deployed vocabulary —
and "You also need to align the markers with the support in the scientific literature for their appropriate cell type
for detecting and supporting." Ledger § 2026-11-06.

### Final cell-type names (QuPath classes; data labels unchanged per the 10-28 display rule)

28 cell classes replace the 48 the v2 and first-revision projects showed (owner, 2026-11-06: "Restore subclasses" —
the 12 macrophage profile classes remain classes after a brief one-class collapse). Collapsed detail stays on every
cell in metadata (`phenotype_label`, `status`) and in the revised parquets. **Amended the same day** by
§ "proper literature-supported cell types" below: Exocrine splits into Exocrine Acinar / Exocrine Ductal, the four
T Cell CD4/CD8a permutations replace the three T classes, and Fibroblast is added — 31 cell classes.

| Final class | Collapses |
|---|---|
| Endocrine Beta / Alpha / Delta / CHGA⁺ hormone-negative | unchanged |
| Exocrine | unchanged (one label, Senior 09-18; CK19 is its ductal part — a Ductal split stays an owner option) |
| T Cell CD4⁺ / T Cell CD8a⁺ / B Cell | unchanged; the plain T Cell class is gone — a DN T-lineage cell takes the regular cascade (owner 2026-11-06, § ND T-level adjustment) |
| Macrophage CD68±CD163±LGALS3±CD4± (12 classes) | unchanged — the owner restored them ("Restore subclasses", 2026-11-06) after a one-class collapse; the 10-27 profile rule writes the data label |
| Hematopoietic CD45⁺ | unchanged |
| Unclassified | + Hematopoietic CD45⁻ (self-contradictory as a type name; the 10-29 name stays as the data label) + the four `Tissue cell - <status>` kept-status names |
| Conflict | the 11 Conflict X/Y classes + Doublet suspected (pair and status in metadata) — the display counterpart of the 11-03 app ruling hiding conflict classes |
| Endothelium Blood Vessel / Endothelium Lymphatic / Neural / Stromal | unchanged (Stromal gains its own color; it shared the Unclassified gray) |

### Marker detecting/supporting roles aligned with the literature

Rule: every detecting/supporting role must match the marker's canonical expression, which the registry already records
per marker (canonical_expression column; Barlow 2024 Table 2 is the panel reference). Misalignments found and fixed:

| Marker | Canonical expression (registry) | Was | Now |
|---|---|---|---|
| HLA-DR | constitutive on B cells and myeloid cells; T cells only when activated; microvascular endothelium | supported T, B and Myeloid depth | carriers `B;Myeloid` — no resting-T support |
| LGALS3 (galectin-3) | macrophages and ductal epithelium | supported every hematopoietic and epithelial lineage | carriers `Myeloid;Exocrine` |
| CD35 (CR1) | B cells, monocytes, neutrophils, FDC | carriers `B;Myeloid` recorded but ignored in depth | effective — no T support |
| PGP9.5 (UCHL1) | neurons and islet endocrine cells (93 % of Beta here) | carriers `Neural;Endocrine` recorded but ignored in depth | effective — no Exocrine support |
| CD8a | cytotoxic T cells **and NK cells** | reviewed — no rule change needed | the T label was already gated on CD3e (labels `named_by broad`) with CD45 (requires), so a CD3e⁻CD8a⁺ cell (NK phenotype) is Hematopoietic CD45⁺, never a T cell |
| CD4 | helper T cells **and monocytes/macrophages** | reviewed — no rule change needed | detects no lineage (subtype/support only) and never names: Macrophage needs CD68 or CD163 with CD45, T needs CD3e with CD45 |
| all others | — | reviewed | aligned as recorded (hormones, CHGA, ECAD, panCK, CK19, CD45, CD3e, CD20, CD68, CD163, SMA, VIM, CD34, PDPN, BCatenin; CD31/B3TUBB/GAP43 structure-only per the 11-05 rulings) |

Engine change (identity.py): a carried marker adds lineage depth only for its registry `carrier_lineages`
(empty = every lineage of its shared compartments) — the same bound canary.py's null populations already used.
Compartment-level support is unchanged, already literature-consistent at that grain.

### Measured effect (preview, all 20 images)

Self-test: 0 label and 0 metadata mismatches of 3,199,606 cells (carriers blanked and requires removed restore the
natural policy exactly). Revised vs deployed v2: 70,054 label changes (was 66,524 before the carrier alignment);
endocrine 110,721 → 113,202 (natural 113,116); the traced cell `9c6b324c…` is Alpha cell and the owner's repaired
T cell `1b2c9da1…` stays CD8a Tcell (CD45⁺). Tables and review strata regenerated in `revision_summary.json` and
`review_list/`.

### Preview approximations added by this alignment

- The stored canary flags predate the LGALS3 carrier addition and HLA-DR carrier narrowing; canary.py reads carriers
  for its null populations, so those flags shift only on the HPG rerun.
- A natural lineage-tie settlement is not adopted when a restricted carrier is active on the cell (its depth changed);
  tagged `tie_pending_coverage`, settled by the HPG rerun — the same treatment as the R2 CD31 guard.

### QuPath project

`data/development/qupath-review-20261105-revision/` is updated **in place** by
`output/typing_revision_20261105/update_revision_qupath.py` (manifest `qupath_assignments/review_manifest.json`):
every detection reclassified under the final names with the recomputed labels and full metadata; Tissue, the
endocrine objects and the four structure classes unchanged.

## 2026-11-06 — proper literature-supported cell types, all-marker roles, permutations

Owner, 2026-11-06 (verbatim rows in the ledger § 2026-11-06): the output had "failed to produce the proper cell
types supported by the literature"; "Use all markers for phenotyping or specifying state/process of cells.  Consider
all permutations"; "especially consider important modifying markers such as hla-dr, cd44, gap43, and NaKATPase".

### New cell types (preview, all 20 images)

| Type | Rule | Literature ground | Cells |
|---|---|---|---|
| Exocrine Ductal (`Ductal cell`) | CK19⁺ epithelium not named endocrine | keratin 19 marks ductal and centroacinar cells; absent from acinar and adult islet cells | 573,766 |
| Exocrine Acinar (`Acinar cell`) | the CK19⁻ epithelial residual | acinar cells are the CK19⁻ bulk of pancreatic epithelium (the organ's majority type) | 1,328,085 |
| Fibroblast | Tissue cell, no compartment claimed, VIM/CD34/PDPN⁺ with every defining marker negative (labels kind `pattern`, markers in `named_by`) | the canonical quiescent fibroblast/stellate pattern — SMA marks only the activated/contractile subset; CD34⁺ interstitial and PDPN⁺ fibroblasts are documented populations | 69,539 |
| T cells — the 10-27 higher-of-CD4/CD8a rule stands | an agent permutation reading was withdrawn the same day (owner: "I did not authorize getting rid of using the higher of CD8a and CD4, so put it back") | PubMed (2026-11-06): DN/DP T-cell hits at the pancreas are murine NOD autoimmune-diabetes work (PMIDs 20625402, 41511342, 22371394) — no support in normal human pancreas, so DP/DN marker patterns are workflow-failure indicators, carried per cell as subtype_status (both_subtype_markers_higher_named; the DN case was later rerouted — see § ND T-level adjustment) and read with the rest of the marker profile | CD8a Tcell / CD4 Tcell; a DN cell joins Hematopoietic CD45⁺ with status T_dn_regular_workflow |

The owner's repaired T cell `1b2c9da1…` is CD4⁺CD8a⁺ at the plain level; under the restored higher rule it stays
CD8a Tcell (CD45⁺), with the double-positive pattern carried in subtype_status. The traced cell `9c6b324c…` stays
Alpha cell. Self-test unchanged at 0 of 3,199,606; endocrine 113,202; the Exocrine split relabels every exocrine
cell, so the revised-vs-deployed change count is dominated by it (the exact figure is in `revision_summary.json`).

### All markers roled

| Marker | Role now | Note |
|---|---|---|
| CD44 | state | adhesion/activation (hyaluronan receptor); named by the owner as a modifying marker |
| NaKATPase | state | membrane/polarity process flag; named by the owner |
| BActin | state | cytoskeletal/housekeeping signal flag |
| KRT14 | state | basal keratin (squamous/basal metaplasia-associated; not expected in normal adult pancreas) |
| ColIV | none for cells | basement-membrane matrix: the Collagen IV structure objects and crossed_frac features (the 10-28 exclusion stands) |
| KRT8-18, epCAM, Ghrelin | never_used | not on every image (10-28) — a per-image method cannot use them uniformly |

The four new state markers get per-image levels from the established method on the HPG rerun (levels.py
majority_epithelial path; "just use the ecad methods", owner 10-29). No ad hoc preview level was invented.

### Modifier profile — permutations on every cell

Every typed cell carries `modifier_profile`: the registry-ordered ± permutation of the state markers (Ki67, CD44,
NaKATPase, BActin, KRT14) and the modifier-flagged typing markers (new registry `modifier` column: HLADR —
activation/antigen presentation, constitutive only on B and myeloid cells, hyperexpression reported on T1D islet and
endothelial cells; GAP43 — axonal growth/plasticity). Modifier flags change no detection, support or naming role.
The preview carries the stored flags (GAP43, HLADR, Ki67); the four new state markers join on the HPG rerun. In the
QuPath project the profile is each detection's `modifier_profile` metadata.

### ND T-level adjustment — the no-DN/DP basis (owner, 2026-11-06)

"Use the basis of no DN or DP to adjust the thresholds for CD8 and CD4 T Cells in the normal subjects", refined the
same day: "the technique needs to incorporate that there are no double positives since the highest marker wins for
those, and the thresholding adjustment is done three ways with CD3e."

**Three-way, DP-neutral fit**, per ND image, iterated from the current levels: the universe U is the CD45⁺ cells
with no other hematopoietic defining marker; T = U above the CD3e level; within T the higher fold over level wins
the side, and a double positive is never an error — the losing side's values push no threshold. The CD4 level is the
optimal separator between the CD4-side T cells and the non-T cells of U (the CD8a side excluded entirely); the CD8a
level mirrors it; the CD3e level is the separator between the subtype-positive cells of U (would-be orphan subtypes)
and the subtype-negative ones (would-be DN). Each level is floored at the q95 of its known-negative reference
(endocrine-object hormone-positive and exocrine epithelial cells; the registry's `CD45_AMONG_HORMONE_MAX` = 0.05
tolerance — without a floor, a T-cell-only pairwise fit put CD8a on ND_6548 below tissue background, 94% of the
image positive). Direct DN+DP minimization is degenerate (zero by declaring every T cell one subtype) and is not
used; degenerate iterates are guarded.

**Iteration and the leftover-DN population** (owner, 2026-11-06: "the process can be iterated with leftover DN
cells going through the regular workflow as another population"): after each fit round, the DN cells (above the
CD3e level with neither subtype positive) leave the calibration universe as another population and the fit repeats
without them. Measured: the levels converge after one removal on every ND image (two rounds; 534 calibration cells
set aside), leaving the thresholds unchanged by the removal. In the typing workflow — on every image, since the
method is uniform — a neither-positive T-lineage cell is no longer named `T cell`: it continues through the regular
cascade as another population, landing in Hematopoietic CD45⁺ with subtype_status `T_dn_regular_workflow` and the
same tag. This resolves the 10-27 interim neither-positive decision, and the plain `T cell` label/class no longer
exists.

Measured (fit record `output/typing_revision_20261105/nd_t_levels/`: adjusted_levels.csv, report.json,
partition.png): on the calibration universes, DP 451 → 60 among T cells with 240 orphan-subtype cells; no floor
binds and no guard fires. CD3e levels move −0.19 to +1.72 log, CD4 +0.51 to +2.49, CD8a −0.54 to +3.53. After the
full preview rerun: ND named T cells 3,827 (all CD8a Tcell 3,080 / CD4 Tcell 747; 94 double-positives resolved by
the higher marker, 2.5%), and 555 ND DN cells rerouted (2,006 across all 20 images, every one now Hematopoietic
CD45⁺ with the `T_dn_regular_workflow` record; ND_0112 carries the most, 138). Image-wide consequences (levels are
per image, not per cell type): CD4⁺ counts tighten several-fold on every ND image (11,900 → 651 on ND_6356), which
flips macrophage CD4± profile signs there; CD8a⁺ and CD3e⁺ counts mostly tighten too (CD8a gains only on ND_6479,
1,082 → 1,315). Aab+/T1D levels are untouched: the no-DN/DP basis holds only for normal subjects (DN T cells are an
autoimmune-setting population in the cited literature); their DN cells still reroute, carrying the record.

Pipeline: `scripts/uniform/typing/adjust_t_levels.py`, registry/labels-driven (every `higher`-rule lineage with two
subtype markers and one broad marker), between levels.py and everything that consumes levels. The preview applies
the fit through exactly recovered values — V = fold + old level for CD4/CD8a; CD3e's positivity values come from
REDSEA, since its stored fold is the membrane differentiation reading — with canary thresholds recovered from the
stored flags' bracket and every changed-flag cell's natural tie settlement left pending (`nd_t_level_changed` tag).

## 2026-11-06 — geometry QC: nucleus ≡ cell and the 20 µm² floor excluded

Owner report: cell `987a95be-dfa2-49a5-86f1-ebe0eeafabab` in ND_6548 has its nucleus ROI identical to its cell
ROI (16.9982 µm² both, ratio exactly 1.0) over a DAPI-dark hole beside a bright CD8a⁺ structure, and was typed
CD8a Tcell instead of being excluded; the owner ruled the geometry equivalent to no nucleus. The diagnosis,
the membrane-reading trace and the Senior-port contrast are in the rulings ledger § 2026-11-06. Owner
decisions (planning dialog): exclusion scope = nucleus ≡ cell AND the 20 µm² floor; spillover = full
equivalence for the degenerate class (out of the REDSEA cell map, like a missing nucleus; the under-floor
ordinary-nucleus cells leave analysis only and stay in the map).

Engine (protected files edited in place, inodes preserved; the plan approval supersedes the 10-31
never-rewrite pin for this change, with explicit-file delivery and a reseal at the HPG step):
`nucleus_fills_cell = has_nucleus & valid_nuc_raster & valid_raster & (nuc_px >= sizes_px)` joins the
geometry-QC flags and `QC_EXCLUDES` beside `cell_area_below_min`; `SPILLOVER_KEEPS_DEGENERATE_NUCLEUS = False`
removes the degenerate class from the spillover map and is echoed into the per-image record and the refresh
guard; the duplicate-survivor preference and the area-median population exclude degenerate cells; estimation ⊆
analysis is asserted; `QC_MEASURED` classifies every non-excluding flag. Guard web: a full-recalibration
generation is opened by `structure_update.py --full-generation` (typing/generation_contract.json pins the
method state; any drift refuses), accepted by `baseline_identity` and `cell_context.py` in place of the
Lymphatic-only binding — this also unblocks the 11-05 rerun, which the binding guards had made unexecutable as
previously documented. Durable visibility: `acceptance_checks.py` writes `typing/checks/qc_census.csv` with
six required-zero assertions (incl. `qc_flag_not_classified`, the no-invisible-class guard);
`final_reconciliation.py` gains `qc_flag_consistency` and a matching self-test. Tests:
`scripts/tests/test_geometry_qc.py` (19) and `test_generation_contract.py` (8).

Measured on the HPG working run (census `output/typing_revision_20261105/qc_nucleus_census/`): the union
removes 409,602 of 3,199,606 analysis-eligible cells (12.8%) — nucleus_fills_cell 345,681, floor 257,617,
floor-only ordinary-nucleus 63,921; endocrine-subtype labels among them 10,847; duplicate-survivor flips 0;
the reported cell is in the excluded set. Standing-rule image check (2026-10-26):
`render_qc_excluded_cells.py` → `qc_excluded_review/` — per image a whole-DAPI view with excluded centroids
and 6-7 native tiles (nucleus outlines on; the second channel is the cell's strongest typing marker by
log1p(Cell__m) − level_log, printed with its margin); per-image visual review in `review.json` and the census
outliers reported to the owner before the HPG rerun.

Image check completed 2026-11-06 on all 20 images (141 views); the owner's review is pending. Report:
`output/typing_revision_20261105/qc_excluded_review/outlier_report.md`. Among nucleus-fills cells, 18.1% have
`Nucleus__DAPI` at or above the same image's ordinary-cell median and 23.7% fall below its 10th percentile. Straight
cut lines at the image margins hold 14,452 analysis-eligible cells, of which 4,482 are excluded and 9,970 stay
eligible under this QC. T1D_6563 has the largest margin (53 px). `final_reconciliation.py` lives under the
gitignored `output/typing_resume_20261029/`, so a commit does not capture its `qc_flag_consistency` change; it
needs explicit delivery.

### HPG rerun scope (supersedes the earlier scopes)

The 2026-11-06 geometry-QC decisions change REDSEA itself, so the earlier "Context and REDSEA are unchanged"
no longer holds. The candidate is a full-recalibration generation in a fresh run (plan: re-materialized
filtered generation, DG re-activation, `generation_contract.json`), then:
`refresh_filtered_cells.py` (REDSEA with the new geometry QC; per-image `nucleus_fills_cell` counts must
equal the census) → `cell_context.py` (guard-extended) → calibration self-pin → `levels.py` (the four new
state-marker levels, now on the cleaned universe) → `adjust_t_levels.py` (the ND T-partition adjustment,
refit on the cleaned universe; the preview fit record is superseded) → `canary.py` (the CD31 rows, the
LGALS3/HLADR carrier nulls, the adjusted CD4/CD8a levels) → `area_coverage.py` → `identity.py` (no component
binding; carrier-bounded support; Ductal/Acinar split; pattern rule; modifier_profile; the restored higher
rule) → `acceptance_checks.py` (incl. the qc_census assertions) → `display_levels.py` → `structure_metrics.py`.
Assembly `label_groups` must add Ductal cell, Acinar cell and Fibroblast to their non-endocrine groups.
