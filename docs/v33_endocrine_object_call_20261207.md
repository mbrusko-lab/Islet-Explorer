# Endocrine object classes from QC-passing endocrine cells (v33, 2026-12-07)

Current release and state: [CLAUDE.md § Current state](../CLAUDE.md#current-state).

This record covers the owner's object class rule of 2026-12-07, how the v33 generation applies it, and what it changes
in the served data. The generated tables near the end come from the generation's files (see "Sources of these
tables"); none are typed by hand. **Those tables are from generation4, which was not released.** Production serves
generation9; its released values are in "Released generation9 values" below. No result is interpreted here.

## Released generation9 values

Source: generation9 `object_calls.json` and `READY.json` (`output/v33-generation9-candidate-955321d/object_call/`).
The generation4 column is the generated tables below.

| quantity | generation4 | released generation9 |
|---|---:|---:|
| Islets (final) | 1,132 | 1,209 |
| Clusters (final) | 2,719 | 2,688 |
| Singles (final) | 4,971 | 4,659 |
| Counted (served) | not recorded | 1,137 / 2,577 / 4,563 |
| Edge-cut | 304 | 279 |
| No QC endocrine cell | 623 | 623 |
| Class changes | 796 | 827 |
| Singles given cell outline | 798 | 754 |
| Eligible pairs, embedding objects | 3,850 in generation4 (historical) | 3,713 |

The final classes are scientific-table totals (8,556 objects). They include the 279 edge-cut objects, which are not
served. The served counted classes are 1,137 Islets, 2,577 Clusters and 4,563 Singles, 8,277 objects
(`totals.counted_classes` and `acquisition_edge_cut` in `object_calls.json`). The 3,713 eligible pairs are also the
Leiden object count.

Rules recorded after 2026-12-07, both released in generation9:

- **2026-12-08, bands and holes.** In QuPath every Islet and Cluster shows exactly one 20 µm band; Singles, unclassed
  and edge-cut objects have none. The no-hole rule is `close_core`, below.
- **2026-12-09, `close_core`.** It removes zero-area rings, fills every interior ring including Tissue holes, and
  fills grid-closed bays. It refuses closures that join parts, reach another core or change edge reach. The served
  geometry and the QuPath apply and verify steps refuse any ring (`f78d30a`, `955321d`). Generation9 recorded 593
  zero-area rings removed in 22 objects, 2,392 rings in 911 cores filled and 184 edge-cut rings preserved.

## Owner rules

- **Object class.** "The object class for after cell qc is the same as before qc: these endocrine objects' cell
  counts are restricted to the four endocrine classes i.e. the singles rule is the same for clusters/islets in that
  the cell count are strictly endocrine for assigning object class."
- **No class.** "unclassified is a cell class not an object class". An object without a qualifying cell has no
  class; its disposition is `no_qc_endocrine_cell`.
- **One-cell Singles** (paraphrased, after the owner's review in QuPath): a Cluster that becomes a Single must have
  a single-cell outline, and a Single cannot hold more than one cell.
- **Acquisition edge.** An object cut by the acquisition edge is "a clear edge exclusion case"; asked how to treat
  these objects, the owner chose "Exclude from all counts". On 2026-12-08 the owner added: "The edge rule refers to
  the edge of the image", and, reviewing the project, that "there are still expansion objects on the edge": the
  review project shows no 20 µm band for an object cut by the edge.
- **Staining artifacts** (2026-12-08). "T1D_6533 Cluster_283 is one of the "halo" artifact objects that were
  excluded before". The December 3 artifact review (`output/v33_halo_review_20261203`) excluded 33 objects at
  confirmed halo foci and left 13 for review. Three of them had, after the focus was suppressed, no remaining hormone
  signal or only a few pixels next to the focus: T1D_6533 Cluster_283, Aab_6549 Cluster_132 and Aab_6505 Single_380
  (then Cluster_21). They are listed in `scripts/uniform/v33/staining_artifact_objects.csv` and have no class
  (disposition `staining_artifact`). The other ten have distinct hormone-positive cells and keep their classes; the
  closest of them is T1D_6550 Cluster_57, whose outline follows a CHGA halo ring around an SST-positive patch.
- **Pseudotime.** "Drop the '1 cell' class" from the no-effect simulation's size classes (section 14 of
  `app/shiny_app/docs/trajectory.md`).
- **Review.** The owner approves changes to endocrine objects in the QuPath project before any dev or production
  release.

## Geometry decisions for the next candidate

(Recorded for the candidate of 2026-12-07. They were applied in generation8, commits `dc94d4f`, `49eff87` and
`dc49da0`, and generation9 added the hole closure above; the merge counts are not confirmed in this record.)

The calibrated core-to-core threshold is 5 µm, inclusive, on each image. Merge transitive groups of counted
objects by unioning their existing footprints, keeping valid multipart outlines instead of bridging gaps.
Keep the largest original member's UUID (UUID order breaks ties) and retain every absorbed UUID in the lineage.
Contact elsewhere in the 20 µm expansion is for review only. Record contacts with excluded objects separately.
Assess the expansion before subtracting neighboring Islet and Cluster cores.

Do not change the existing classifier closing, opening or margin
([classifier shaping](../scripts/uniform/islet_classifier_fit.py#L191)), Script 1 refinement
([hole filling after filtering](../scripts/uniform/qupath/1_islet_objects.groovy#L325)), or Script 1b's whisker
opening ([opening and fallback](../scripts/uniform/qupath/1b_islet_outlines_to_cells.groovy#L337)). Script 1b cuts
out unpicked overlaps and adds the picked cell ROIs after opening; no later close or fill occurs there. A UUID-matched
comparison shows that rings can already be present in reviewed cores, that some are added at native whole-cell fit,
and that further rings enter later. Ring width alone cannot identify the step that produced a given ring.

Remove demonstrated core ring artifacts, but do not add another core or an excluded Tissue/field region.
Preserve genuine exclusions in a band. The approved notch depth is measured from the mouth inward against the
actual cell segmentation ROIs **before QC**, not by the number of qualifying endocrine cells or their centroids.
Keep the opening through the second distinct segmentation and fill only the deeper portion. Ambiguous or protected
pockets require review. QuPath alone displays edge-cut cores without interior rings; measurements, original
scientific outlines and cells still use the scientific geometry. These decisions do not revise the historical
generation's results below.

## The rule

An endocrine object's class counts its intra whole cells that pass cell QC (area at least 10 µm², inclusive; a missing
nucleus is allowed) and carry one of the four endocrine identities: Beta cell, Alpha cell, Delta cell or CHGA+
hormone-negative. The count is taken before the 5 µm edge inset, which governs analysis eligibility, not QC.

| Qualifying cells | Class |
|---:|---|
| any, listed as a staining artifact | none (`staining_artifact`) |
| 0 | none (`no_qc_endocrine_cell`) |
| 1 | EndocrineSingle |
| 2 or more | Islet if the calibrated core area (the whole core, QC-failed cells included) is at least 962 µm², else EndocrineCluster |

Other intra cells, such as immune, exocrine, Unresolved identity or generic Endocrine cells, stay intra cells for
composition but do not count toward the class. No cell is retyped. An object whose class changes is renamed after
the highest number of its new class in the image (`scripts/uniform/v33/core_crosswalk.py`); UUIDs never change.

**Singles hold one cell.** A Single whose outline holds other detections takes the whole-cell outline of its one
qualifying cell, exported from the certified QuPath project (`generation/qupath/cell_outlines.py`); the other
detections are no longer its intra cells. A Single with one detection keeps its outline. In a few Singles the
qualifying cell is a ring around a QC-failed detection that was the former core; the new outline then surrounds the
former outline instead of lying inside it.

**Peri bands.** The peri band of an Islet or Cluster is the 20 µm buffer of its core less every Islet and Cluster
core, clipped to the analysis Tissue; Singles have none. Every band within 20 µm of a core whose Islet or Cluster
status changed is rebuilt this way, including the bands of objects cut by the acquisition edge, so the scientific
tables keep one geometry.

**Objects cut by the acquisition edge.** An object is cut by the acquisition edge when the object itself reaches the
edge of the image (`scripts/uniform/v33/image_edge.py`):

- its own outline (the December 4 outline, before any Single takes its cell's outline) comes within one native pixel
  of the 5 µm inset of the visible image field, or crosses it. An outline that ends at the inset was clipped there,
  and the tolerance catches it; or
- one of its cells has its cell or nucleus outline outside the inset.

The visible field, the inset and the cell flags are the run's image edge (`scripts/uniform/v33/correct_image_edge.py`):
those of the 2026-12-02 image-edge audit, except on T1D_6563. There the registered channels other than DAPI hold no
valid data along the bottom 22.65 µm and the right 7.55 µm of the audit's field (zero-filled by the registration
offsets, then not background-subtracted), so its field ends where they do (`image_edge_corrections.json`). That audit also marked
a core incomplete (`corrected_core_complete` false) when the classifier component it was split from reached the
edge, even for an object well inside the image. That criterion is not the edge rule and decides nothing here: the
call's `core_complete` replaces `corrected_core_complete` in the objects, memberships and contour source. An object
cut by the edge that has a qualifying cell gets the disposition `acquisition_edge_cut`. It is excluded from all counts
and from the served app tables: census, densities, denominators, class table, graph inputs, outlines and per-object
cell files. It is not reclassified. The scientific tables keep its December 4 class, name,
outline, cells and peri band, and `rule_class` records the class its cells would give. Its cells are whole cells (the
5 µm inset already removes truncated ones), so they stay in the app's tissue tables, whose whole-tissue counts are the
registered subject denominators; the app shows them with served objects only (their served core, else the nearest
served band, else tissue). A cell inside a cut Islet or Cluster has no signed distance in the app's distance tables
(nor, inside a cut Islet, one to the Islets): its depth in an object the image does not hold whole is not measured.
Every other cell keeps its distance to the physical objects, cut ones included.

## Where the rule is applied and checked

- `scripts/uniform/v33/endocrine_object_call.py` writes the object call (`object_call/object_calls.parquet`): served,
  rule, final and counted class, name, disposition, counts by type, the outline change of each Single, and the core
  completeness the image edge gives (`core_complete`, beside the served `served_core_complete`).
- The generation (`scripts/uniform/v33/generation/`, `object_calls.py`) rebuilds the peri bands, memberships,
  distances, structure coverage, geometry, app sources, workbook tables and pseudotime around every changed object,
  and checks the call at each step.
- The release carries one row per served object in `endocrine_object_classes.csv`. The release builder, the release
  validator and the app loader (`app/shiny_app/R/object_class_rule.R`) refuse an object whose class disagrees with
  its counts, a Single that holds more than one cell, a served object without a qualifying cell, and a census that
  disagrees with the class table.
- Any later change to a cell's type or QC reruns the object call (`AGENTS.md`, "Final-state dependencies").

## QuPath review project

Counted objects show their final class and name. An object without a qualifying cell is shown in the class
"Excluded - no QC-passing endocrine cell" and a staining artifact in "Excluded - staining artifact"; both hold no
cells. An object cut by the acquisition edge is shown in "Excluded - acquisition edge" with its name, outline and
cells, and without its band, as in the app: a cell displayed in that band takes the nearest counted band it belongs
to, else the tissue. The scientific tables keep the band. Excluded and changed objects record their
December 4 class and name (`served_class_20261204`, `served_name_20261204`), and every object records
`qc_endocrine_core_cells`. A Single that took its cell's outline records `outline_cell_uuid`.

Everything between the next marker and its end is generation4 (not released); see "Released generation9 values" above.

<!-- GENERATED TABLES: begin (written from the generation's tables; see "Sources of these tables") -->

### Classes before and after

Counted classes; objects cut by the acquisition edge keep their December 4 class in the scientific tables and are not counted.

| Served class (December 4) | → Islet | → Cluster | → Single | → cut by the acquisition edge | → no class | Total |
|---|---:|---:|---:|---:|---:|---:|
| Islet | 1,132 | 0 | 4 | 77 | 3 | 1,216 |
| Cluster | 0 | 2,715 | 788 | 123 | 169 | 3,795 |
| Single | 0 | 4 | 4,179 | 104 | 451 | 4,738 |
| **After** | **1,132** | **2,719** | **4,971** | **304** | **623** | **9,749** |

Objects whose class changed: 796, all renamed by the crosswalk rule; objects without a QC-passing endocrine intra cell: 623; objects cut by the acquisition edge: 304 (by the class their cells give: Single 143, Cluster 84, Islet 77); Singles that took their cell's whole-cell outline: 798 (served as Cluster 788, Single 6, Islet 4); objects that changed in any of these ways: 1,729.

### Census by subject (Plot tab, Endocrine Objects Per Subject)

Islets, Clusters and Singles before → after; the Singles of the new census by the type of their endocrine cell; Singles whose endocrine cell lies outside the 5 µm edge inset (the census's eligibility split; zero, because such a Single is cut by the acquisition edge and not counted); objects cut by the acquisition edge and objects with no QC-passing endocrine intra cell (neither counted nor served).

| Subject | State | Islets | Clusters | Singles | Single: Beta | Single: Alpha | Single: Delta | Single: CHGA⁺ | Single: outside the inset | Cut by the edge | No class |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 112 | ND | 123 → 114 | 265 → 212 | 214 → 233 | 110 | 69 | 51 | 3 | 0 | 0 | 0 |
| 6232 | ND | 45 → 43 | 105 → 83 | 134 → 145 | 37 | 48 | 44 | 16 | 0 | 6 | 7 |
| 6356 | ND | 128 → 118 | 472 → 387 | 431 → 469 | 278 | 75 | 108 | 8 | 0 | 29 | 28 |
| 6479 | ND | 48 → 47 | 122 → 97 | 142 → 155 | 82 | 45 | 24 | 4 | 0 | 2 | 11 |
| 6516 | ND | 58 → 54 | 117 → 80 | 101 → 108 | 26 | 56 | 23 | 3 | 0 | 19 | 15 |
| 6539 | ND | 51 → 45 | 76 → 47 | 125 → 138 | 53 | 57 | 24 | 4 | 0 | 7 | 15 |
| 6548 | ND | 29 → 26 | 65 → 49 | 93 → 98 | 25 | 53 | 16 | 4 | 0 | 3 | 11 |
| 6090 | Aab+ | 67 → 62 | 199 → 159 | 249 → 269 | 127 | 64 | 67 | 11 | 0 | 10 | 15 |
| 6450 | Aab+ | 56 → 50 | 222 → 142 | 277 → 313 | 15 | 244 | 27 | 27 | 0 | 18 | 32 |
| 6505 | Aab+ | 107 → 102 | 230 → 160 | 329 → 321 | 110 | 136 | 69 | 6 | 0 | 35 | 48 |
| 6521 | Aab+ | 54 → 50 | 95 → 70 | 126 → 125 | 11 | 80 | 25 | 9 | 0 | 7 | 23 |
| 6538 | Aab+ | 49 → 45 | 63 → 48 | 110 → 109 | 38 | 51 | 17 | 3 | 0 | 12 | 8 |
| 6549 | Aab+ | 109 → 107 | 217 → 176 | 211 → 218 | 83 | 82 | 37 | 16 | 0 | 10 | 26 |
| 6558 | Aab+ | 50 → 45 | 60 → 43 | 117 → 117 | 18 | 78 | 15 | 6 | 0 | 7 | 15 |
| 6520 | T1D | 20 → 20 | 185 → 128 | 285 → 297 | 21 | 175 | 83 | 18 | 0 | 5 | 40 |
| 6533 | T1D | 74 → 65 | 319 → 172 | 364 → 379 | 15 | 276 | 51 | 37 | 0 | 61 | 80 |
| 6534 | T1D | 67 → 62 | 431 → 294 | 522 → 573 | 11 | 383 | 121 | 58 | 0 | 13 | 78 |
| 6550 | T1D | 19 → 17 | 89 → 56 | 166 → 157 | 17 | 100 | 38 | 2 | 0 | 10 | 34 |
| 6551 | T1D | 25 → 23 | 191 → 129 | 285 → 287 | 7 | 160 | 113 | 7 | 0 | 18 | 44 |
| 6563 | T1D | 37 → 37 | 272 → 187 | 457 → 460 | 15 | 240 | 190 | 15 | 0 | 7 | 75 |
| **All** |  | **1,216 → 1,132** | **3,795 → 2,719** | **4,738 → 4,971** | **1,099** | **2,472** | **1,143** | **257** | **0** | **304** | **623** |

### Analysis objects (`eligible_pair_current`)

| State | Eligible pairs | of which Islets | of which Clusters |
|---|---:|---:|---:|
| ND | 1,604 → 1,401 | 448 → 447 | 1,156 → 954 |
| Aab+ | 1,477 → 1,259 | 462 → 461 | 1,015 → 798 |
| T1D | 1,554 → 1,190 | 226 → 224 | 1,328 → 966 |
| **All** | **4,635 → 3,850 (historical)** | **1,136 → 1,132** | **3,499 → 2,718** |

Of the 4,635 eligible pairs of December 4, 790 are no longer analysis objects (790 now Single); 5 objects became eligible.

Newly eligible objects:

| Subject | Object | Name | Class | Physically eligible peri cells |
|---|---|---|---|---:|
| Aab_6450 | `29df91ba` | Single_206 → Cluster_230 | Single → Cluster | — → 21 |
| T1D_6534 | `3b75d669` | Single_207 → Cluster_438 | Single → Cluster | — → 38 |
| T1D_6533 | `3cfb66a1` | Single_346 → Cluster_352 | Single → Cluster | — → 25 |
| T1D_6563 | `899fdc57` | Cluster_100 → Cluster_100 | Cluster → Cluster | 0.0 → 1 |
| T1D_6534 | `c3e4043b` | Single_473 → Cluster_439 | Single → Cluster | — → 17 |

### Objects listed for review

Islets that lose their class and Singles that become Clusters.

| Subject | Object UUID | Served name | Served class | Final class | Final name | Core area (µm²) | Intra cell outlines | QC-passing endocrine intra cells |
|---|---|---|---|---|---|---:|---:|---:|
| Aab_6450 | `bc50b02b-d672-4a72-958d-f5bce7528753` | Islet_58 | Islet | Single | Single_362 | 1,285.0 | 4 | 1 |
| Aab_6521 | `2a81e069-bca3-4b09-9c3c-97ecd4303359` | Islet_22 | Islet | no class | — | 1,235.8 | 23 | 0 |
| ND_6548 | `c43f4844-b1e8-4c33-ba24-28081cab8e9d` | Islet_26 | Islet | Single | Single_116 | 965.3 | 8 | 1 |
| T1D_6533 | `89d5f1c5-4bcf-4347-92f1-f19bc85f1954` | Islet_68 | Islet | Single | Single_472 | 4,442.4 | 14 | 1 |
| T1D_6533 | `d4bdef72-878b-40ea-866e-73fd685d669f` | Islet_86 | Islet | no class | — | 1,396.3 | 31 | 0 |
| T1D_6533 | `e411a0d2-cf03-490f-b993-90cb1bca6004` | Islet_84 | Islet | no class | — | 2,319.1 | 44 | 0 |
| T1D_6534 | `d119afd0-5bfb-4faa-adc3-a837f81698d9` | Islet_47 | Islet | Single | Single_678 | 999.0 | 9 | 1 |
| Aab_6450 | `29df91ba-adf3-47fd-b4fc-76622c2d11e4` | Single_206 | Single | Cluster | Cluster_230 | 87.0 | 2 | 2 |
| T1D_6533 | `3cfb66a1-8ab0-4051-87aa-4737e87b3d82` | Single_346 | Single | Cluster | Cluster_352 | 47.0 | 2 | 2 |
| T1D_6534 | `3b75d669-c8b1-4aa9-ac0d-a44e3b1094c2` | Single_207 | Single | Cluster | Cluster_438 | 128.5 | 2 | 2 |
| T1D_6534 | `c3e4043b-d88e-4b93-b66f-0d07841ad29e` | Single_473 | Single | Cluster | Cluster_439 | 42.2 | 2 | 2 |

### Intra cells the rule does not count

QC-passing intra cells with these labels are not one of the four endocrine classes. Under the rule they stay intra cells for composition and do not count toward the class. Objects whose class the rule changes, before objects cut by the acquisition edge are set aside: 1,458.

| Label | QC-passing intra cells | Changed objects holding one | Objects whose class would differ if the label counted | Objects that would change if the label counted |
|---|---:|---:|---:|---:|
| Unresolved identity | 5,936 | 230 | 230 | 1,279 |
| Endocrine | 232 | 12 | 12 | 1,449 |

### Composition embedding and Leiden stability (`workbook_leiden_stability.csv`)

Embedding objects: 4,635 → 3,850 in generation4 (historical) (the eligible pairs).

| Resolution | Perturbation | Mean ARI, before | Mean ARI, after | Lowest ARI, before | Lowest ARI, after | Median clusters, before | Median clusters, after | Selected, before | Selected, after |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.3 | seed | 0.947 | 0.973 | 0.904 | 0.930 | 15 | 14 |  |  |
| 0.3 | subject omission | 0.919 | 0.905 | 0.843 | 0.790 | 14 | 14 |  |  |
| 0.5 | seed | 0.950 | 0.990 | 0.894 | 0.960 | 17 | 16 |  | yes |
| 0.5 | subject omission | 0.931 | 0.934 | 0.864 | 0.790 | 16 | 16 |  | yes |
| 0.8 | seed | 0.957 | 0.943 | 0.925 | 0.868 | 19 | 20 | yes |  |
| 0.8 | subject omission | 0.944 | 0.915 | 0.885 | 0.826 | 18 | 20 | yes |  |
| 1.0 | seed | 0.941 | 0.940 | 0.908 | 0.875 | 19 | 22 |  |  |
| 1.0 | subject omission | 0.960 | 0.926 | 0.914 | 0.849 | 20 | 20 |  |  |

### Registered subject endpoints (`workbook_endpoints.csv`)

| Endpoint | Numerators / denominators summed over subjects, before | After | Subjects whose counts changed |
|---|---:|---:|---:|
| `chga_hormone_negative` | 1,662 / 105,433 | 1,544 / 94,331 | 20 |
| `unclassified` | 375,392 / 3,151,781 | 375,392 / 3,151,781 | 0 |

### Registered contrasts (`workbook_contrasts.csv`)

Mean subject percentage of group a minus group b, percentage points, with the Welch 95% interval; BH-adjusted p over the six pre-specified tests.

| Endpoint | Contrast | Before (95% CI) | After (95% CI) | Adjusted p, before | Adjusted p, after |
|---|---|---:|---:|---:|---:|
| `chga_hormone_negative` | Aab+ − ND | +0.566 (-1.045 to +2.177) | +0.710 (-1.031 to +2.451) | 0.4441 | 0.4441 |
| `chga_hormone_negative` | T1D − ND | +1.759 (-1.232 to +4.751) | +1.862 (-1.315 to +5.039) | 0.4441 | 0.4441 |
| `chga_hormone_negative` | T1D − Aab+ | +1.193 (-1.890 to +4.277) | +1.151 (-2.131 to +4.434) | 0.4441 | 0.4441 |
| `unclassified` | Aab+ − ND | -4.562 (-7.524 to -1.599) | -4.562 (-7.524 to -1.599) | 0.0374 | 0.0374 |
| `unclassified` | T1D − ND | -2.516 (-8.350 to +3.318) | -2.516 (-8.350 to +3.318) | 0.4441 | 0.4441 |
| `unclassified` | T1D − Aab+ | +2.046 (-3.882 to +7.974) | +2.046 (-3.882 to +7.974) | 0.4441 | 0.4441 |

### Sources of these tables

Paths are relative to `output/` in the data checkout (`/data/panc_CODEX/Islet-Explorer`); these generation4 and December 4 folders are not in this repository checkout.

| Table | File | sha256 |
|---|---|---|
| Object call | `v33_post_qc_objects_20261207/generation4/object_call/object_calls.parquet` | `3a11082373083891671e6649f7d4f40fe0649cbaa437f4f63386b2e7d8b9f15f` |
| Census, before | `v33_recompute_20261204/analysis-source/endocrine_objects_by_donor.csv` | `1ec5f24db05fca86899f2a43baca82c946d7180a95c29b7c3c168eadd17d5759` |
| Census, after | `v33_post_qc_objects_20261207/generation4/analysis-source/endocrine_objects_by_donor.csv` | `f0b40b3cf561bb76d4715a42fd0c719e33ecc2fd9e2ce33400860f7af3eee221` |
| Endpoints, after | `v33_post_qc_objects_20261207/generation4/pseudotime/analysis/workbook_endpoints.csv` | `db4fea8d880f7bfeafeab83d7f4c97f53d5906f1207a89d3216f722a21e92833` |
| Contrasts, after | `v33_post_qc_objects_20261207/generation4/pseudotime/analysis/workbook_contrasts.csv` | `d0807a7b0196d42e9df85733b4633c3e68e75d0012121320b4f2cfb9b423e8d1` |
| Leiden stability, after | `v33_post_qc_objects_20261207/generation4/analysis-source/workbook_leiden_stability.csv` | `d5ecd77300eb1a0e5fd675782da4d37fdb938dd2a24d6a815529184ff067e25e` |

<!-- GENERATED TABLES: end -->
