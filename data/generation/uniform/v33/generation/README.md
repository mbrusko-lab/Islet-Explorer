# v33 generation code

Current release and state: [README.md § Current state](../../../../../README.md#current-state).

This folder holds the code that built the v33 data generations, as it ran. Production serves generation9: the
candidate is `output/v33-generation9-candidate-955321d` and the balanced pseudotime refit is
`output/v33-generation9-balanced-955321d` (commit `955321d`; data `v33-data-20261209-bd4db94dec53`). The December 4
generation is `output/v33_recompute_20261204` in the data checkout. It ran on 2026-12-04 and was released as data
schema 5 by producer commit `51daed7`; it is no longer served. Until it was committed here, the code existed only in
output folders and working trees.

Since 2026-12-07 the run also takes an object call, which sets each endocrine object's class (see "Object call"
below). Under `V33_OBJECT_RULE=served` the code reproduces the December 4 generation, not what is served now.

## Generations

- **December 4 generation**: the first served v33 data (above). In this file "the December 4 generation" is the
  generation that `V33_OBJECT_RULE=served` reproduces.
- **Generation8** (`4b8cdc5`): the reviewed geometry and merge lineage (`dc94d4f`, `49eff87`, `dc49da0`). Its
  balanced pseudotime covers 1,876 objects from 19 subjects.
- **Generation9** (served): generation8 plus the hole closure `close_core` (owner, 2026-12-09; `f78d30a`, `955321d`)
  and the 2026-12-08 label rules, released app-side in generation9 (`012f4ac`). It serves 1,137 Islets / 2,577
  Clusters / 4,563 Singles (8,277 objects); the scientific tables hold 8,556 including 279 edge-cut objects that are
  not served. The balanced refit covers 1,876 objects from 19 subjects.
- **Generation10**: a candidate in progress (`output/v33-generation10-*`).

## Contents

| Folder | As-run location | Role |
|---|---|---|
| `recompute/` | `output/v33_recompute_20261204/` (data checkout) | The December 4 recompute: the 12 object exclusions, spatial delta, scientific tables, geometry cache, app sources and workbook tables |
| `ki67_deployment/` | `output/v33_registered_ki67_20261203/deployment/` | Deployment modules of generation K, imported by the recompute |
| `halo_review/`, `instanseg_restored/`, `marker_refit/` | Scripts of the December 1–3 generations | Helper modules imported by the recompute |
| `data_checkout_uniform/` | `data/generation/uniform/` of the data checkout, untracked there | `endocrine_composition.py`, `final_state.py` |
| `work_checkout_v33/` | `data/generation/uniform/v33/` of the work checkout, untracked there | `anatomy_memberships.py` |
| `qupath/` | `output/v33_pdpn_retyping_20261203/deployment/` and `output/v33_recompute_20261204/qupath/` | The QuPath review project step (below) |
| `pseudotime/` | `output/v33_balanced_pseudotime_20261204/data/generation/` (work checkout) | The balanced pseudotime step (below) |

`AS_RUN.json` lists each file with its as-run location (relative to its checkout), its as-run sha256 and the
sha256 of the copy here.

The copies differ from what ran only in how they find their locations. Absolute paths, and paths a script derived
from its own location, now come from `roots.py`, which reads them from the environment. 13 of the 45 files were
byte-identical when vendored. Files edited since then for the object call carry a `changed` note in
`AS_RUN.json`.

The run also imports modules of this repository, unchanged, from three checkouts at fixed revisions.
`run_generation.sh` refuses to start unless each is clean and at its revision:

- **K's `release/app-src`, at `2555aad`:** composition and protein embeddings, trajectory overlap inputs and public
  labels.
- **`tmp/pubapp-endocrine-core-eligibility`, at `5d4a7f6`:** `assemble_uniform.py` and the typing modules.
- **The run's own `app-source` worktree, at `2708fe8`:** geometry packing with `build_release_data.R`, the PAGA
  producer and the Leiden helpers. The driver creates it.

## Running

| Variable | Meaning |
|---|---|
| `V33_RUN` | The new generation directory. It must not exist. |
| `V33_DATA_CHECKOUT` | The checkout whose `output/` folder holds the sealed v33 generations (see `roots.py`). |
| `V33_WORK_CHECKOUT` | The checkout holding the v33 consolidation, the cell eligibility and the frozen v29 bands. |
| `V33_TYPING_PYTHON` | The scvi-env interpreter (Python 3.13, harmonypy 0.2.0). |
| `V33_NATIVE_PYTHON` | The image2image interpreter (rasterio, tifffile, OpenCV). |
| `V33_BENCHMARK` | The preflight geometry benchmark that the spatial delta binds (`preflight/geometry-benchmark.json`). |
| `V33_APP_SOURCE_REV` | Optional. The revision of the run's `app-source`; default `2708fe8`. |
| `V33_OBJECT_RULE` | `served` or `qc-endocrine`: the rule of the object call (below). |
| `V33_GEOMETRY_PREVIEW_ONLY` | Optional. `1` stops after object call and preview, before spatial recompute. |
| `V33_GEOMETRY_SOURCE` | Required for geometry preview. Sealed generation supplying the source geometry. |
| `V33_REVIEWED_GEOMETRY`, `V33_REVIEWED_GEOMETRY_SHA256` | Optional paired inputs: the reviewed geometry folder and exact receipt hash. `qc-endocrine` verifies and applies those core deltas and their native parent changes before classifying. |

`run_generation.sh [first-step]` runs the December 4 steps in their order, with the image edge and the object call
after the exclusion freeze. It writes one log per step to
`V33_RUN/logs`. The run takes about 35 minutes on the workstation. Two features of that order matter:

- The subject app producer runs concurrently with the geometry steps, because it polls for the component counts
  they write.
- The source-and-workbook verification runs before the workbook read-back, because it stages the tables the
  read-back reads.

The pinned workbook trajectory runs offline in the analysis image `e14329ba…`, under Podman.

With `V33_GEOMETRY_PREVIEW_ONLY=1`, the driver stops after the object call, then
`prepare_geometry_preview.sh` writes a review-only neighbor screen, expanded pre-QC cell-outline export and geometry
proposal into new folders in `V33_RUN`. It reads the sealed K geometry (or `V33_GEOMETRY_SOURCE`) and the current
run's calls/edge; it does not change scientific tables. The proposal must be reconciled and integrated through the
producers before spatial recompute. A run with `V33_REVIEWED_GEOMETRY` recounts the reviewed survivors from native
cell labels and records each absorbed object and its survivor separately from other exclusions. The review receipt
does not authorize publishing.

**Run on the CPU only.** harmonypy 0.2.0 moves the protein Harmony fit to CUDA whenever torch sees a GPU. The GPU
result differs from the CPU result, by up to 5.1 in `X_protein_pca`, which changes the protein UMAP and Leiden. The
December 4 generation was fitted on the CPU, so the driver exports `CUDA_VISIBLE_DEVICES=` (empty). The composition
UMAP and Leiden used by the app do not depend on it.

## Object call

`data/generation/uniform/v33/endocrine_object_call.py` writes `V33_RUN/object_call/`: one row per object kept after the
12 exclusions, with its served and final class and name, its counts and its disposition. `object_calls.py` is how
the later steps read it.

- **`served`** keeps every class and name of the December 4 generation. The run must reproduce that generation (see "Replay
  check").
- **`qc-endocrine`** is the owner's rule of 2026-12-07. An object's class counts only its intra whole cells that
  pass cell QC and are Beta, Alpha, Delta or CHGA+ hormone-negative, before the edge inset. With no such cell the
  object has no class: its disposition is `no_qc_endocrine_cell`, and like the 12 exclusions it leaves every served
  table. One cell makes a Single. Two or more make an Islet at a core area of at least 962 µm², otherwise a
  Cluster. A changed class gets a new name after the highest number of that class in the image; UUIDs never
  change. No cell is retyped.
- Before this class call, the cores are closed by `close_core` (owner, 2026-12-09, generation9). It removes
  zero-area rings, fills every interior ring including Tissue holes, and fills grid-closed bays. It refuses closures
  that join parts, reach another core or change edge reach. The served geometry and the QuPath apply and verify
  steps refuse any ring (`f78d30a`, `955321d`). Generation9 recorded 593 zero-area rings removed in 22 objects, 2,392
  rings in 911 cores filled and 184 edge-cut rings preserved. (Before generation9, interior rings were filled per
  object only within the analysis Tissue and outside every other core, and protected ring area was recorded, not
  filled.)
  The certified QuPath export is scoped to the complete core geometry and includes pre-QC cell ROIs, so newly
  covered cells are reassociated only when at least half of their whole-cell area overlaps the filled core. Existing
  assignments and ties are not changed silently. The call binds the per-ring audit, core WKB/area edits and cell
  assignment delta; spatial memberships, bands, structure measurements, component counts and contour geometry
  are rebuilt from those same edits. A reshaped Single stops the run if its native cell outline contains a ring.
- **Staining artifacts** (owner, 2026-12-08). An object listed in `data/generation/uniform/v33/staining_artifact_objects.csv`
  (halo artifacts at confirmed bright foci, left for review by the December 3 artifact review) has no class whatever
  its cells give: disposition `staining_artifact`. Like an object without a qualifying cell it leaves every served
  table and its cells are released (`object_calls.unclassed()`); `rule_class` records what its cells give.
- **A Single holds one cell.** A counted Single whose outline holds other detections takes the whole-cell outline of
  its one qualifying cell (`outline = single_cell`), and the other detections leave it. `qupath/cell_outlines.py`
  exports these outlines from the December 4 generation's certified QuPath project, read without saving, before the
  object call; the run therefore needs `V33_QUPATH`. Where the qualifying cell rings a QC-failed detection that was
  the former core, the new outline surrounds the former core instead of lying inside it.
- **An object cut by the acquisition edge** (disposition `acquisition_edge_cut`) is excluded from all counts and is
  not served. The edge is the edge of the image (owner, 2026-12-08; `data/generation/uniform/v33/image_edge.py`): an object
  is cut when its own served outline (`--geometry`) comes within one native pixel of the 5 µm inset of the visible
  image field, or crosses it, or when one of its cells crosses the inset. The field, inset and cell flags are the
  run's image edge (below, `--image-edge`). The classifier component an object was split from does not matter: the
  call's `core_complete` replaces the served `corrected_core_complete`, which the component also decided, in the
  objects, memberships and contour source (`object_calls.apply`, `completeness`, `edge_changed`). The spatial delta
  keeps the served value, and the anatomy step gives every membership its object's final value. An edge-cut object
  is not reclassified: the scientific
  tables keep its served class, name, outline, cells and band, and `rule_class` records the class its cells give.
  `object_calls.totals()` and `owners()` count the objects the scientific tables hold; `counted_totals()` and
  `counted_owners()` count the served ones. The app's cell tables keep every physically eligible cell: the cells of an
  edge-cut object, and the band cells of an edge-cut Islet or Cluster, are shown with served objects only (their
  served core, else the nearest served band, else tissue; `assemble_pubapp_sources.reparent_edge_zone`, rebuilt
  independently by `verify_source_closure.served_view`).

Under `qc-endocrine` the steps rebuild the peri bands, memberships, distances, structure coverage, geometry and app
sources around every object that gains or loses Islet or Cluster status or takes its cell's outline, and the Single
census uses schema 2: the Singles by the type of their one endocrine cell, and whether that cell passes the edge
inset. The release's class table (`endocrine_object_classes.csv`) lists each served object with its intra cells and
qualifying cells; the release builder, validator and app loader refuse a Single with more than one cell.

## Image edge

`data/generation/uniform/v33/correct_image_edge.py` writes `V33_RUN/image_edge/`: the fields, cell flags and QuPath layers of
the 2026-12-02 edge audit (`output/full_dataset_v33_consolidation_20261202/image-edge`), checked by recomputing the
audit's flags from its own field. On an image whose channels do not hold valid data up to the audit's field edge,
the field is cut to where they do (`image_edge_corrections.json`, measured by `measure_valid_data.py`): T1D_6563,
whose registered channels are zero-filled or not background-subtracted along its bottom 22.65 µm and right 7.55 µm
(DAPI is valid throughout). There, the 5 µm inset and the analysis Tissue (the reviewed Tissue within the inset) are
recomputed, a cell outside the new inset loses both edge-adjusted eligibilities, and an object whose outline or cells
reach the new edge is cut by it. The other 19 images keep the audit's files, byte for byte; the served rule keeps them
on every image. Tissue areas (the density denominators) stay the reviewed Tissue.

`generation/image_edges.py` is how the steps read it. The sealed tables carry the audit's eligibilities, so every step
that reads them takes the run's (`image_edges.refresh`): the spatial delta (cells, memberships, and every peri band
that reached past the new analysis Tissue, rebuilt within it), the anatomy step (inventories, memberships, figure
calls), the subject tables (spatial cells, object edge flags, the 20, 100 and 250 µm neighbourhoods of objects reaching
the removed margin, measured again by the audit's method), the final checks, the label census (which accepts exactly
the changes the registered record makes; every step imports this checkout's `data/generation/uniform/verified_label_counts.py`
through `roots.checkout_module`, never the older copy in the sealed app-src folder), the workbook cell profiles and the
app frequencies. In the app's distance
tables, a cell inside an Islet or Cluster cut by the image edge has no signed distance (and a cell inside a cut Islet
none to the Islets): its depth in an object the image does not hold whole is not measured.

## Balanced pseudotime

`pseudotime/run_pseudotime.sh` fits the registered ND-referenced balanced pseudotime defined on 2026-12-04 (method
`nd_reference_balanced_percentile`) to a finished generation, from committed code, into `V33_PSEUDOTIME` (default
`V33_RUN/pseudotime`, a new directory):

1. `predecessor.py` starts from the generation's workbook tables, with the change made later on 2026-12-04
   (`output/v33_beta_positive_20261204`): an eligible Islet or Cluster is fitted only with at least one typed intra
   beta cell.
2. `run_pinned.sh` runs the committed producer, `data/generation/uniform/balanced_pseudotime.py`, offline in the pinned image
   `e14329ba…`.
3. `register.py` writes the eight workbook tables and their record; three change and five are copied.
4. `verify_fit.py` reopens them and checks them against the source table without the producer's code.
5. `data/generation/uniform/reconstruct_balanced_pseudotime.R` recomputes the fit in base R and compares it by object and
   subject.

The release serves the generation's sources with the four registered files (`workbook_object_scores.csv`,
`workbook_donor_scores.csv`, `workbook_model.csv`, `workbook_ready.json`) in place of the generation's.

`compare_replay.py` checks a replay on the December 4 generation against the approved fit: the starting tables, the fit,
the eight tables and their record must match it (see its docstring for what may differ).

## QuPath review project

`qupath/qupath_step.py` writes a finished generation's object call into the owner's QuPath review project. It is
run after `run_generation.sh`, with the generation's variables, `V33_QUPATH` (the QuPath launcher) and
`V33_OWNER_PROJECT` (the path the owner opens, a symbolic link), and writes `V33_RUN/qupath/`:

1. `stage` copies the project the December 4 generation's QuPath step certified (`output/v33_recompute_20261204/qupath`; the current owner project is `output/v33-generation9-candidate-955321d/qupath/owner-working-project`, the symbolic link `data/development/qupath-review-v33-native`; which project generation9 staged from is not verified here)
   after checking it is unchanged, adds the three exclusion classes to its class list, and records the project the owner's
   path names now. A hierarchy with a changed byte hash is accepted only after read-only equality against the
   certificate, including object relationships, normalized cell/nucleus ROIs and measurements. Display-only settings
   in the open project are not carried into the new stage; `promote` refuses if its files changed after staging.
2. `inputs` prepares each subject's edits: the call for every object, the cell parent changes, and the display
   polygons and measurements from the generation's scientific tables.
3. `apply` edits each hierarchy in QuPath (`apply.groovy`), reopens it to check the call, shapes, measurements and
   distances, reopens it again to list its cells and objects and sample the image (`reopen.groovy`), and compares
   every annotation with the copied project (`verify_annotations.groovy`).
4. `certify` checks the reopened hierarchies against the scientific tables, the typing inventory, the object call
   and the registered images.
5. `working` copies the certified project for the owner; `promote check|exchange|rollback` points the owner's path
   at that copy or back, and `readback` reopens it through the owner's path.

Each counted object takes its final class and name; a Single that takes its cell's outline holds that one cell and
records `outline_cell_uuid`. An object without a QC-passing endocrine intra cell is shown in the class
`Excluded - no QC-passing endocrine cell` with its name, outline and UUID, and `object_disposition =
no_qc_endocrine_cell` and its served class in its metadata; it has no band, holds no cells and keeps none of the
served measurements, and the cells' signed distances to the endocrine object classes leave it out, as the served
tables do. A staining artifact is shown the same way in the class `Excluded - staining artifact`. An object cut by
the acquisition edge is shown in the class `Excluded - acquisition edge` with `object_disposition =
acquisition_edge_cut`; it keeps its served name, outline, cells and measurements, and its served class in
`served_class_20261204`. It shows no band (owner, 2026-12-08), as in the app: a cell displayed in that band takes the
display the app gives it, the nearest counted band it belongs to, else the tissue (`qupath_step.edge_band_view`, the
rule of `assemble_pubapp_sources.reparent_edge_zone`); the scientific tables keep the band. Every object records `qc_endocrine_core_cells`; a changed or excluded
object records the class and name it was served with on 2026-12-04. `apply.groovy` and `verify_annotations.groovy` are
derived from the served step's `apply.groovy` and `verify_annotation_parents.groovy`, which removed the 12
retired clusters; the other QuPath files are vendored (see `AS_RUN.json`).

## Replay check

`compare_generations.py REFERENCE CANDIDATE --report OUT.json` compares every produced file of a run with the
December 4 generation. A file passes in one of three ways:

- It is byte-identical.
- It is equal by content after normalisation: roots, the digests of files that already passed, and timing fields.
- With `--as-run AS_RUN.json`, it names the vendored code where the reference names the as-run code. Such a file
  passes only if it names the same file.

Two kinds of reference file have no counterpart in a run, and the comparator accepts both:

- **Moved code.** A script that ran from inside the reference generation, such as `spatial_delta/build_spatial_delta.py`,
  is now committed here. With `--as-run`, it passes if its path and sha256 match an `AS_RUN.json` record.
- **Hand-written records.** R's session wrote two files by hand, which no script produces:
  `embedding-audit/source_changes.json` and `scientific/scientific_provenance.json`. Pass them with
  `--allow-reference-only`.

## Replay record

On 2026-12-07 this code was run into a new directory on the December 4 generation's sealed inputs, and the run reproduced
the generation:

| Outcome | Files |
|---|---:|
| Byte-identical | 10,740 |
| Equal after normalisation | 100 |
| Differing only in timing fields | 30 |
| Different | 0 |

The comparator also accepted the four scripts that ran from inside the generation and the two hand-written records.

An import log showed that the run read code only from this folder and the three pinned checkouts.
