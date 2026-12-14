> **Unreliable AI-derived record — pending owner review. Do not use as authority.**

> **Historical record (2026-12-02).** Describes the state at that date; not current. Current state: [CLAUDE.md § Current state](../CLAUDE.md#current-state).

# Approved v33 input for the PubApp release

The owner approved the 20-subject v33 QuPath project on December 2, 2026. The approved structure and marker methods are in commit `6c1626cdded0a5f8683513ab9914396c9523ae88`. The release session can begin the cohort rebuild from the pinned copy in the shared workspace.

## Inputs

The private bundle is `data/development/v33-pubapp-handoff/` in the shared analysis checkout. Its scientific-input checksum list, `snapshot.sha256`, has SHA-256 `0cf5619e2bf0294ad3049f2111d0d5d8b8858a080cff5d8dd8a0bb0481d708a5`. It pins the project, corrected measurements, calibrations, native masks and QuPath readback receipts. The private approval record also pins the registered OME image manifest and its full-file checksums. The handoff in that directory gives the absolute paths and verification commands for a separate release worktree. The earlier project verification receipt records its build-time candidate status. The dated approval applies to the snapshot identified here.

| Bundle path | Role in the release |
| --- | --- |
| `qupath-snapshot/project.qpproj` | Saved hierarchies, reviewed Tissue and endocrine outlines, object UUIDs and cell assignments |
| `registered_images.json` and `donor_inputs.json` | Registered image paths and hashes, native shape, X/Y calibration, marker planes, object gate and hierarchy digests per subject |
| `native_masks/<donor>/` and `native_masks.json` | Native pixel masks for Lymphatic (PDPN), Capillary (CD31), CD34 sensitive, Nerve and Collagen IV |
| `physical-marker-measurements/cells/<donor>.parquet` | Corrected PDPN and HLADR measurements, keyed by subject and original cell UUID (`object_id`) |
| `reviewed_cores.tsv` | Original reviewed core names, UUIDs, classes and calibrated areas for the release crosswalk |
| `saved_polygon_readback.json` | Fresh QuPath readback of five saved layers per subject, matching all 100 native masks |

Use the named marker channels in each registered image. For the five subjects listed in the acquisition audit, the corrected project and tables already assign C9 to PDPN and C10 to HLADR. A second swap would reverse the correction. The per-cell QC flag identifies the calibration population. Join the release session’s revised eligibility and typing outputs by subject and UUID. The saved project retains the reviewed cell phenotypes. Use the saved **Lymphatic annotations** for vessel geometry. Supported PDPN has priority on a qualifying CD34 structure. CD31 and CD34 can share blood-endothelial pixels, and collagen IV is independent. The reviewed Tissue outline bounds all structure layers. The classifier has no muscular-wall exclusion.

## Release session

1. Integrate this merge into `prepare/v33-cohort-20261202`. Its reviewed-core exporter and UUID crosswalk are in `c154ec7`. Verify the input manifests before exporting scientific results.
2. Match previous edge decisions by subject and UUID. Inspect all four sides and corners against registered acquisition coverage, including black margins and thin objects. The historical 5 µm inset used the TIFF rectangle. Record each changed UUID and its disposition.
3. Confirm each original classifier outline's association to an InstanSeg whole-cell outline. When no cell is assigned, omit that object and every object-linked record from the release. Keep the source UUID and disposition in the private audit. Verify segmentation input availability before evaluating association. Classify the retained calibrated outlines before downstream cell QC. Assign areas below 962 µm² to Cluster and areas at or above 962 µm² to Islet. Preserve Singles and issue the old-to-new name crosswalk. Document splits and approved joins. The historical `eligible_pair_current` flag describes a complete core with a QC-passing endocrine cell and a QC-passing peri cell. Keep it as a review field. Downstream typing and region-level QC can change the measured counts of a retained object.
4. Rebuild the affected analyses and app package using those decisions. Reconcile UUIDs, classes, eligibility, exported counts and downloads through development. Promote the same validated package to production with rollback available. The remaining analysis and release scope is in the [full-cohort release plan](full_dataset_v33_pubapp_plan_20261202.md).

The October 27 archive preserves the refined classifier polygons in
`script1_outlines/`. Historical whole-cell fitting removed 181 of these polygons
before the approved snapshot was created. Reconcile the original UUIDs to
InstanSeg association evidence and record confirmed zero assignments in the
private exclusion audit. The December 3 replay found 80 sources without an
exclusive cell assignment. The other 101 have 109 assigned whole-cell outlines
and need restoration in the candidate. All 9,902 previously retained source
polygons still qualify. Keep the 80 zero-association sources and their dependent
records out of the release. Evaluate nuclear measurements separately for cells
whose whole-cell segmentation lacks a nucleus ROI.

The [reviewed inventory checker](../scripts/uniform/v33/verify_core_inventory.py)
compares the approved snapshot to its recorded successor UUIDs and complete
typing table, including Singles. The release check also reconciles both ends
of the classifier-to-current crosswalk against the independent source polygons
and the current object table. It fails on an unexplained loss, a released
zero-association source, or a current object without a confirmed source.
Reissue the reviewed inventory and successor ledgers for any
approved outline changes before running this check on the release candidate.

```sh
python scripts/uniform/v33/verify_core_inventory.py \
  "$handoff/reviewed_cores.tsv" \
  "$consolidation/owner-anatomy-review/endocrine" \
  "$consolidation/restored-typing/typing-audit/features/core_peri_by_object.parquet" \
  --classifier-lineage "$archive/script1_outlines" "$audit/script1_to_current_uuid_crosswalk_adjudicated.csv" \
  "$audit/script1b_removed_instanseg_associations.csv"
```
