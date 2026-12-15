# Data reference

This document summarizes the current data model, naming rules, and provenance for the v33 Islet Explorer data line. It is a user-facing reference; authoritative build inputs and release manifests remain in `data/metadata/` and generated release artifacts.

## Current data line

- Data line: v33 generation9 (schema 5)
- Subjects: 20 (7 ND, 7 Aab+, 6 T1D)
- Scientific table totals: 8,556 endocrine objects (1,209 Islets, 2,688 Clusters, 4,659 Singles), 3,525,894 cell outlines
- Served totals: 8,277 objects (1,137 Islets, 2,577 Clusters, 4,563 Singles); 279 edge-cut objects remain in source records but are not served
- Eligible Islet/Cluster pairs: 3,713
- Physically eligible tissue cells: 3,150,934

Use the release manifest and verification scripts for exact per-release counts and hashes.

## Object model

### Endocrine object class rule (v33)

An endocrine object's class is determined by the same rule before and after cell QC. The class counts only intra whole cells that pass cell QC (area >= 10 µm², inclusive; missing nucleus allowed) and are one of the four endocrine classes:

- Beta
- Alpha
- Delta
- CHGA+ hormone-negative

Classification:
- **No qualifying cell:** no class (kept in object call / QuPath records as disposition `no_qc_endocrine_cell`; not served and not included in counts/densities/denominators/graphs/tables/layers).
- **One qualifying cell:** Single.
- **Two or more qualifying cells:** Islet if calibrated core area >= 962 µm² (whole core), otherwise Cluster.

Other intra cells remain intra cells but do not count toward class. A Single contains exactly one qualifying endocrine cell for class purposes; if a Single outline contains other detections, the Single uses the qualifying cell outline and the other detections are no longer intra cells of that Single.

### Edge and exclusion rules

- Cell QC uses an inclusive 10 µm² area floor, permits a missing nucleus, and excludes cells that fail the 5 µm acquisition-edge inset.
- Objects cut by the image/acquisition edge are edge-exclusion cases and are not served.
- Staining-artifact objects recorded for this line are treated as no-class (`staining_artifact` disposition).
- Every served Islet/Cluster has exactly one 20 µm peri band; Singles/no-class/edge-cut objects do not.
- Endocrine object outlines must not contain interior holes; geometry closure rules are applied during object-call generation.

### Regions

- **intra**: inside the object boundary.
- **peri**: measured region outside the object boundary (commonly peri-islet/peri-cluster, 0-20 µm).

Use region and distance terms explicitly in figures/downloads/analysis.

## Cell labels and phenotype reporting

- Cell labels follow the v33 approved vocabulary in `pubapp/config/v33_cell_labels.json`.
- "Hematopoietic" and "Mesenchymal" are retired labels.
- Endocrine labels require endocrine-object membership and marker evidence.
- A hormone-positive endocrine cell is named by its unique highest scaled INS, GCG, or SST value.
- CHGA-positive endocrine cells without a positive hormone are labeled **CHGA+ hormone-negative**.
- `Islet`, `EndocrineCluster`, and `EndocrineSingle` are anatomical object classes, not endocrine cell-type identities.
- There is no Vascular class. Broad-vascular cells without a determined subtype are reported as Unclassified.
- Endocrine cells in the peri region are reported as a proximity measure, not a separate cell type.

Structural identities (Endothelium Blood Vessel, Endothelium Lymphatic, Neural) require structure membership, >50% of the cell area inside the structure, a positive defining marker, and the qualifying fold-over-level rule.

Phenotype controls in the app are derived from release identity tables. Aggregate controls (for example Endocrine (all), T Cell (all), Macrophage (all)) are aggregates, not additional identities.

## Measurements and files

The release contains prepared summary tables and immutable artifacts used by the app, including:

- object summaries (core area, targets, markers, islet summaries, region pair tables)
- spatial distance tables
- subject tissue tables
- per-islet cell tables
- trajectory H5AD and composition feature table
- image assets/metadata (OME-TIFF and sidecars where used)
- `manifest.json` with hashes and release metadata

Key tracked metadata inputs (repository):
- `data/metadata/DATA_PROVENANCE.md`
- `data/metadata/donor_metadata.csv`
- `data/metadata/phenotype_rules.csv`
- `data/metadata/phenotype_gates_per_image.csv`
- `data/metadata/phenotype_gates_provenance.csv`

## Trajectory

The app serves a precomputed, registered ND-referenced subject-balanced pseudotime for eligible Islet/Cluster objects. It displays the registered score and a PAGA/ForceAtlas2 layout of its two half-scores. No trajectory is fitted in the app.

Interpretation limits:
- cross-sectional ordering only (not a clinical timeline);
- subject groups are observational categories, not disease-stage progression;
- only eligible objects with required typed cells are included.

Method details and historical method notes are in `pubapp/docs/trajectory.md` (technical appendix) and the generation scripts under `data/generation/uniform/v33/generation/pseudotime/`.

## Provenance and validation

- Build and verify releases with `data/generation/build_release_data.R` and `data/generation/verify_release_data.R`.
- Source/release parity checks (schema 5) use `data/generation/verify_release_parity.R`.
- Production mode validates manifest/schema and required artifact hashes before serving data.
- The local API/container smoke tests are not scientific validation; scientific validity comes from the validated data-generation and review process.

## Known limitations

- Cross-sectional subject data cannot establish temporal disease progression.
- Aab+ indicates autoantibody-positive status, not a clinical stage.
- Some historical docs/records describe earlier cohorts or methods; use the current release manifest and this reference for the active v33 line.
- Availability of specific measurements/images depends on the selected release.
