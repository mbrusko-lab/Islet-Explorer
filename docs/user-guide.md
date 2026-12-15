# User guide

This guide explains how to use the Islet Explorer web application.

## What the app shows

Islet Explorer provides read-only exploration of pancreatic islet CODEX multiplexed imaging data from 20 nPOD subjects across ND, Aab+, and T1D subject groups. These are cross-sectional observations and do not establish disease progression.

The publication-facing profile exposes four tabs: **Plot**, **Trajectory**, **Spatial**, and **Viewer**. Statistics and Inflammation are hidden in the current release, and no external AI endpoint is configured.

The served data (v33 generation9) include 8,277 served endocrine objects (1,137 Islets, 2,577 Clusters, 4,563 Singles), 3,525,894 cell outlines, 31 exported marker-value channels, subject demographics, intra/peri composition, and spatial structure measurements. See [Data reference](data-reference.md) for definitions and limitations.

## Subject groups

| Group | Default color (Bright palette) | Description |
|---|---|---|
| ND | #3366CC (blue) | Non-diabetic control subjects |
| Aab+ | #FF6600 (orange) | Autoantibody-positive subjects |
| T1D | #109618 (green) | Type 1 diabetic subjects |

The **Subject status colors** palette selector (Bright default, Paul Tol, Okabe-Ito, Diverging) is available in Plot, Trajectory, and Spatial view controls and stays synced across tabs.

## Common controls

- **Filters:** subject status/selection and available demographic filters (age, sex, autoantibody status) affect the plots and tables shown.
- **Color palette:** selectable in Plot/Trajectory/Spatial; affects plot colors consistently.
- **Downloads:** CSV and PNG exports are generated for the current view. Downloads are session-generated files; they do not modify source data.
- **Help popovers:** control/card help icons explain plot-specific options. Marker-rule and label help is available from phenotype controls.

## Plot tab

The Plot tab summarizes islet/object measurements and composition.

Typical uses:
- compare object measurements by subject status;
- inspect composition by region (intra/peri) and phenotype;
- view subject-level composition summaries.

Object-class rule (displayed data): an object class is determined from intra cells that pass cell QC and are typed Beta, Alpha, Delta, or CHGA+ hormone-negative (v33 endocrine object class rule). Singles are anatomical records with individual object identity. Edge-cut objects are excluded from served counts.

Composition denominators follow the selected region and available measurements. A core with no measured cells has a count of zero and an undefined fraction for that measure.

## Trajectory tab

The Trajectory tab shows the registered ND-referenced, subject-balanced pseudotime for eligible Islet/Cluster objects (1,876 of 3,713 eligible objects from 19 subjects), with a PAGA/ForceAtlas2 display of its two half-scores. No trajectory is fitted in the app; the app reads precomputed trajectory values.

Use this tab to:
- view object positions along the registered pseudotime axis;
- compare distributions by subject status;
- inspect linked selections with other plots.

Interpretation notes:
- pseudotime is a model-based ordering of cross-sectional objects, not a clinical disease timeline;
- Aab+ is autoantibody-positive status, not a clinical stage;
- see [Data reference](data-reference.md#trajectory) for the registered method and limitations.

## Spatial tab

The Spatial tab provides spatial neighborhood and distance-based views.

Available views include:
- phenotype composition and enrichment summaries;
- distance-to-islet profiles;
- subject tissue context views (where available in the release).

Spatial terms:
- **intra** = within an object;
- **peri** = measured region outside the object boundary (for example peri-islet 0-20 µm).

Only reported cell identities and available release measurements appear in controls and exports.

## Viewer tab

The Viewer tab displays approved OME-TIFF image channels for selected subjects/images.

Use this tab to:
- inspect tissue/image context for a selected subject;
- compare channels visually.

Viewer notes:
- only approved local image assets exposed by the release are available;
- image availability depends on the selected data/image release.

## Single-cell drill-down

Click an islet/object in supported plots to open the single-cell drill-down view for that object.

The drill-down shows:
- segmentation/outline context for the selected object;
- per-cell composition and cell-level details available in the release.

Selections are session-local (they do not affect other users).

## Phenotypes and labels

Phenotype choices, group totals, and marker-profile names follow the loaded release identity tables. Group choices such as **Endocrine (all)**, **T Cell (all)**, and **Macrophage (all)** are aggregates, not additional cell identities.

Label rules to keep in mind:
- Endocrine names require endocrine-object membership and marker evidence.
- A hormone-positive cell is named by its unique highest scaled INS, GCG, or SST value; CHGA-positive cells without a positive hormone are labeled **CHGA+ hormone-negative**.
- `Islet`, `EndocrineCluster`, and `EndocrineSingle` are anatomical object classes, not endocrine cell-type identities.
- There is no Vascular class in the app. Broad-vascular cells without a determined subtype are counted as Unclassified.
- Endocrine cells in the peri region are reported as a proximity measure, not a separate cell type.
- Structural identities (Endothelium Blood Vessel, Endothelium Lymphatic, Neural) require structure membership, >50% cell area inside the structure, a positive defining marker, and the qualifying fold-over-level rule.

For full label/provenance rules, see [Data reference](data-reference.md).

## Downloads and data handling

- CSV/PNG downloads reflect the current filtered view.
- The app is non-mutating: it does not accept data uploads and does not alter the versioned release.
- Production serves manifest-validated, read-only release data.

## Troubleshooting (user)

- **No points/rows shown:** clear restrictive filters and confirm the selected subject/status/object type.
- **Plot missing a measurement:** that measurement may be unavailable for the selected release or filtered subset.
- **Viewer image unavailable:** the selected subject/image may not have an approved image asset in the mounted image release.
- **Unexpected empty download:** check current filters/selection before downloading.

For operational issues (service health, release mounting, logs), see [Admin maintenance](admin/maintenance.md).
