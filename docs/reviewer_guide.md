# Islet Explorer — Journal Reviewer Guide

This guide describes the publication-profile interface. It does not describe hidden
development modules or certify a scientific data release.

Current release and state: [CLAUDE.md § Current state](../CLAUDE.md#current-state).

The [generation README](../scripts/uniform/v33/generation/README.md) explains data processing and
the [user guide](user_guide.md) describes controls in more detail. A passing software, security or
packaging check is not scientific acceptance.

## Access and data handling

- Live URL: `https://islet-explorer.rc.ufl.edu/islet-explorer/` (authentication required;
  use the access link and release notice supplied by the journal).
- Username: supplied in the journal's confidential reviewer instructions.
- Password: supplied separately through the confidential reviewer channel.
- Supported clients: current desktop Firefox, Chrome, Edge, or Safari. The interface is
  designed for a desktop viewport at least 1,200 pixels wide.

The site is classified **Sensitive** during peer review. Do not share its credential,
direct image links, screenshots containing case-level information, or downloaded data
outside the journal's review process. Report a suspected credential disclosure to the
support contact immediately.

The application accepts no uploads and cannot modify its scientific release. CSV and PNG
downloads are generated in temporary session storage and returned through the browser;
downloading a file does not alter the hosted data. Files saved to your computer remain
Sensitive reviewer material and should be handled according to the journal's policy.

## Reviewer-visible tabs

The publication profile contains **Plot, Trajectory, Spatial and Viewer**, in that order.
The data hold 20 subjects (7 ND, 7 Aab+, 6 T1D) and 8,277 served objects (1,137 Islets, 2,577
Clusters and 4,563 Singles). Counts, phenotype choices and aggregate definitions follow the loaded
release's manifest and label groups. Endocrine cell totals use exactly Beta, Alpha, Delta and CHGA+
hormone-negative. Anatomical Islet/Cluster/Single objects are distinct from cell
identities. An object's class counts only its intra cells that pass cell QC and are typed to one of
those four endocrine classes; objects with none, and objects cut by the image edge, are not served.
Phenotype controls, plots and downloads show reported cell identities.
Original regional totals include every eligible cell. The default subject status palette is Bright
(ND #3366CC, Aab+ #FF6600, T1D #109618).

### Plot

Explore marker expression, target measurements, hormone fractions, reviewer-facing cell
phenotypes, peri-islet proportions, and structural microenvironment measurements by object
area (µm²) and subject status.
Age, sex, autoantibody, subject status, and object-area filters constrain the displayed cohort.
Click an islet point to open segmentation and single-cell drill-down. The plot and its
filtered summary/distribution data can be downloaded.

### Trajectory

The trajectory shows one registered ordering of islets and clusters. The app
reads the registered values and fits nothing.

**What pseudotime is.** Pseudotime is a score, not a measured time. Each object is compared with
ND objects of similar size on nine cell-type fractions: four endocrine fractions of the intra
region, and five immune fractions of the intra and peri (0–20 µm) regions together. The score is
0 at the ND mean. Pseudotime is the object's percentile of that score, from 0 to 1, counted so
that every subject has the same share of the axis. Only objects with at least one typed intra
β cell are on the axis. No object serves as a starting point. The score is a cross-sectional
ordering; chronology is unknown.

**Status line.** The line at the top of Data controls gives three counts.

| Part of the line | Current data |
|---|---:|
| eligible objects | 3,713 |
| on the axis (at least one typed intra β cell) | 1,876 |
| subjects, each 1/19 of the axis | 19 |

The other 1,837 eligible objects have no typed intra β cell and no pseudotime. Eligible objects are
Islets and Clusters, whose classes count only intra cells that pass cell QC and are typed Beta,
Alpha, Delta or CHGA⁺ hormone-negative (2026-12-07).

**Scatter.** Each point is one object. Its horizontal position is its pseudotime, or its score
when "Pseudotime scale" is set to "Score". Its vertical position is the measure chosen under
"Y axis": the cell-type ratio (default, log1p per intra endocrine cell) or a marker mean.
Trend lines count every subject equally (95% band on by default).
With "Spread tied points" ticked, points at the same position are moved apart for display only.
The three strips under the scatter show, for ND, Aab+ and T1D, where along the axis that state's
objects lie, again with every subject counted equally.

**Hover.** The hover of a point lists its values and up to three notes.

| Note | Meaning |
|---|---|
| "Largest one-cell shift" | the largest change of the object's pseudotime when one of its cells is added, removed or assigned to another of the nine classes |
| "1–2 intra endocrine cells" | the object has one or two typed intra endocrine cells |
| "Outside the ND size range" | its typed intra endocrine cell count, or its total of intra and peri (0–20 µm) cells, is lower or higher than in every ND object on the axis |

**Statistics line.** The line under the scatter always reads "Marker means and cell-type ratios are not
tested against the score." The registered tests are only in the CSV file that the button beside the
line downloads (all 30 registered rows).

**Pseudotime by subject.** One box per subject shows the pseudotime of that subject's objects on the
axis. A marker shows the subject median. The percentage under each subject ID is the share of the
subject's eligible objects that are on the axis. Subjects are ordered ND, Aab+, T1D.

**PAGA card.** The card is drawn on request: tick its checkbox. It is a picture of the two halves
of the score in two dimensions (27 clusters). It does not order the objects and is not evidence for the score.
No object is marked as a start, and the axes have no units. It offers no clinical colourings and has no text banner.

The "?" help of each card and control panel gives the definitions and the method.

The PAGA coordinates, UMAP coordinates, and multi-feature heatmap rows can be downloaded
as CSV; publication-sized plots can be downloaded as PNG. Click an islet to open its
segmentation and cell view.

Marker values are per-image scaled measurements averaged over intra cells, not scVI expression.
The heatmap separately standardizes its displayed markers.
CODEX INS intensity is not an approved quantitative between-subject hypothesis endpoint
under the recorded acquisition restriction; see the
[measurement review](ins_measurement_review_20261026.md).

### Spatial

Inspect a subject's tissue cells, islet Leiden clusters, peri-islet phenotype enrichment
and signed distance from islets. Large tissue views are rendered as static
plots for stability. Filtered spatial rows and the displayed aggregate results can be
downloaded where a CSV button is present. Neighborhood Analysis has two cards: **Phenotype
composition & enrichment** and **Distance-to-islet profile**.

Structure area, cell-area overlap, distance and structure-qualified cell identity are
different measurements. Marker positivity alone does not assign a generic Endothelial or
Neural type: those identities require their corresponding structure qualification. There is no
Vascular class; the 82 broad-vascular cells whose subtype is undetermined are Unclassified.
Endocrine cells in the peri region are a measure of proximity to other endocrine objects, not a
cell type.

Inspect the subject's OME-TIFF image with the bundled Avivator viewer and configurable marker
channels. The browser requests only needed byte ranges from the large image. First access
to an image may be slower than later navigation. Clicking an islet in Plot or Trajectory
selects the corresponding subject image when that mapping is available. The image is chosen from the **Select Image:** dropdown.

## Features intentionally absent

Statistics and Inflammation are hidden and AI is off in the journal-review release. The service
makes no Navigator/OpenAI request and has no production API key.

## Reproducibility and problem reports

A reviewer release is pinned to one Git commit, OCI image digest, and checksummed data/image
release for the duration of a review round. The project will document any emergency
security update that changes reviewer-visible behavior.

If an action fails, contact the support contact given in the journal's reviewer instructions with:

1. Date, time, and time zone.
2. Browser and version.
3. Active tab and selected filters/feature.
4. The visible error text or a screenshot that does **not** contain the password.

Do not send the password or downloaded scientific rows in an ordinary email or issue.
