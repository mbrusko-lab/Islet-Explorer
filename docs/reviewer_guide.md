# Islet Explorer — Journal Reviewer Guide

This guide describes the publication-profile interface. It does not describe dormant
development modules or certify a scientific data release.

**Current status, 2026-11-04:** production is live as
`pubapps-2026-11-ui-refresh-1659c9d`. Its schema-5 data passed 25/25 parity
checks, host verification passed, and authenticated public-proxy acceptance
passed 15/15. The release preserves the exact named v19 endocrine cells and
the isolated DG Lymphatic revision. The November 3 display and card-control
changes are included. Consult the [deployment record](container_security_20261102.md),
[live receipt](evidence/pubapps_live_20261104_ui_refresh.json), and the review
round's release/access notice for availability. The strict-DuckDB
[dev release](evidence/dev_duckdb_deployment_20261103.json) is independently
live and unchanged. The local preview has been stopped; its historical checks
are in the [local review record](local_duckdb_review_20261103.md). A designated
clean off-campus acceptance run and host reboot test remain pending.

The [workflow user guide](workflow_user_guide.md) explains data processing, component
selection and release checks; the [user guide](user_guide.md) describes controls in more
detail. A passing software, security or packaging check is not scientific acceptance.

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
Counts, phenotype choices and aggregate definitions follow the loaded root's manifest and
frozen label groups. The v19/v20 comparison cohort has 20 donors (7 ND, 7 Aab+, 6 T1D);
older 15-donor counts and the legacy 19-rule CSV are not the current data contract.
The frozen comparison roots are historical references. In the selected-component
release, endocrine cell totals use exactly Beta, Alpha, Delta and CHGA+
hormone-negative. Anatomical Islet/Cluster/Single objects are distinct from cell
identities. Phenotype controls, plots and downloads show reported cell identities.
Original regional totals include every eligible cell.
An object with no named endocrine core cells retains its structure and counts,
but its endocrine composition is unavailable. A positive region from the
original image classifier does not imply a positive corrected mean for every
cell inside it. The method help records the selected assignment rule.

### Plot

Explore marker expression, target measurements, hormone fractions, reviewer-facing cell
phenotypes, peri-islet proportions, and structural microenvironment measurements by islet
diameter and donor status.
Age, sex, autoantibody, donor status, and diameter filters constrain the displayed cohort.
Click an islet point to open segmentation and single-cell drill-down. The plot and its
filtered summary/distribution data can be downloaded.

### Trajectory

The v33 development trajectory shows one registered ordering of islets and clusters. The app
reads the registered values and fits nothing.

**What pseudotime is.** Pseudotime is a score, not a measured time. Each object is compared with
ND objects of similar size on nine cell-type fractions: four endocrine fractions of the intra
region, and five immune fractions of the intra and peri (0–20 µm) regions together. The score is
0 at the ND mean. Pseudotime is the object's percentile of that score, from 0 to 1, counted so
that every donor has the same share of the axis. Only objects with at least one typed intra
β cell are on the axis. No object serves as a starting point. The score is a cross-sectional
ordering; chronology is unknown.

**Status line.** The line at the top of Data controls gives three counts.

| Part of the line | v33 development data |
|---|---:|
| eligible objects | 3,850 |
| on the axis (at least one typed intra β cell) | 1,897 |
| donors, each 1/20 of the axis | 20 |

The other 1,953 eligible objects have no typed intra β cell and no pseudotime. Eligible objects are
Islets and Clusters, whose classes count only intra cells that pass cell QC and are typed Beta,
Alpha, Delta or CHGA⁺ hormone-negative (2026-12-07).

**Scatter.** Each point is one object. Its horizontal position is its pseudotime, or its score
when "Pseudotime scale" is set to "Score". Its vertical position is the measure chosen under
"Y axis": a cell-type fraction in percent, a cell-type ratio or a marker mean. For a fraction,
the axis title names the cells it is a percentage of. Trend lines count every donor equally.
With "Spread tied points" ticked, points at the same position are moved apart for display only.
The three strips under the scatter show, for ND, Aab+ and T1D, where along the axis that state's
objects lie, again with every donor counted equally.

**Hover.** The hover of a point lists its values and up to three notes.

| Note | Meaning |
|---|---|
| "Largest one-cell shift" | the largest change of the object's pseudotime when one of its cells is added, removed or assigned to another of the nine classes |
| "1–2 intra endocrine cells" | the object has one or two typed intra endocrine cells |
| "Outside the ND size range" | its typed intra endocrine cell count, or its total of intra and peri (0–20 µm) cells, is lower or higher than in every ND object on the axis |

**Statistics line.** With a cell-type fraction on the Y axis, the line under the scatter reports
the registered test of that fraction against the score. The app computes no test. The line gives
the median over donors of a correlation measured inside each donor, the number of donors, how
many donors share the sign, a p value, a q value and the percentage of objects that hold the
cell class. For one of the nine fractions of the score, the line says that its trend along
pseudotime is built in and that the test uses the other half of the score only. A fraction that
could not be tested reads "Not estimable" with the reason. With a ratio or a marker on the Y axis
the line reads "Marker means and cell-type ratios are not tested against the score." The button
beside the line downloads every registered test as a CSV file.

**Pseudotime by donor.** One box per donor shows the pseudotime of that donor's objects on the
axis. A marker shows the donor median. The percentage under each donor ID is the share of the
donor's eligible objects that are on the axis. Donors are ordered ND, Aab+, T1D.

**PAGA card.** The card is drawn on request: tick its checkbox. It is a picture of the two halves
of the score in two dimensions. It does not order the objects and is not evidence for the score.
No object is marked as a start, and the axes have no units.

The "?" help of each card and control panel gives the definitions and the method.

The PAGA coordinates, UMAP coordinates, and multi-feature heatmap rows can be downloaded
as CSV; publication-sized plots can be downloaded as PNG. Click an islet to open its
segmentation and cell view.

For frozen v19/v20, marker values are per-image scaled measurements averaged over core
cells, not scVI expression. The heatmap separately standardizes its displayed markers.
CODEX INS intensity is not an approved quantitative between-donor hypothesis endpoint
under the recorded acquisition restriction; see the
[measurement review](ins_measurement_review_20261026.md).

### Spatial

Inspect donor tissue cells, islet Leiden clusters, peri-islet phenotype enrichment,
infiltration, and signed distance from islets. Large tissue views are rendered as static
plots for stability. Filtered spatial rows and the displayed aggregate results can be
downloaded where a CSV button is present.

Structure area, cell-area overlap, distance and structure-qualified cell identity are
different measurements. In the v20 method, marker positivity alone does not assign a
generic Endothelial or Neural type: those identities require their corresponding
structure qualification. The current component-selection review must reconcile this
rule with the selected v19 endocrine cells before a new scientific release.

### Viewer

Inspect the donor OME-TIFF image with the bundled Avivator viewer and configurable marker
channels. The browser requests only needed byte ranges from the large image. First access
to an image may be slower than later navigation. Clicking an islet in Plot or Trajectory
selects the corresponding donor image when that mapping is available.

## Features intentionally absent

AI, Statistics, and Inflammation are disabled in the journal-review release. The service
makes no Navigator/OpenAI request and has no production API key. Their source modules may
remain in the repository, but they are neither mounted in the reviewer UI nor initialized
by its server.

## Reproducibility and problem reports

A reviewer release is pinned to one Git commit, OCI image digest, and checksummed data/image
release for the duration of a review round. The project will document any emergency
security update that changes reviewer-visible behavior.

If an action fails, contact `[SUPPORT NAME / EMAIL]` with:

1. Date, time, and time zone.
2. Browser and version.
3. Active tab and selected filters/feature.
4. The visible error text or a screenshot that does **not** contain the password.

Do not send the password or downloaded scientific rows in an ordinary email or issue.
