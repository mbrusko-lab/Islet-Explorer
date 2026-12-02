QuPath v33 native structure review

PDPN and HLADR acquisition identity

The acquisition workbook and both original marker planes were checked for all 20 donors. ND_6356, Aab_6450, Aab_6505, ND_6516 and T1D_6563 require PDPN on C9 and HLADR on C10. The original v33 images assigned the two names in reverse order. The lymphatic classifier and its donor gate now use physical PDPN in the rebuilt entries. Raw cell statistics and the two corresponding whole-cell typing measurements follow their physical channels.

In Aab_6450, “Circled historical HLADR signal” returns to the original 194 × 165 pixel field at (5422, 4573). Its 468 bright screenshot positions have median raw intensity 11,635.5 on acquisition HLADR and 310.5 on acquisition PDPN. Zero of those positions reach the donor's mean-object threshold of 1,756.4 on the median-filtered PDPN image. The original 468/468 result measured historical HLADR coverage. The same-field comparison displays both antigens. Old bookmarks remain useful for locating the tissue.

Cohort method

The muscular-wall mask and its special continuation rule were removed from the lymphatic classifier for every donor. Proximity to smooth muscle, a vessel wall or its lumen has no role in accepting or rejecting PDPN. The project retains the reviewed Tissue outline. Existing views of the raw wall markers and wall trace bookmarks are available for inspection.

The builder verifies the native 3×3 median-filtered PDPN plane against the acquisition-based reference for the five corrected donors and the original approved archive for the other 15 and runs Lymphatics.json at its original 0.3774 µm calibration. QuPath splits components, preserves holes and edge-touching objects, and clips to archived Tissue geometry. The first gate measures mean PDPN and area on the original inclusive measurement raster. The classified and gated geometry sets must match the corresponding reference. The builder samples the selected objects at native pixel centers inside the reviewed Tissue. The stage table reports these native areas and records the original measurement areas separately.

The existing local bright-edge rule follows marker signal up to 4.5 µm from a candidate. Supported PDPN has priority on a qualifying CD34 footprint, including pixels that also qualify for CD31. B3TUBB nerve evidence and CD31-only evidence retain their separate competition with PDPN. Nerve, lymphatic and blood endothelium are mutually exclusive. CD31 and CD34 may overlap where blood wins, and collagen IV is independent. Every final lymphatic fragment must occupy at least 4 µm² and meet its donor's mean filtered PDPN threshold. Ten entries use the authenticated channel names from the September acquisition audit.

The CD31 bright-tip rule requires at least 1.6 µm² of connected extension with donor-calibrated score at least 0.96 and a core of at least 1.05. The separate trial of three faint CD31 settings increased designated background coverage for every setting. The v32 faint CD31 candidate setting was retained. The sensitivity table records calibration and held-out results.

The per-donor changes and final native mask checksums are recorded in review/donor_changes.csv and each donor’s review JSON.

ND_6232 and earlier review fields

“Review submitted vessel field” opens the earlier zoomed fields and overview on ND_6232. “Circled class boundaries” shows the two earlier yellow circles. The saved lymphatic mask covers 206 of 207 bright in-Tissue pixels in the left circle and 347 of 380 in the right circle. The preceding saved v33 covered 199 and 334 respectively. Another 37 bright pixels fall outside the reviewed Tissue. The ND_6232 circled field table uses the earlier pre-boundary-correction sample as its “prior_lymphatic” column.

ND_6232 uses its previously configured PDPN ridge extension and local normalization. It estimates tissue background every 64 native pixels in overlapping 384-pixel windows. The smoothed PDPN plane is centered on the local median and scaled by the local 85th-to-50th percentile spread with a 15-count floor. Directional filters identify locally contrasted, elongated structures. Compact prior fragments require nearby track support. Independently added fragments require elongated geometry. Final fragments must average at least 938.725 filtered raw units and occupy at least 4 µm².

The original ND_6356 faint boundary and Aab_6450 faint branch were marked on the historically mislabeled channel. Their locations are retained for cross-channel comparison. The Aab_6505 wall bookmark remains available for visual review.

Verification and review files

The project-script rerun rebuilds a donor from its registered OME image, the bundled classifier, Tissue and donor settings. It checks all five layer hashes before installing objects in memory. Saving the image persists a manual rerun. The script uses the local Python and QuPath executables in review/method/runtime.json.

review/verification.json summarizes saved entry verification. QuPath reopens each donor, rasterizes all five saved classes at acquisition resolution, checks the PDPN channel against acquisition-region sums, and verifies the IDs, geometry, measurements, metadata and parents of unrelated annotations and detections. The two project-script replay records are review/rerun_Aab_6450.json and review/rerun_ND_6232.json. review/overlay_checks.json records QuPath's registered overlay checks.

review/fields.tsv indexes the donor bookmarks. review/donor_changes.csv compares v32 to the current v33. review/pdpn_stages.csv and review/ND_6232_removals.csv report the classification and gate stages. review/pdpn_controls.csv reports reference trace and field coverage. review/cd31_boundary_controls.csv and review/cd31_sensitivity.csv report the bright-boundary and faint CD31 evaluations.
