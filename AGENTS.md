# Figure preparation

Use Arial for all text in figures, slides, and figure supplements. Use black text for titles, axis labels, tick labels, legends, annotations, and tables. Use colored text only when the color directly identifies a data value or category.

Choose heatmap and spatial-map color scales from the distribution of the values being plotted. Inspect the rendered figure at its intended viewing size. A reader should be able to distinguish the values that matter to the scientific question using the legend.

If most observations look nearly the same color, check the central range, zeros, missing values and extremes. Use clearly labeled intervals or a justified transform when they reveal meaningful variation. Keep a common scale across panels intended for comparison, and state any clipping or per-image normalization. If the measurements genuinely vary little, show the values or their distribution directly.

## Spatial terminology

Use **intra** for the region within an object and **peri** for the measured region outside its boundary. Identify the object and physical distance when relevant, for example “intra-islet” and “peri-islet (0–20 µm).” Use “intra” and “peri (0–20 µm)” for panels comparing both islets and clusters. Use these terms in figures, legends, Methods, alt text, slides, app displays, downloads and reports. Check the rendered text. Preserve immutable source identifiers for traceability.

## Final-state dependencies

Use the final cell identities, eligibility flags, object inventory, native contours and tissue masks for every derived measurement. When a cell's identity or QC changes, rerun the endocrine object class call first (below). When a cell or object changes, recompute dependent intra and peri memberships, neighboring objects' measurements, structural coverage, distances, denominators, graph inputs, plots and exports. Verify these against an independent reconstruction by donor and UUID before releasing a dataset. Reopen the native project and release files. Keep any comparison explicitly requested on an earlier anatomical inventory separately identified with its own source and denominators.

## Endocrine object class

Owner rule, 2026-12-07, the same before and after cell QC: "The object class for after cell qc is the same as before qc: these endocrine objects' cell counts are restricted to the four endocrine classes i.e. the singles rule is the same for clusters/islets in that the cell count are strictly endocrine for assigning object class."

An endocrine object's class counts only its intra whole cells that pass cell QC (area ≥ 10 µm², inclusive; a missing nucleus is allowed) and are Beta, Alpha, Delta or CHGA+ hormone-negative, counted before the 5 µm edge inset. None: no class; the object keeps its UUID, outline and native class with disposition `no_qc_endocrine_cell` and is in no served count, density, denominator, graph, table or layer. One: Single. Two or more: Islet at a calibrated core area of at least 962 µm² (the whole core, QC-failed cells included), otherwise Cluster. Other intra cells stay intra cells but do not count toward the class. No cell is retyped for this; an object whose class changes gets a new name, and UUIDs never change. `scripts/uniform/v33/endocrine_object_call.py` applies it, the generation (`scripts/uniform/v33/generation/`) checks it, and the release builder and the app loader check every served object against it (`app/shiny_app/R/object_class_rule.R`). Any later change to a cell's type or QC reruns the object call. See `docs/v33_endocrine_object_call_20261207.md`.

Working rules (owner, 2026-12-07): write an owner rule into `CLAUDE.md` and `AGENTS.md` when it is given, so that it reaches every tool and session; when objects turn up whose cells contradict their class (for example a Cluster or Islet with zero or one qualifying cell), raise them with the owner instead of filing them under a new category.

## Cell labels

Use the current approved vocabulary for v33 cell identities, broad classes, figure legends, exports and status reports. The vocabulary is in `app/shiny_app/config/v33_cell_labels.json`. “Hematopoietic” and “Mesenchymal” are retired cell labels. Historical evidence fields such as `supported_compartment` record provenance. Assign a public class only through its current evidence rule. Report an established broad lineage at the supported level and keep subtype determination separate. In particular, a historical compartment value alone cannot assign Stromal, Fibroblast, Acinar or Ductal. Generate reported cell counts with `scripts/uniform/verified_label_counts.py` from the checksum-bound typing inventory. Use the source evidence ledger to adjudicate classification questions.

For confirmed residual exocrine epithelium, apply the pancreas registry's CK19 split. Whole-cell REDSEA CK19 above the section-specific positivity threshold gives Ductal. A measured value at or below the threshold gives Acinar. Record a missing measurement separately. If the cell meets a competing lineage rule, resolve that identity using the reviewed cell and object evidence. Record the specific competing evidence. An accepted exocrine cell with measured CK19 has a defined subtype under this rule.
