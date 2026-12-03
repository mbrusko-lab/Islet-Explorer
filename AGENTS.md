# Figure preparation

Use Arial for all text in figures, slides, and figure supplements. Use black text for titles, axis labels, tick labels, legends, annotations, and tables. Use colored text only when the color directly identifies a data value or category.

Choose heatmap and spatial-map color scales from the distribution of the values being plotted. Inspect the rendered figure at its intended viewing size. A reader should be able to distinguish the values that matter to the scientific question using the legend.

If most observations look nearly the same color, check the central range, zeros, missing values and extremes. Use clearly labeled intervals or a justified transform when they reveal meaningful variation. Keep a common scale across panels intended for comparison, and state any clipping or per-image normalization. If the measurements genuinely vary little, show the values or their distribution directly.

## Cell labels

Use the current approved vocabulary for v33 cell identities, broad classes, figure legends, exports and status reports. The vocabulary is in `app/shiny_app/config/v33_cell_labels.json`. “Hematopoietic” and “Mesenchymal” are retired cell labels. Historical evidence fields such as `supported_compartment` record provenance. Assign a public class only through its current evidence rule. Report an established broad lineage at the supported level and keep subtype determination separate. In particular, a historical compartment value alone cannot assign Stromal, Fibroblast, Acinar or Ductal. Generate reported cell counts with `scripts/uniform/verified_label_counts.py` from the checksum-bound typing inventory. Use the source evidence ledger to adjudicate classification questions.

For confirmed residual exocrine epithelium, apply the pancreas registry's CK19 split. Whole-cell REDSEA CK19 above the section-specific positivity threshold gives Ductal. A measured value at or below the threshold gives Acinar. Record a missing measurement separately. If the cell meets a competing lineage rule, resolve that identity using the reviewed cell and object evidence. Record the specific competing evidence. An accepted exocrine cell with measured CK19 has a defined subtype under this rule.
