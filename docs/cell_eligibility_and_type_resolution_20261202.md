# Cell eligibility and type resolution

Current release and state: [README.md § Current state](../README.md#current-state). The rule below is current; the status lines marked 2026-12-02 are the state of that day.

The December 2 decision applies to all 3,525,977 segmented cells from the 20-subject v33 inventory (generation9 holds 3,525,894 cell outlines). The cell-area minimum is inclusive at **10 µm²**. Missing nuclear outlines permit counting and typing from cell and membrane measurements. A nucleus-dependent measurement, including Ki67 status, requires a usable nuclear outline. Geometry rules for a supplied nucleus that fills the cell or rasterizes to zero still apply.

| Cohort | Cells | Use |
|---|---:|---|
| Previously analyzed | 2,683,540 | Carry forward the reviewed phenotype or panel-undetected label |
| Additional cells eligible for typing | 486,190 | Count as physical cells and record the phenotype as Unresolved identity pending resolution (2026-12-02; generation9 still records 308,512 Unresolved identity cells, `typing/verified_label_counts.json`; how many of the 486,190 were resolved is not determined here) |
| All eligible for counting and typing | 3,169,730 | Denominator for physical-cell density and typing coverage |
| Eligible for nucleus-required analysis | 2,850,033 | Starting denominator for nuclear endpoints, subject to endpoint-specific measurement availability |
| Remaining geometry exclusions | 356,247 | Preserve the UUID and its failed rules in the inventory |

The 486,190 additions comprise 106,464 former marker conflicts, 319,697 cells without a nuclear outline, and 60,029 with a usable nucleus admitted by the lower floor. Each cell appears once. A cell passing both the outline and area overrides is counted under missing outline. The outline-missing group has whole-cell and membrane signal. Nuclear and cytoplasm-specific readouts are unavailable. The status Unresolved identity contributes to physical counts and typing coverage. Estimates of named-type composition should report the unresolved fraction alongside the denominator used.

## Worklist for assigning identities

Use the subject and object UUID in the [typing queue](../data/development/cell-eligibility-20261202/typing_queue.parquet) to join the [eligibility ledger](../data/development/cell-eligibility-20261202/eligibility), the [rebuilt measurements](../data/development/cell-eligibility-20261202/typing/redsea), and the [QuPath project](../data/development/cell-eligibility-20261202/qupath/project.qpproj). The ledger retains the previous phenotype, class, and QC reasons. For the 106,464 conflicts, the audit recorded four distinct reasons.

| Prior conflict reason | Cells | Resolution step |
|---|---:|---|
| Shared markers only | 71,413 | Seek cell-localized lineage-defining markers and apply the existing lineage prerequisites. Shared markers alone leave the identity unresolved. |
| No supported specific lineage | 31,037 | Re-evaluate the defining markers against subject-specific background and positive controls. Record weak signal or insufficient evidence when a call cannot be made. |
| Endocrine signal outside an accepted object | 3,996 | Overlay hormone and CHGA signal with the cell, neighboring cells, and original Single, EndocrineCluster and Islet boundaries. Check membership by UUID and preserve evidence for isolated endocrine cells. Proximity alone cannot establish a type. |
| Competing supported types | 18 | Inspect all 18 cell and neighbor outlines in the defining channels. Record the supported lineage, a possible merged segmentation, or persistent ambiguity. |

1. **Check corrected channels first.** Across the five subjects with corrected PDPN and HLA-DR assignments, 1,146 previously excluded cells changed positivity for at least one marker. They overlap the four rows above. Use the queue's `physical_marker_call_changed` field, verify channel order against the acquisition and apply the original lineage and tissue-compartment requirements to those UUIDs.
2. **Use the measurement compartments each cell supports.** Begin with the reviewed panel, subject-specific positivity thresholds, tissue masks, and whole-cell or membrane inputs. Examine signal inside the contour and along the shared boundary with a positive neighbor. Compare 10–<20 µm² cells with small reviewed cells of the same subject and tissue compartment. For outline-missing cases use only the available whole-cell and membrane evidence. Preserve missing nuclear state as unavailable. A type rule requiring unavailable features must abstain.
3. **Validate the proposed calls before promotion.** Hold out entire subjects and stratify by lineage, tissue compartment, cell size and outline status. Fit decision rules on training subjects. Use reviewed cells and native channel overlays as references. Hide nucleus-derived features in a matched set of reviewed cells to test how well the reduced feature set works. Assess actual outline-missing examples separately because the masked controls still have intact nuclei. For each rule report the number of test cells and subjects, precision against the reference, recall, abstention, and a subject-resampled interval where estimable. A proposed promotion target is at least 90% held-out precision for the class and applicable morphology group. Sparse or unsupported groups stay unresolved pending additional evidence.
4. **Record every decision.** Produce one row per queued donor/UUID with prior reason, proposed type or unresolved reason, defining markers with compartment and threshold, spatial evidence, competing explanation, confidence and rule version. Attach native overlays for the competing cases and a stratified sample of promotions and abstentions. Show subject-level counts moving from unresolved to each type, plus counts remaining unresolved.
5. **Reconcile before using the new labels.** Verify unique keys, each promoted cell's membership in the queue, and agreement between saved native classes and tabular calls. The promoted and still-unresolved counts must sum to 486,190. The physical cohort remains 3,169,730 and the nucleus-eligible cohort 2,850,033. Show the change in named-type composition with the denominator and unresolved fraction labeled.

## Reading the current files

Open the development QuPath project to inspect registered image pixels, native contours, class labels and the two eligibility flags in each cell's metadata. Prior marker calls in that hierarchy describe the earlier typing. Use the rebuilt REDSEA Parquets for quantitative comparison and future type assignment. The rebuild includes the newly eligible cells in neighbor spillover correction. For cells without a usable outline, `Ki67_pos` is unavailable even when a whole-cell Ki67 intensity exists. Use `qc_nucleus_eligible` when calculating nuclear endpoints and their denominators.

All 3,525,977 measurement rows matched the eligibility ledger by subject and UUID. Across all 319,697 eligible cells without an outline, each acquired channel had finite whole-cell and membrane values and missing nuclear and cytoplasm-specific values. The lowest per-subject, per-channel correlation between the uncompensated whole-cell raster mean and its matched QuPath reference was 0.984. [Measurement verification by subject](../data/development/cell-eligibility-20261202/measurement_verification.csv)

The current deliverables implement eligibility and provide the worklist. As of 2026-12-02, named-type assignments for the reopened cells were the next analysis (see the generation9 count above). [Eligibility graph](../data/development/cell-eligibility-20261202/eligibility_change.png) · [Subject counts](../data/development/cell-eligibility-20261202/donor_counts.csv) · [Native project verification](../data/development/cell-eligibility-20261202/review_verification.json) · [Source audit and image evidence](../output/cell_exclusion_audit_20261202/REPORT.md)
