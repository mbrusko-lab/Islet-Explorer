# Islet Explorer → Lymph Vizkit: generalisation assessment (condensed, 2026-03-06)

> **Archived from the Panc_Floyd claude.ai project on 2026-11-24.** Condensed from chat [57c1e9c9](https://claude.ai/chat/57c1e9c9-0377-48b7-88d6-19c6b13c062a), turn 19, which audited the March 2026 codebase file by file. File sizes, module lists and the colour palette have changed since; re-audit before relying on the percentages. The phase-by-phase plan that implements Strategy B is in [`MASTER_PLAN.md`](MASTER_PLAN.md).

## Conclusion

The modular Shiny structure concentrates islet-specific logic in identifiable places, so generalisation is feasible. Roughly 60 % of application logic (statistics, plotting, image serving, UI framework) was judged domain-agnostic and 40 % islet- or T1D-specific. The hardest part is the data model, because every other layer depends on it.

## Coupling by component

| Component | Domain-specific | Effort to abstract | Main couplings |
|---|---|---|---|
| Data model / keying | ~90 % | 30–50 h | `add_islet_key()` regex `_(core\|band\|union)$`; region tokens `islet_core/band/union`; circular diameter `2*sqrt(core_region_um2/pi)`; union = core + band synthesis |
| Data loading (`data_loading.R`) | ~60 % | 20–30 h | Excel sheet names (`Islet_Markers`, `Islet_Targets`, `Islet_Composition`, `LGALS3`); `Ins_any/Glu_any/Stt_any`; three-level Donor Status; autoantibody columns |
| Globals (`00_globals.R`) | ~70 % | 5–10 h | palette and factor order ND < Aab+ < T1D |
| Statistics | ~10 % | 10–15 h | hard-coded group, size and demographic column names only |
| Plot module | ~40 % | 15–25 h | Markers/Targets/Composition modes; composition option groups; autoantibody filter UI; "Islet Diameter" labels |
| Trajectory | ~30 % | 10–15 h | default heatmap markers; INS-rooted pseudotime and validation criteria |
| Viewer | ~5 % | 2–5 h | default channel highlights INS/GCG/SST/DAPI |
| Spatial | ~35 % | 15–20 h | hard-coded phenotype colours; 20 µm peri-islet zone; donor 6533 special case |
| Segmentation / drill-down | ~20 % | 5–10 h | `PHENOTYPE_COLORS`; `{imageid}_Islet_{N}.csv` naming; `PIXEL_SIZE_UM` |
| AI assistant | ~30 % | 5–10 h | islet/T1D system prompts |
| Python pipeline | ~80 % | 30–50 h | QuPath export formats; min-cells threshold; 20 µm expansion; 21 phenotypes |
| Analysis notebooks | 100 % | rewrite per study | one-off for this dataset |

## Strategies

- **A — re-skin for one new tissue (40–60 h).** Fork and replace terms; fast, but creates a second codebase.
- **B — config-driven generalisation (120–180 h, recommended).** All domain values come from one YAML study config; UI elements are generated from metadata; one codebase serves any tissue. Priority order: config + data model (30–50 h), data loading (20–30 h), UI auto-generation (15–25 h), pipeline parameterisation (30–50 h), renaming/AI prompts/docs (10–15 h).
- **C — plugin framework (250–400 h).** Pluggable data adapters (QuPath, HALO, CellProfiler), structure detectors, neighbourhood calculators and statistical engines; only worthwhile for multi-lab community adoption.

## Structures the core/periphery model fits

| Tissue | Structure | Core | Periphery | Size metric | Progression axis |
|---|---|---|---|---|---|
| Pancreas | Islet | Endocrine parenchyma | Peri-islet zone | Diameter | ND → Aab+ → T1D |
| Kidney | Glomerulus | Capillary tuft | Bowman's capsule + periglomerular | Diameter | Healthy → DKD stages |
| Intestine | Crypt | Epithelial lining | Pericryptal stroma | Depth | Normal → adenoma → carcinoma |
| Lymph node | Follicle / germinal centre | Light/dark zone | Mantle zone | Area | Reactive → lymphoma |
| Liver | Lobule / portal tract | Central-vein zone | Periportal zone | Area | Normal → fibrosis → cirrhosis |
| Lung | Bronchiole | Epithelial lining | Peribronchiolar tissue | Diameter | Normal → asthma/COPD |
| Thyroid | Follicle | Colloid/epithelium | Perifollicular stroma | Diameter | Normal → Hashimoto's |
| Tumour | Tumour nest | Malignant core | Tumour–stroma interface | Area | Grade I → III |

## Consequence for publication

Generalising before publishing would let the paper claim "structure-level analysis for any tissue with core/periphery anatomy, validated on islets" rather than "a tool for islets" — a stronger tool-paper position against Vitessce, Squidpy and similar. That framing is the Lymph Vizkit preprint draft in [`../../manuscripts/`](../../manuscripts/).
