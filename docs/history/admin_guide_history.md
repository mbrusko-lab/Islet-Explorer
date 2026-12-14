> **Unreliable AI-derived record — pending owner review. Do not use as authority.**

> **Historical record (2026-12-10).** Historical admin procedures moved from docs/admin_guide.md; not current. Current state: [CLAUDE.md § Current state](../../CLAUDE.md#current-state).

For a **Lymphatic-only update**:

1. Prepare a fresh root from an explicitly selected baseline, preserving measurements,
   QC and endocrine membership.
2. Bind it with `scripts/uniform/typing/structure_update.py`. Its immutable calibration
   context is separate from the new live Lymphatic geometry.
3. Regenerate permitted structure context and endpoints. Reuse calibration;
   `levels.py` and `canary.py` refuse recalibration of a bound run.
4. Run `identity.py` for every bound image into its fresh identity directory. The CLI
   automatically runs `audit_structure_update.py` in a fresh external report directory.
   Named endocrine identities, marker positivity/canary/folds, measurements/QC and
   unrelated context must stay unchanged; changed labels must involve Lymphatic cells
   within the old/new footprint.
5. Review image evidence and reconcile selected components. Passing the isolation audit
   establishes consistency, not scientific acceptance.

Use the workflow guide for commands and prerequisites. The earlier diagnostic in
[the component comparison](../v19_v20_component_comparison_20261102.md) used initial-v20
calibration to test isolation. The later [component build](../component_build_20261102.md)
preserves the selected v19 endocrine contract and tests the DG change against its matched
control. Do not rerun the historical all-marker v20 driver for a structure-only revision.

After reconciliation, rebuild summaries, marker scales, embeddings, spatial tables and
geometry mappings from the coherent candidate. Endocrine-object and release guards must
pass; do not hide unnamed cells by broadening an aggregate. Full hashes and source/release
parity establish packaging fidelity, not biological accuracy.


### Historical 15-subject pipeline — compatibility only

The 2026-09-08 source preparation distinguishes the 5,214-observation trajectory
H5AD from prepared app tables: `core_area` and `comp` each have 5,382 rows,
`targets_all` has 48,438, `markers_all` has 64,584, and `combined_pairs` has 21.
The counts in the historical pipeline below refer to their named artifacts,
not to every runtime summary. Use [the evidence index](../ufrc_readiness.md) and
the generated release manifest for current release validation.

#### Rebuilding the historical app data

The historical pipeline rebuilt `data/islet_explorer.h5ad` from its older source labels.
The following commands are retained for reproducing that artifact, not repairing a current
uniform root:

```bash
# Activate the Python environment
conda activate scvi-env

# Step 1: Reaggregate islets + trajectory + Leiden (~15 min)
python scripts/reaggregate_islets.py
# → islet_analysis/islets_core_fixed.h5ad (5,214 islets)
# → data/adata_ins_root.h5ad (+ pseudotime + UMAP)
# → islet_analysis/islets_core_clustered.h5ad (+ Leiden at 4 resolutions)

# Step 2: Compute neighborhood metrics (from 2.6M-cell single-cell H5AD)
python scripts/compute_neighborhood_metrics.py
# → data/neighborhood_metrics.csv (5,214 rows × ~100 cols, per-phenotype enrich_z_* and min_dist_*)

# Step 3: Extract per-islet cell CSVs (for drill-down viewer)
python scripts/extract_per_islet_cells.py
# → data/cells/*.csv (5,214 files, ~203 MB)

# Step 4: Extract per-donor tissue CSVs (for Spatial tab scatter, independent of islet filtering)
python scripts/extract_per_donor_tissue.py
# → data/donors/*.csv (15 files, ~78 MB)

# Step 5: Build enriched H5AD (trajectory + groovy + neighborhood + Leiden + donor metadata)
python scripts/build_h5ad_for_app.py
# → data/islet_explorer.h5ad (~70 MB)
```

#### Historical lineage

```
CODEX_scvi_BioCov_phenotyped_newDuctal.h5ad  (2.6M cells, canonical single-cell)
  ↓ scripts/reaggregate_islets.py (min_cells=0, require_paired=True)
islets_core_fixed.h5ad  (5,214 islets, proteins + scVI embeddings + trajectory + Leiden)
  ↓ scripts/build_h5ad_for_app.py (+ groovy + neighborhood + donor metadata)
data/islet_explorer.h5ad  (complete app data, incl. Leiden clustering)
```

Branch pipelines:
- `scripts/compute_neighborhood_metrics.py` — peri-islet composition, immune metrics, enrichment z-scores, distances
- `scripts/extract_per_islet_cells.py` — individual cell CSVs for drill-down
- `scripts/extract_per_donor_tissue.py` — per-subject tissue CSVs for Spatial tab scatter
- Leiden clustering from `islet_analysis/islets_core_clustered.h5ad` (4 resolutions) — merged by `build_h5ad_for_app.py`

#### Historical upstream data sources

| Source | Location | Description |
|--------|----------|-------------|
| Single-cell H5AD | `single_cell_analysis/CODEX_scvi_BioCov_phenotyped_newDuctal.h5ad` | 2.6M cells, scVI-embedded and phenotyped; downstream pipeline artifacts retain audited legacy Harmony/DPT experiments |
| Groovy TSV exports | `panc_CODEX/results/groovy_exports/` | QuPath islet measurements (15 subjects × 4 types) |
| GeoJSON boundaries | `data/json/*.geojson` | Islet segmentation polygons |
| Spatial lookup | `data/islet_spatial_lookup.csv` | Islet centroid coordinates |

See `data/DATA_PROVENANCE.md` for the complete lineage documentation including validation results.
