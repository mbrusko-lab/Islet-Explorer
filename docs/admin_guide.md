# Islet Explorer — Administration & Operations Guide

Developer- and maintainer-facing reference for rebuilding the app data, deploying the Shiny app, and troubleshooting. End-user feature documentation lives in [user_guide.md](user_guide.md).

Current release and state: [CLAUDE.md § Current state](../CLAUDE.md#current-state).

**Current workflow:** the served data are v33 generation9 (schema 5, 20 subjects; 8,556 objects in the scientific tables, 3,525,894 cell outlines). Follow [the v33 endocrine object call](v33_endocrine_object_call_20261207.md) and `scripts/uniform/v33/` (`endocrine_object_call.py`, `generation/`).

Production is `split-v33-prod-bd4db94dec53-9b9d8ebd` (live since 2026-12-09 23:24 UTC; image `sha256:919eafe3…`); rollback is `split-v33-prod-bd4db94dec53-f144c8f4`. The development instance `islet-explorer-dev` is stopped and masked (since 2026-12-09), and the legacy single-image releases were archived on 2026-12-09. The release procedure is in [deploy/README.md](../deploy/README.md) and the receipts are in [evidence/](evidence/). Not recorded since early November: the off-campus acceptance run, reviewer credential delivery, the VM reboot test, and renewal of allocation `RC83797` after 2026-11-30.

**Live reviewer URL (authentication required):**
`https://islet-explorer.rc.ufl.edu/islet-explorer/`

> **Deployment authority:** [deploy/README.md](../deploy/README.md) and
> [PUBAPPS_UFRC_HANDOFF.md](../PUBAPPS_UFRC_HANDOFF.md) define the reviewer
> deployment contract and its dated history. Any older mutable-code, direct-nginx, Apptainer, or AI-key instruction in
> historical notes is not a production procedure.

The receipts establish actual active services, not merely provisioned endpoints.
Production stopped relying on a dated DuckDB exception on 2026-11-05 and the current
runtime passes the strict decoder gate. Neither security nor browser checks replace
scientific validation. The separate outside-network acceptance and reboot tests are
not recorded since early November; see [UFRC readiness](ufrc_readiness.md).
Historical failed reports and earlier v1 diagnostics remain preserved.

---

## Data Pipeline

### Current uniform workflow

Follow [v33_endocrine_object_call_20261207.md](v33_endocrine_object_call_20261207.md),
[scripts/uniform/README.md](../scripts/uniform/README.md) and `scripts/uniform/v33/`
(`endocrine_object_call.py`, `generation/`). The earlier H5AD rebuild below is
historical compatibility processing, not the current workflow. Subject 78 must remain
absent.

The earlier v19/v20 Lymphatic-only update procedure and the selected-component v2
counts are history; see [the admin history](history/admin_guide_history.md). Full hashes and
source/release parity establish packaging fidelity, not biological accuracy.

### Earlier pipeline — compatibility only

The earlier `scripts/reaggregate_islets.py` pipeline (H5AD rebuild, neighborhood metrics,
per-islet cell CSVs, per-subject tissue CSVs) belonged to the first frozen release. Its
commands, counts and lineage are described in [the admin history](history/admin_guide_history.md);
it does not repair a current root. Use [the evidence index](ufrc_readiness.md) and the
generated release manifest for current release validation.

#### Earlier upstream data sources

| Source | Location | Description |
|--------|----------|-------------|
| Single-cell H5AD | `single_cell_analysis/CODEX_scvi_BioCov_phenotyped_newDuctal.h5ad` | scVI-embedded and phenotyped single cells; downstream pipeline artifacts retain audited legacy Harmony/DPT experiments |
| Groovy TSV exports | `panc_CODEX/results/groovy_exports/` | QuPath islet measurements (earlier frozen cohort) |

See `data/DATA_PROVENANCE.md` for the complete lineage documentation including validation results.

---

## Deployment & Administration

### Architecture

```
reviewer HTTPS + Basic Auth
  ↓ UFRC high-availability reverse proxy
Provisioned VM private listener: production :3838
  (dev :3839 is stopped and masked)
  ↓ rootless Podman forwarding
immutable Shiny container 0.0.0.0:3838
  ├── manifest-backed data + images (read-only)
  └── bounded temporary files + operational logs (read/write)
```

### Updating the App

Production has completed its recorded validation and activation, and the
current runtime passes the strict decoder gate. Future updates still need their own
matching image/data evidence and must preserve the prior release for rollback.

For the authorized release, never edit or `git pull` into an active release. Build and scan a clean,
digest-pinned OCI image; build and fully checksum-verify a new data release; then
follow the split procedure: `deploy/release-artifacts.py` (`package-app`, `register-runtime`,
`seal-data`, `register-data`, `assemble --change-kind`, `verify`), then
`deploy/activate-release.sh --expected-descriptor`. The 2026-12-09 releases ran through this
sequence. `activate-release.sh` health-checks the new Quadlet service and restores the
prior unit on failure. Use `deploy/rollback-release.sh` for an explicit rollback. See the
deployment runbook for complete commands and required evidence.

### Local Development

```bash
cd app/shiny_app
ISLET_DATA_ROOT=/absolute/path/to/explicit-review-root Rscript -e 'shiny::runApp(".", port = 7777)'
# Then open http://localhost:7777 in browser
```

Port 7777 is for local testing only. Select the data root explicitly and retain its
scientific status in review notes. These example commands do not change the older,
inactive `islet-explorer-local.service`, the review unit
`islet-explorer-local-review-20261103-r2.service` (still enabled but failed since
2026-12-09), or the active production service, or establish an unaccepted root as a
release.

### R Dependencies

```
shiny, shinyjs, plotly, ggplot2, dplyr, tidyr, readxl, sf, jsonlite,
RColorBrewer, scales, anndata, reticulate, lmerTest, lme4, emmeans
```

### Python Dependencies

```bash
conda activate scvi-env
# scanpy, anndata, scvi-tools, sklearn, scib-metrics, scipy, pandas, numpy
```

The production app environment is independently pinned by
`deploy/requirements-python.lock`; do not substitute the mutable pipeline environment in
the reviewer image. The scVI packages above describe legacy pipeline capability; the
frozen v19/v20 manifests explicitly record `scvi_required: false`.

---

## Troubleshooting

### Production app fails to load

1. Confirm the selected instance and its recorded release. Only the production instance is
   active (dev is masked); inspect the current state before changing it.
   Run `deploy/verify-deployment.sh` with that release root and expected image reference.
2. Inspect the sanitized service journal and Shiny log; do not print environment values or
   reviewer request URLs containing query strings.
3. Verify the active data manifest in full mode. Production must fail closed on a missing
   artifact or hash mismatch; do not enable the development fallback.

### Local development app fails to load

1. Confirm the explicit `ISLET_DATA_ROOT` and its manifest/provenance.
2. Check required H5AD, summary, geometry, subject and cell artifacts against that root's
   inventory. Historical fixed file sizes are not a completeness check.
3. Check the pinned R/Python environment and the error log.
4. The Excel loader is historical development compatibility only; production must not
   fall back to a different dataset.

### No phenotype or demographic filters

Check that the loaded root and prepared summaries match. Current phenotypes follow the
frozen identity/label-group contract, not the old 19-rule CSV. Missing fields require a
source correction and a coherent rebuild; do not fill them from another version's tables.

### No neighborhood metrics in Plot selector

Check the selected root's neighborhood artifacts and prepared summary fields, then the
feature's current tab placement. Correct source mismatches through the uniform workflow
and recheck parity; the earlier per-islet file is not the current contract.

### Single-cell drill-down not available

Check the selected object identifier against the root's cell/geometry inventory and
production spatial tables. Do not infer completeness from an old fixed CSV count or
repair a uniform root with the historical extraction script.

### Segmentation viewer shows "No GeoJSON found"

1. Check the release's `data/geometry/<case>.gpkg` (the file the viewer reads) and its release manifest.
2. Case ID zero-padding: GeoJSON files use 4-digit padded IDs (`0112.geojson`), data uses unpadded (`112`). The app handles this automatically via `sprintf("%04d", ...)` fallback.

### Statistics tab shows no results

Statistics is disabled in the publication profile. If explicitly enabled for local
development, its historical module uses the Plot sidebar. Ensure:

1. A feature is selected in the Plot sidebar
2. At least 2 disease groups are checked
3. The diameter range includes some islets

### Spatial tab tissue scatter is empty

Check the selected subject, current filters and root-specific donor/spatial inventory.
The current comparison cohort has 20 subjects. If Leiden data are missing, inspect the
recorded embedding cohort and artifacts before rebuilding through the uniform workflow.

### AI assistant shows error or no response (development only)

The reviewer release intentionally has no AI panel or key; this is expected. Do not add a
Navigator/OpenAI credential to production. Development AI configuration is outside the
approved reviewer data flow and requires a separate local secret plus appropriate review.

### Leiden or trajectory data appear inconsistent

Check the root's recorded embedding method, eligible object cohort and identity hashes.
Earlier v19/v20 roots used endocrine composition, and the current release uses the registered ND-referenced subject-balanced pseudotime (since 2026-12-04); historical raw-marker/scVI layouts are different
artifacts. Do not copy coordinates from another H5AD to make a plot appear correct.
Rebuild derived outputs from the chosen identities and rerun parity. Visual separation
alone does not establish correct processing or biological progression.

### Drill-down does nothing or Viewer flickers on macOS (fixed Jun 2026)

Earlier builds had two macOS-only problems: clicking a plot point did nothing (macOS suppresses plotly's `plotly_click` event), and the Viewer tab flickered/reloaded continuously (the WebGL `<iframe>` was destroyed and recreated on every reactive update — heavy flicker under Firefox's WebRender compositor on macOS, Mozilla bug #1555544). Both are fixed:

- **Drill-down** clicks are read from native pointer events by the linked-plot script (`app/shiny_app/www/trajectory-links.js`), so they work even when `plotly_click` is suppressed; the Plot and Trajectory plots route through the shared `select_islet_from_key()` resolver.
- **Viewer** mounts the iframe once and updates its `src` in place via `session$sendCustomMessage`, so the WebGL canvas is never recreated.

If these symptoms reappear on macOS, confirm the active release manifest points to the
expected image digest and hard-refresh the browser. Do not kill individual production R
workers or modify container code in place; activate a rebuilt release through the runbook.
On the Plot tab, enable **Show individual points** so there are per-islet points to click.
If Viewer flicker remains specific to a Retina display, investigate Avivator's
device-pixel backing-buffer behavior in a separate tested image build.
