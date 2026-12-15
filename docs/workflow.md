# Workflow guide

This guide covers local development, data generation/validation, and the repository layout.

## Repository map

| Area | Path | What it contains |
|---|---|---|
| Web app | `pubapp/` | Shiny app (`app.R`, `R/`, `www/`, `python/`, `tests/`, `config/`) |
| Analysis notebooks | `notebook/` | Validation notebooks plus `src/` and `app_reference/` sources |
| Data generation | `data/generation/` | Data prep/build/validation scripts (including `uniform/`, `hpg/`, and release tools) |
| Tracked data metadata | `data/metadata/` | Provenance and tracked metadata CSV/MD inputs |
| Documentation | `docs/` | User, workflow, data reference, admin docs |
| Deployment code/config | `deploy/` | Container build, release, verification, and runtime config |

## Prerequisites

### R (app and R-side validation)

- R >= 4.2 (release/runtime images use a pinned R version; see `deploy/`).
- Install app dependencies:

```bash
Rscript data/generation/install_shiny_deps.R
# for a complete local trajectory stack:
INSTALL_BIOC=1 Rscript data/generation/install_shiny_deps.R
```

### Python (data generation / selected app helper code)

Python dependencies are script-specific. For the release/runtime container, use the pinned lockfile in `deploy/requirements-python.lock`. For local data-generation work, use the environment documented by the specific script family under `data/generation/`.

## Run the app locally

Run against a sealed, manifest-validated release root (production mode):

```bash
cd pubapp
ISLET_RUNTIME_MODE=production ISLET_DATA_SCHEMA=5 ISLET_DATA_ROOT=/absolute/path/to/release-root \
  Rscript -e 'shiny::runApp(".", port = 7777)'
```

Notes:
- `ISLET_DATA_ROOT` must point to an explicit release root.
- Production mode fails closed if required release artifacts/hashes are missing.
- Do not point production mode at mutable work-in-progress data.

## Data generation workflow (v33 line)

The current data line is v33 generation9 (schema 5). The high-level flow is:

```text
structures/object review inputs
  -> data/generation/uniform/v33/endocrine_object_call.py
  -> data/generation/uniform/v33/generation/run_generation.sh
  -> data/generation/uniform/v33/generation/pseudotime/run_pseudotime.sh
  -> Rscript data/generation/build_release_data.R --schema 5 ...
  -> Rscript data/generation/verify_release_data.R --data-root <release>
```

Primary references:
- `data/generation/uniform/README.md` (uniform pipeline)
- `data/generation/uniform/v33/generation/README.md` (v33 generation)
- `docs/data-reference.md` (rules/definitions/provenance summary)

### Build a release data directory

Example (schema 5):

```bash
Rscript data/generation/build_release_data.R \
  --h5ad /path/to/islet_explorer.h5ad \
  --image-root /path/to/ome_tiffs \
  --cells-dir /path/to/cells \
  --output-dir /path/to/releases \
  --release-name islet-explorer-data-YYYYMMDD
```

Optional inputs (as applicable): `--trajectory-h5ad`, `--donor-metadata`, `--composition`, `--export-root`, `--enforce-export-consistency`.

The builder writes a manifest-validated immutable release directory. It does not modify source inputs.

### Verify a release

```bash
Rscript data/generation/verify_release_data.R \
  --data-root /path/to/releases/<release-name>
```

For schema-5 source/release parity checks (when source roots are available):

```bash
Rscript data/generation/verify_release_parity.R \
  --release-root /path/to/releases/<release-name> \
  --source-root /path/to/source-root
```

## App checks

Parse-check app R files:

```bash
Rscript pubapp/tests/parse_check.R
```

Run app test suites (same runner used by CI):

```bash
Rscript data/generation/run_ci_r_tests.R app
Rscript data/generation/run_ci_r_tests.R stats
Rscript data/generation/run_ci_r_tests.R spatial
Rscript data/generation/run_ci_r_tests.R viewer
```

## Notebook workflow

Notebooks and their reproducible `src/` files live under `notebook/`. The app-reference exports are under `notebook/app_reference/`; generated `out/` tables remain ignored.

## Deployment workflow

Deployment code/config is in `deploy/`. Use the admin docs for operations:

- [Admin deployment](admin/deployment.md)
- [Maintenance](admin/maintenance.md)

For container image build (software image only):

```bash
bash deploy/build-image.sh \
  --tag localhost/islet-explorer:local \
  --version local \
  --base-image <approved-base@sha256:digest> \
  --scan-dir /tmp/islet-explorer-scan
```

## Change safety checklist

Before merging changes that affect paths or behavior:

- update path references in R/Python/deploy/workflows/tests/docs;
- run parse/tests relevant to the touched area;
- confirm no stale paths (`app/shiny_app`, top-level `scripts/`, `pubapp/shiny`, `notebook/analysis/pubapp-validation`) remain;
- confirm docs links resolve;
- for release/data changes, run release validation and record the resulting manifest/receipt.
