# Islet Explorer

Islet Explorer is a read-only R Shiny application for exploring pancreatic islet CODEX multiplexed imaging data from nPOD subjects. It compares ND, autoantibody-positive (Aab+), and T1D subject groups using cross-sectional measurements; Aab+ is not treated as a clinical disease stage.

Production is live as `split-v33-prod-bd4db94dec53-9b9d8ebd` (activated 2026-12-09 23:24 UTC), serving v33 generation9 data (`v33-data-20261209-bd4db94dec53`, schema 5) with runtime `split-runtime-20261207-v1`. Rollback: `split-v33-prod-bd4db94dec53-f144c8f4`. The development instance is stopped and masked.

Current served data: 20 subjects (7 ND, 7 Aab+, 6 T1D). Scientific tables contain 8,556 objects (1,209 Islets, 2,688 Clusters, 4,659 Singles) and 3,525,894 cell outlines; 8,277 objects are served (1,137 Islets, 2,577 Clusters, 4,563 Singles), and 279 edge-cut objects remain in source records but are not served. There are 3,713 eligible Islet/Cluster pairs and 3,150,934 physically eligible tissue cells.

See [docs/index.md](docs/index.md) for documentation, [docs/data-reference.md](docs/data-reference.md) for data definitions, and [docs/admin/release-records/production-activation-2026-12-09.json](docs/admin/release-records/production-activation-2026-12-09.json) for the activation record.

## What the app provides

- **Plot, Trajectory, Spatial, Viewer tabs** (publication profile). Statistics and Inflammation are hidden in the current release; no production AI endpoint is configured.
- **Single-cell drill-down** for selected islets/objects.
- **Trajectory view** of precomputed registered ND-referenced, subject-balanced pseudotime (no trajectory fitted in the app).
- **Spatial views** for neighborhood composition/enrichment and distance profiles.
- **OME‑TIFF viewer** for approved image assets.
- **CSV/PNG downloads** generated per session; source data is read‑only.

## Run locally

```bash
Rscript data/generation/install_shiny_deps.R

cd pubapp
ISLET_RUNTIME_MODE=production ISLET_DATA_SCHEMA=5 ISLET_DATA_ROOT=/absolute/path/to/release-root \
  Rscript -e 'shiny::runApp(".", port = 7777)'
```

See [docs/workflow.md](docs/workflow.md) for full setup, validation, and data‑generation commands.

## Data generation

```text
data/generation/uniform/v33/endocrine_object_call.py
  -> data/generation/uniform/v33/generation/run_generation.sh
  -> data/generation/uniform/v33/generation/pseudotime/run_pseudotime.sh
  -> Rscript data/generation/build_release_data.R --schema 5 ...
  -> Rscript data/generation/verify_release_data.R --data-root <release>
```

See [docs/data-reference.md](docs/data-reference.md) and [data/generation/uniform/README.md](data/generation/uniform/README.md).

## Repository layout

| Area | Path | Purpose |
|---|---|---|
| Web app | `pubapp/` | Shiny app source, tests, config, static assets |
| Analysis | `notebook/` | Validation/analysis notebooks and reproducible sources |
| Data generation | `data/generation/` | Data prep, release build, verification scripts |
| Data metadata | `data/metadata/` | Tracked provenance and metadata inputs |
| Docs | `docs/` | User, workflow, data reference, admin docs |
| Deploy | `deploy/` | Container/release/deployment code and config |

## Documentation

- [Docs index](docs/index.md)
- [User guide](docs/user-guide.md)
- [Workflow](docs/workflow.md)
- [Data reference](docs/data-reference.md)
- [Deployment (admin)](docs/admin/deployment.md)
- [Maintenance (admin)](docs/admin/maintenance.md)

## License

See [LICENSE](LICENSE). The software license does not authorize redistribution of research data.
