# Islet Explorer documentation

Islet Explorer is a read-only web application and data-generation workflow for exploring pancreatic islet CODEX multiplexed imaging data from nPOD subjects.

## Start here

- **Use the app:** [User guide](user-guide.md) — tabs, controls, filters, downloads, and interpretation notes.
- **Run locally / generate data:** [Workflow guide](workflow.md) — local setup, data generation, validation, and repo map.
- **Data and methods reference:** [Data reference](data-reference.md) — dataset scope, object/cell rules, measurements, provenance, and limitations.
- **Deploy or operate:** [Admin deployment](admin/deployment.md), [Runtime security](admin/security.md), and [Maintenance](admin/maintenance.md).

## Project areas

| Area | Path | Purpose |
|---|---|---|
| Web app | [`pubapp/`](../pubapp/) | Shiny application (UI, server, plotting, viewer, app tests) |
| Analysis notebooks | [`notebook/`](../notebook/) | Validation and analysis notebooks |
| Data generation | [`data/generation/`](../data/generation/) | Scripts for data preparation, release build, and verification |
| Data metadata | [`data/metadata/`](../data/metadata/) | Tracked provenance and metadata inputs |
| Documentation | [`docs/`](./) | User, workflow, data, and admin documentation |
| Deployment | [`deploy/`](../deploy/) | Container, release, and deployment code/config |

## Current release state

Production is `split-v33-prod-bd4db94dec53-9b9d8ebd` (activated 2026-12-09 23:24 UTC), serving v33 generation9 data (`v33-data-20261209-bd4db94dec53`, schema 5) with runtime `split-runtime-20261207-v1`. Rollback is `split-v33-prod-bd4db94dec53-f144c8f4`. The development instance is stopped and masked.

Current served data: 20 subjects (7 ND, 7 Aab+, 6 T1D). The scientific tables contain 8,556 objects (1,209 Islets, 2,688 Clusters, 4,659 Singles) and 3,525,894 cell outlines; 8,277 objects are served (1,137 Islets, 2,577 Clusters, 4,563 Singles). The 279 edge-cut objects remain in source records but are not served. There are 3,713 eligible Islet/Cluster pairs and 3,150,934 physically eligible tissue cells.

See [Data reference](data-reference.md) for details and [Admin release records](admin/release-records/production-activation-2026-12-09.json) for the activation record.
