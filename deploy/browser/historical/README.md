# Historical browser checks

Current release and state: [README.md § Current state](../../../README.md#current-state).

`check-reviewed-islets.mjs` checks the withdrawn September 18 schema-4
corrected-boundary candidate. Its 21-subject counts, 1,431 HPAP rows, and
unavailable-trajectory expectations are tied to that old candidate. The
current release uses the checks in the parent directory.

Moved here on 2026-12-06 because the app no longer contains the elements or
data they test. Nothing runs them except CI's syntax check of
`check-all-donor.mjs`; run against the current release, each fails or times out.

| Script | Tested | Removed by |
|---|---|---|
| `check-all-donor.mjs` | schema-3 all-subject candidate: 21 subjects including 78, PAGA data at load, ratio-only trajectory controls | `6b7884b`, `b8a3101`, `6a00184`, `82a12b2` (2026-09-23 to 2026-10-20); subject 78 removed 2026-10-15 |
| `check-schema4-trajectory.mjs` | schema-4 candidate root (`candidate.json` schema 4) and its Spatial and Trajectory ids | the same commits |
| `check-frozen-trajectory.mjs` | frozen-release trajectory exports (15 subjects) (INS/GCG features, `pt_scale` raw/rank) for `data/generation/tests/audit_frozen_trajectory_exports.py` | `6d09dc8` (registered pseudotime, 2026-12-06) |
| `check-plot-load.mjs` | schema-4 Plot start-up (2026-09-22): frozen phenotype names and an empty state for identities absent from that candidate | `6b7884b` (2026-09-23); v33 names differ (`CD4 Tcell`, `CD8a Tcell`, `Macrophage_LGALS3±`) |
| `check-ui-review-20261021.mjs` | the 2026-10-21 UI review: composition Leave out, the "peri-islet band" title, 13 clinical Spatial UMAP colourings | `6e00d8a`, `583865a`, `b0378d1` |

The current release checks are `../check-app.mjs` (standard and `--expanded true`),
`../check-trajectory-links.mjs` and the focused card checks listed in `../README.md`.
