# Shiny App Tests & CI

Current release and state: [CLAUDE.md § Current state](../../../CLAUDE.md#current-state).

Automated checks for the R Shiny app (`app/shiny_app/`). Run in CI by
`.github/workflows/shiny-app-ci.yml` on pushes/PRs that touch the app, release
scripts, deployment assets, or the workflow itself.

## What runs

1. **Parse check** — `tests/parse_check.R` syntax-parses every `R/*.R` file plus
   `app.R`. Catches syntax errors without loading any package or data.
2. **Unit tests** — `tests/run_tests.R` runs the `testthat` suite in
   `tests/testthat/` (35 test files). It covers the balanced trajectory, plot
   types and figures, microenvironment, object counts, security boundaries,
   workbook analysis, viewer readiness and subject wording, plus the pure
   statistical helpers in `R/utils_stats.R` (behind the hidden Statistics tab),
   synthetic-data parity checks for the DuckDB/Parquet backend, manifest/path
   tamper detection and indexed GeoPackage bounding-box reads. These need no
   scientific data and no Python bridge. CI requires zero skipped tests
   (`scripts/run_ci_r_tests.R`), so every backend package below must be
   installed there.
3. **Further CI steps** (`.github/workflows/shiny-app-ci.yml`) — the release
   vocabulary test `scripts/tests/test_v33_release_vocabulary.R`; the `app`,
   `parity` and `extraction` suites through `scripts/run_ci_r_tests.R`; the
   runtime lint `deploy/lint-runtime-r.R`; a Python parse check; and Bandit on
   the deployed Python runtime.

4. **Statistics audit harness** — `tests/manual/stats_audit.R`. **Manual/local only**
   (not in CI; historical, written for the frozen H5AD, which is absent from this checkout): it drives the *real* `plot_server` → `statistics_server` chain
   headlessly with `shiny::testServer` against the frozen H5AD, and pins each of the
   six defects from the Jul 2026 correctness pass. This is the layer that catches
   silent no-ops and size-dependent method switches — the class of bug the unit
   tests structurally cannot see, because those live in module reactives rather
   than in `utils_stats.R`. Skips cleanly (exit 0) when data or packages are absent.

## Run locally

```bash
cd app/shiny_app
Rscript tests/parse_check.R      # syntax check
Rscript tests/run_tests.R        # unit tests

# Statistics audit (historical; needs the frozen H5AD, reticulate and a working H5AD path)
export ISLET_AUDIT_CACHE=/tmp/islet_audit_cache.rds   # optional: persist the ~40s load
Rscript tests/manual/stats_audit.R
```

Recorded on the frozen data (2026-08-14; historical, not reproducible without it): **26 checks, 0 failures**, reproducing the
audit's own numbers — min-cells sweeping 5382 → 4246 → 689 islets, pairwise
`df ≈ 12.1` (Satterthwaite, not `Inf`), and the subject-level AAb test at
`p = 0.6703` against the islet-level `1.6e-15` it replaced.

### Testing the Plot and Statistics modules

- With the antibody checkboxes clear, every subject in the selected disease groups is eligible. The audit checks that all three groups reach Statistics.
- **The two modules are chained**, so one `testServer` call cannot drive both:
  `statistics_server` consumes `plot_returns$raw_df_prezero`. Stage 1 drives
  `plot_server` and grabs `session$returned$raw_df_prezero()` as a plain data
  frame; stage 2 passes it in as a constant reactive. `stats_run()` is an
  `eventReactive(ignoreInit = TRUE)` — fire it with `setInputs(run_tests = 1)`.

Packages CI requires: `testthat`, `shiny`, `dplyr`, `tidyr`, `tibble`, `lme4`,
`lmerTest`, `DBI`, `duckdb`, `digest`, `jsonlite`, `sf` (with the GPKG driver),
`lintr`, `data.table`, `ggplot2` 4.0.3, `plotly` 4.12.0, `ragg` and `destiny`
(`shiny-app-ci.yml`, "Verify non-optional test capabilities"). Install with:

```r
install.packages(c("testthat", "shiny", "dplyr", "tidyr", "tibble", "lme4", "lmerTest",
                   "DBI", "duckdb", "digest", "jsonlite", "sf", "lintr", "data.table",
                   "ragg", "destiny"))
# ggplot2 4.0.3 and plotly 4.12.0 are pinned versions.
```

## Why CI does not launch the full app

The complete app needs (a) heavy runtime deps — `sf` (GDAL/GEOS/PROJ),
`shiny`, `plotly` — and (b) a manifest-backed release root (`ISLET_DATA_ROOT`).
The repository's `data/` holds only the rules and metadata CSVs; the scientific
data are sealed release roots outside the checkout. CI therefore
parse-checks the app files and unit-tests the data-independent utilities.

To launch the full app locally, point `ISLET_DATA_ROOT` at a sealed release root
(values as production sets them):

```bash
cd app/shiny_app
ISLET_RUNTIME_MODE=production ISLET_DATA_SCHEMA=5 ISLET_DATA_ROOT=<sealed release root> \
  Rscript -e 'shiny::runApp(".", port = 7777)'
```

Users get a change only through a split release (`deploy/README.md`).

## Adding tests

Drop `test-*.R` files in `tests/testthat/`. Dependencies and the code under test
are loaded once by `tests/testthat/helper-setup.R` (sourced automatically before
the test files). Keep new tests data-independent so they run in CI.

## Auto-install R in Claude Code web sessions (SessionStart hook)

A fresh Claude Code on the web container has **no R**, so the checks above can't run
until R is installed. This repo ships a `SessionStart` hook that installs R + the
test packages automatically at the start of every web session:

- `.claude/hooks/session-start.sh` — installs `r-base-core` plus the precompiled
  `r-cran-*` Debian packages (testthat, dplyr, tidyr, tibble, lme4, lmerTest). It is
  idempotent (skips what's already present), remote-only (`$CLAUDE_CODE_REMOTE`
  guard, so it's a no-op on local machines), and always exits 0 so it never blocks
  session startup.
- `.claude/settings.json` — registers the hook under `hooks.SessionStart`.

The hook runs **synchronously**, so the session waits until R is ready (no race
where the agent runs tests before the packages exist). The `r-cran-*` debs install
fast on Ubuntu and bundle their own system dependencies (BLAS/LAPACK, gfortran
runtime) — no compilation. The assertion count changes as coverage grows; use the
testthat summary from the current checkout rather than a recorded count. The suite was
verified after a clean install when this release candidate was prepared.

The hook installs only 6 packages, fewer than CI requires (list above), so a zero-skip
run is not possible in a web session. The **full app** also cannot be launched
there — it needs a sealed release root (see above).
To disable the hook, remove the `SessionStart` entry from `.claude/settings.json`.
