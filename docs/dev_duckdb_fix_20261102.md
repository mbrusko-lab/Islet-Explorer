# Isolated dev DuckDB fix — 2026-11-02

The owner directed the current component build to the live production PubApp,
within the existing DuckDB remediation window, and asked that our DuckDB fix be
developed for the dev PubApp. This branch is the separate dev implementation.
Its application/data-builder base is `b15f0fc`; production's original DuckDB
installer and ongoing build are untouched.

Branch: `security/dev-duckdb-fix-20261102`.
Worktree: `/data/panc_CODEX/Islet-Explorer-duckdb-dev-20261102`.

The implementation restores the exact source transformation previously reviewed
at `3a12daa`: CRAN DuckDB 1.5.2, SHA-256
`55f98a336513a94354f328791c8b94521b9f2e918a57d7e9fe6c0cb6b9a38db6`,
with the two-file Brotli decoder/header port at
`2b942af6319783a5cc3c21d76a8e560e191978b2`, patch SHA-256
`d00033af815fcb214daa9630d9da11b39a191dfab17b0f8cff367157af5806ca`.
It preserves the R API/version and every unrelated source member, patches the
nested archive that configure actually extracts, updates the package MD5 entry,
and always compiles from that verified source without prebuilt object reuse.

This dev branch retains the strict security gate: actual decoder result `0`,
error `-17`, verified source-receipt pins and installed-library hash, source-built
Pillow/system decoder checks, and no High/Critical package findings. It does not
use production's temporary nonblocking DuckDB decision. A failed or incomplete
patch must fail this build.

Build evidence will be under the main workspace's
`tmp/security-duckdb-dev-20261102/`. Required checks are the real decoder regression,
source receipt, package scan, R/Python/app dependency probes, and read-only real
Parquet BROTLI round trips. A matching validated data release and dev runtime
checks are needed before dev activation. Image-only or older-data diagnostic
smokes do not establish a new data release. Production activation belongs to
the separate component build session; coordinate host changes with that session.
