# Runtime security (admin)

This is the current security policy for the software-only Islet Explorer runtime. Dated release records remain evidence, not permission to reuse an expired exception.

## Required image gate

Every new runtime image must:

- build from one committed revision and a digest-pinned base in `deploy/base-image.lock`;
- install R/Python dependencies from pinned, checksum-verified inputs;
- pass the actual Brotli regression probe in `deploy/verify-brotli.py`, including Pillow linkage and DuckDB's embedded decoder;
- include the resolved R/Python inventories and SBOM;
- pass Syft/Grype with no High or Critical package finding; and
- bind the immutable image, scan, source revision, and base digest in the release evidence.

Package inventory scanning alone is insufficient: Pillow and DuckDB can carry decoders that are absent from ordinary package metadata. `deploy/scan-image.sh` retains the raw report on failure and issues an attestation only for a passing decoder report and package scan.

## DuckDB policy

New builds use the current checksum-pinned DuckDB source in `deploy/duckdb-lock.json`. `deploy/install-duckdb-source.R` installs that source into an R library visible at runtime and writes a source receipt. The Brotli verifier requires the matching version, lock hash, installer hash, source URL/hash, and a successful runtime regression probe.

The currently published runtime may still contain the separately reviewed DuckDB 1.5.2 source backport. That exact version/receipt remains an explicit legacy identity for verification and rollback, not a template for new builds. Unknown DuckDB versions, missing provenance, and probe failures are blocking.

## Historical remediation window

A 2026-11-02 owner direction temporarily allowed one specific DuckDB 1.5.2 decoder finding through 2026-11-10 UTC. That window expired, and new scans do not emit or accept a deferral. Release verification retains the historical path only so already-published evidence can be checked without rewriting it.

## Operational rules

- Do not bake app code, scientific data, OME-TIFFs, credentials, or `.Renviron` into the runtime.
- Mount app/data/images read-only and retain writable state only in bounded logs and temporary storage.
- Keep rollback artifacts until the candidate has passed deployment, route, data, and viewer checks.
- Do not alter evidence after it is bound into a release manifest; rescan or rebuild when an input changes.

See [Deployment](deployment.md), [Maintenance](maintenance.md), and `deploy/BASE_HARDENING.md` for supporting details.
