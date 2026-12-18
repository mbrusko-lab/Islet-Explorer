# Deployment (admin)

This document describes the production deployment model and release procedure for Islet Explorer. Deployment code/config lives in `deploy/`.

## Model

- The app is served as a read-only Shiny application behind UFRC-managed routing/authentication.
- Production uses a split-release model: application bundle, runtime image, and data release are versioned independently and bound by a release descriptor.
- Scientific data and images are mounted read-only. The app writes only temporary files and operational logs.
- Production is non-mutating and exposes no upload endpoint and no production AI endpoint/key.

## Current production record

- Active release: `split-v33-prod-bd4db94dec53-44911454` (activated 2026-12-18 18:53 UTC; runtime change for UFRC request 86262)
- App: `44911454`
- Data: `v33-data-20261209-bd4db94dec53` (v33 generation9, schema 5)
- Runtime: `split-runtime-20261218-v1` (image `sha256:e65b341e…`; DuckDB 2.0.1, Node 24.24.0)
- Rollback: none without a rebuild. The earlier runtime images (`919eafe3`, `e14329ba`) carry DuckDB 1.5.2 and were deleted from the VM; do not restore them.
- Development instance: masked, no image.
- Activation record: `docs/admin/release-records/production-activation-2026-12-18.json`

This page is the command-level release overview. Script-specific environment settings and validated historical records live beside the relevant scripts in `deploy/`; image security requirements are in [Runtime security](security.md).

## Release components

A split release descriptor binds:
- `pubapp/` bundle (tracked application code for the release)
- runtime image digest
- data release (manifest-validated, checksummed)
- release metadata (IDs, schema, checks)

Key scripts:
- `deploy/release-artifacts.py` (`package-app`, `register-runtime`, `seal-data`, `register-data`, `assemble`, `verify`)
- `deploy/build-image.sh`
- `deploy/activate-release.sh`
- `deploy/rollback-release.sh`
- `deploy/verify-deployment.sh`

## Build an exact runtime revision

Runtime builds ignore uncommitted files: the builder exports the selected revision with `git archive`. Commit the complete candidate before testing it.

```bash
REV="$(git rev-parse HEAD)"
BASE="$(sed '/^[[:space:]]*#/d; /^[[:space:]]*$/d' deploy/base-image.lock)"
EVIDENCE="/staging/islet-explorer-evidence/${REV}"

bash deploy/build-image.sh \
  --revision "$REV" \
  --tag "localhost/islet-explorer:${REV}" \
  --version "$REV" \
  --base-image "$BASE" \
  --scan-dir "$EVIDENCE"

python3 deploy/runtime-inputs.py "$PWD" "$REV"
deploy/export-image.sh sha256:<image-id-from-build> \
  "/staging/islet-explorer-${REV}.oci.tar"
```

Keep the scan directory, OCI archive, `.metadata`, and `.sha256` files together. The build must pass the dynamic Brotli probe, package scan, dependency probes, and immutable-identity checks before registration.

## Build and verify data

Build into a fresh output directory and never overwrite an existing release:

```bash
Rscript data/generation/build_release_data.R \
  --source-root /source/data-root \
  --image-root /source/ome-tiffs \
  --output /staging/releases/DATA_ID/data \
  --schema 5 \
  --materialize copy

Rscript data/generation/verify_release_data.R \
  --root /staging/releases/DATA_ID/data \
  --schema 5 \
  --mode full

Rscript data/generation/verify_release_parity.R \
  --source-root /source/data-root \
  --image-root /source/ome-tiffs \
  --release-root /staging/releases/DATA_ID/data \
  --output-prefix /staging/evidence/DATA_ID/parity
```

Stage that data under the project layout required by `release-artifacts.py`, then seal and register it:

```bash
python3 deploy/release-artifacts.py seal-data \
  --project-root /pubapps/<account>/islet-explorer \
  --source-release DATA_SOURCE_ID \
  --data-schema 5 \
  --expected-images 20

python3 deploy/release-artifacts.py register-data \
  --project-root /pubapps/<account>/islet-explorer \
  --data DATA_ID \
  --source-release DATA_SOURCE_ID
```

## Package and assemble split artifacts

Package the app from a committed revision, register the scanned runtime, and assemble a descriptor after the requested scientific/acceptance checks have produced a bound validation JSON:

```bash
python3 deploy/release-artifacts.py package-app \
  --project-root /pubapps/<account>/islet-explorer \
  --app APP_ID \
  --repo "$PWD" \
  --revision "$REV"

python3 deploy/release-artifacts.py register-runtime \
  --project-root /pubapps/<account>/islet-explorer \
  --runtime RUNTIME_ID \
  --scan-dir "$EVIDENCE" \
  --runtime-input-sha256 "$(python3 deploy/runtime-inputs.py "$PWD" "$REV")"

python3 deploy/release-artifacts.py assemble \
  --project-root /pubapps/<account>/islet-explorer \
  --release RELEASE_ID \
  --app APP_ID \
  --data DATA_ID \
  --runtime RUNTIME_ID \
  --validation /staging/evidence/validation.json \
  --change-kind runtime

python3 deploy/release-artifacts.py verify \
  --release-dir /pubapps/<account>/islet-explorer/releases/RELEASE_ID
```

The first split descriptor uses `--change-kind runtime` and omits
`--base-release`. For later updates, use `app` or `science` only when reusing the
baseline runtime and data with `--base-release`; use `data` or `runtime` when
either independent artifact changes.

## Standard release flow

1. **Build/scan runtime image** (software only) from a clean revision.
2. **Package app bundle** from the same source revision.
3. **Seal/verify data release** (manifest + hash verification; schema checks).
4. **Assemble descriptor** (`--change-kind app|data|runtime` as appropriate).
5. **Verify descriptor/release artifacts** before activation.
6. **Activate** the verified descriptor with `deploy/activate-release.sh --project-root ... --release ...`.
7. **Run post-activation checks** (health, route, read-only mounts, OME-TIFF range behavior as applicable).
8. **Retain rollback target** and record evidence.

Do not edit active release directories in place.

## Verification checklist

- `Rscript data/generation/verify_release_data.R --root <release> --schema 5 --mode full`
- `Rscript data/generation/verify_release_parity.R --release-root <release> --source-root <source> --output-prefix <evidence-prefix>` (when applicable)
- `deploy/release-artifacts.py verify ...`
- `deploy/verify-deployment.sh ...` (or project-standard equivalent)
- App route health check returns success
- Expected release descriptor/IDs match the activated service

## Access and security notes

- External access is controlled by UFRC routing and authentication configuration.
- Production containers run without privileged settings required by the app design.
- No secrets, API keys, or mutable scientific data should be baked into the runtime image.
- Browser/runtime diagnostics must not expose sensitive data.

## Rollback

Use `deploy/rollback-release.sh` to restore the prior known-good descriptor/service. Keep the previous release available until the new release is verified.

## Records

Store factual release/activation/verification records under `docs/admin/release-records/`. Keep records neutral and machine-local-path free where possible.
