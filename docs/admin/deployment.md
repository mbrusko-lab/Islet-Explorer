# Deployment (admin)

This document describes the production deployment model and release procedure for Islet Explorer. Deployment code/config lives in `deploy/`.

## Model

- The app is served as a read-only Shiny application behind UFRC-managed routing/authentication.
- Production uses a split-release model: application bundle, runtime image, and data release are versioned independently and bound by a release descriptor.
- Scientific data and images are mounted read-only. The app writes only temporary files and operational logs.
- Production is non-mutating and exposes no upload endpoint and no production AI endpoint/key.

## Current production record

- Active release: `split-v33-prod-bd4db94dec53-9b9d8ebd` (activated 2026-12-09 23:24 UTC)
- App: `9b9d8ebd`
- Data: `v33-data-20261209-bd4db94dec53` (v33 generation9, schema 5)
- Runtime: `split-runtime-20261207-v1`
- Rollback: `split-v33-prod-bd4db94dec53-f144c8f4`
- Activation record: `docs/admin/release-records/production-activation-2026-12-09.json`

For the full command-level runbook and environment-specific settings, use `deploy/README.md` and the scripts in `deploy/`.

## Release components

A split release descriptor binds:
- `app/` bundle (tracked application code for the release)
- runtime image digest
- data release (manifest-validated, checksummed)
- release metadata (IDs, schema, checks)

Key scripts:
- `deploy/release-artifacts.py` (`package-app`, `register-runtime`, `seal-data`, `register-data`, `assemble`, `verify`)
- `deploy/build-image.sh`
- `deploy/activate-release.sh`
- `deploy/rollback-release.sh`
- `deploy/verify-deployment.sh`

## Standard release flow

1. **Build/scan runtime image** (software only) from a clean revision.
2. **Package app bundle** from the same source revision.
3. **Seal/verify data release** (manifest + hash verification; schema checks).
4. **Assemble descriptor** (`--change-kind app|data|runtime` as appropriate).
5. **Verify descriptor/release artifacts** before activation.
6. **Activate** with `deploy/activate-release.sh --expected-descriptor ...`.
7. **Run post-activation checks** (health, route, read-only mounts, OME-TIFF range behavior as applicable).
8. **Retain rollback target** and record evidence.

Do not edit active release directories in place.

## Verification checklist

- `Rscript data/generation/verify_release_data.R --data-root <release>`
- `Rscript data/generation/verify_release_parity.R --release-root <release> --source-root <source>` (when applicable)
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

Use `deploy/rollback-release.sh` (or the documented manual rollback in `deploy/README.md`) to restore the prior known-good descriptor/service. Keep the previous release available until the new release is verified.

## Records

Store factual release/activation/verification records under `docs/admin/release-records/`. Keep records neutral and machine-local-path free where possible.
