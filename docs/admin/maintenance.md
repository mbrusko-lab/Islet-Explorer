# Maintenance

This guide covers routine checks and common operational issues.

## Routine checks

- Confirm the active service and release descriptor match the intended release.
- Run health checks (`deploy/verify-deployment.sh` or the project-standard check for the environment).
- Confirm data/image mounts are read-only.
- Confirm logs are being written to the expected operational location.
- Confirm rollback release is still available.

## Local smoke run

```bash
cd pubapp
ISLET_RUNTIME_MODE=production ISLET_DATA_SCHEMA=5 ISLET_DATA_ROOT=/absolute/path/to/release-root \
  Rscript -e 'shiny::runApp(".", port = 7777)'
```

## Common issues

### App fails to start in production mode
- Check `ISLET_DATA_ROOT` points to a sealed release root.
- Verify manifest/schema and file hashes with `data/generation/verify_release_data.R`.
- Check required runtime env vars (for example `ISLET_RUNTIME_MODE`, `ISLET_DATA_SCHEMA`).

### Missing images in Viewer
- Confirm the image release/mount is present and readable.
- Confirm the data release image paths resolve to approved mounted assets.
- Check browser console/network errors for blocked range requests.

### Plot/table is empty
- Confirm current filters are not excluding all rows.
- Confirm the measurement exists in the selected release.
- Check app logs for data query errors.

### Deployment verification fails
- Compare expected descriptor IDs (app/data/runtime/image digest) to the activated service.
- Re-run release artifact verification before activation.
- Use rollback if health checks fail after activation.

## Log and diagnostic handling

- Keep logs factual and minimal.
- Do not log secrets, credentials, or sensitive payloads.
- Treat browser console diagnostics as diagnostics, not as a complete acceptance record.

## Safe change checklist

- Update code and docs together when paths/behavior change.
- Run parse/tests for touched components.
- Validate release data before deployment.
- Keep a rollback path for every production change.
