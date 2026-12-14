# Deployment code

This directory contains deployment code and configuration (container build, release tooling, runtime config, verification scripts).

Use the admin documentation for operator-facing instructions:

- [Deployment guide](../docs/admin/deployment.md)
- [Maintenance](../docs/admin/maintenance.md)

Key entry points in this directory:
- `build-image.sh` — build runtime image
- `release-artifacts.py` — package/assemble/verify split releases
- `activate-release.sh` / `rollback-release.sh` — activate or roll back a release
- `verify-deployment.sh` / `verify-release.sh` — deployment and release checks
