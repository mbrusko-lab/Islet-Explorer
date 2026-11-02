# PubApps container security remediation — 2026-11-02

## Host mitigation

The owner requested remediation of the UFRC container alert and then explicitly
directed: **stop dev**. `islet-explorer-dev.service` on `pubmaigan1.ufhpc` was
stopped and persistently masked on 2026-11-02. Production was already stopped;
`islet-explorer.service` was also masked to prevent its old image starting on
reboot. Neither service is authorized to restart as part of this remediation.

At 19:45:58 UTC both units were masked, `podman ps` showed no running containers,
and neither port 3838 nor 3839 had a listener. Production retains an earlier
`failed` status; that is historical state, not a running process. Evidence:
`tmp/security-remediation-20261102/host-mitigation.txt`.

The masks are in `/pubapps/maigan/.config/systemd/user/`, pointing to `/dev/null`.
The Quadlet files, application data, and release manifests were preserved.
Activation and rollback cannot restart these masked services. A future restart
requires explicitly lifting the applicable mask, a patched image with current
security evidence, and the usual release/data acceptance. Do not unmask a service
while it still references a vulnerable image.

## Findings

| Image | Evidence and disposition |
|---|---|
| Dev `sha256:517e969d2333744f609533b8f4a7fd217ce8a852fe30ef3551e0d805c2a0db00` | Node 24.22.2 and Ubuntu `libbrotli1` / `libbrotli-dev` 1.1.0-2ubuntu0.1 already contain the fixes. Pillow 13.0.0's wheel separately bundles Brotli 1.2.0, and DuckDB 1.5.2 statically bundles Brotli 1.1.0. The new library check rejects both copies. Dev is stopped and masked. |
| Alert's obsolete production `sha256:ae95fd238c72e0ec239942be0050ad72eb441bf34149218973edd41f5c7e9af9` | Current rescan: 1 Critical / 7 High matches, including Node 24.20.0, system Brotli, body-parser 2.3.0 and follow-redirects 1.16.1. It also contains the affected Pillow wheel. This historical release must not be used for rollback or restarted. |
| Last configured production `sha256:1065d532fe7bc57ca72eb7cbecd2557b5dc645195e22c4b09d0db8c0b41d6d5a` | The Quadlet actually selects `pubapps-2026-10-uniform-v10-perf2` (`0b55429`), not the older image in the alert. Production is stopped and masked. Its replacement preserves perf2's application code. |

Grype's refreshed database is built `2026-11-02T06:26:52Z`. Its rescan of the dev
SBOM still returns 0 High / 0 Critical because this SBOM does not identify
Pillow's bundled Brotli as a component. A clean package scan alone therefore
does not close CVE-2026-111497. No CVE suppression was added.

Upstream sources:

- [Ubuntu CVE-2026-111497](https://ubuntu.com/security/CVE-2026-111497): Noble's fixed package is 1.1.0-2ubuntu0.1.
- [Node's October security release](https://nodejs.org/en/blog/vulnerability/october-2026-security-releases): Node 24.22.1 contains the fix. Node 24.22.2 still reports bundled Brotli 1.2.0 despite carrying the backport.
- [Pillow's Brotli update](https://github.com/python-pillow/Pillow/pull/10340) and [source-build instructions](https://pillow.readthedocs.io/en/stable/installation/building-from-source.html): build the pinned Pillow release against patched system libraries instead of its affected prebuilt wheel. PyPI still lists Pillow 13.0.0 as latest at remediation time.
- [DuckDB issue 27660](https://github.com/duckdb/duckdb/issues/27660) and [proposed fix 27791](https://github.com/duckdb/duckdb/pull/27791): the vendored decoder remains unfixed, including upstream main/2.0.0 as reported there; the proposed port was still open at inspection. No unpublished vendor patch was deployed.

The pinned CRAN DuckDB 1.5.2 archive was downloaded and verified against the
existing SHA-256 `55f98a336513a94354f328791c8b94521b9f2e918a57d7e9fe6c0cb6b9a38db6`.
Its nested source archive identifies Brotli 1.1.0 and lacks the block-switch fix.
The actual installed `duckdb.so` was tested in an isolated, network-free process
with the upstream regression vector. It returned error **-9**, the vulnerable
behavior; the patched Ubuntu decoder returned **-17** for the same vector.
The bounded regression check is now part of the image gate. This establishes
why a package-only rebuild cannot yet be accepted as a complete remediation.

## Build changes and validation

`deploy/requirements-python.lock` now requires a source build of Pillow 13.0.0;
the Containerfile explicitly installs FreeType and zlib development headers and
bounds Pillow compilation to two workers. `deploy/verify-brotli.py` checks Ubuntu
and Node patch levels, rejects vendored Brotli libraries in the application venv,
and confirms Pillow links through FreeType to the package-managed decoder. It
also tests DuckDB's actual bundled decoder against the upstream regression.
`scan-image.sh` runs this check against the immutable image before the usual
Syft/Grype gate and hashes its JSON report in the attestation. Release manifest
generation verifies that report when present.

The image/evidence contract suite passes, including the new rejection path.
The real dev image fails the new gate on its vendored libraries, independently
of Grype. Shell syntax and diff checks pass.

Replacement builds were attempted in isolated, clean worktrees so the owner's
concurrent scientific changes could not enter the security images:

- Dev: branch `security/brotli-20261102`, commit `255ee8b`, based on deployed `c974946`.
- Production: branch `security/production-brotli-20261102`, commit `a120094`, based on last deployed `0b55429`, also incorporating the already-tested Node 24.22.2 and follow-redirects 1.16.2 pins.

Both builds were deliberately terminated after confirming DuckDB's remaining
vulnerability. No replacement image was exported, transferred, or activated.
The branches also retain the later DuckDB gate; the listed commits identify the
initial build attempts, not completed security releases. Logs, regression
results and scanner evidence are retained under `tmp/security-remediation-20261102/`.

The available Pillow mitigation is validated separately in a disposable
container; it does not fix DuckDB. Both services must remain shut down until a
complete patched image passes the augmented gate and release validation. The
current operational mitigation is **shutdown**, not a claim that either old
image has become vulnerability-free.

## Ticket reply (prepared, not sent)

> We have stopped `maigan/islet-explorer-dev` on `pubmaigan1.ufhpc` and
> persistently masked its service against automatic restart. Production
> `maigan/islet-explorer` remains stopped and its service is also masked.
> We verified that no containers are running and neither backend port is
> listening. The old production image will not be restarted or used for rollback.
>
> CVE-2026-111497 remains in libraries bundled with Pillow and DuckDB even though
> the dev image's Node and Ubuntu Brotli packages are patched. We have prepared
> the Pillow source-build mitigation and added a binary regression gate for
> DuckDB. A complete replacement has not yet passed validation, so both workloads
> remain shut down. Please record the immediate mitigation as shutdown; we will
> provide the replacement image IDs and scan evidence before resuming service.
