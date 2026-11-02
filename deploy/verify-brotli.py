#!/usr/bin/env python3
"""Check the image's Brotli copies, including Pillow libraries absent from Syft.

Run with the image's application Python. This gate deliberately requires our
source-built Pillow/system FreeType layout, not a wheel's vendored libraries.
Ubuntu backports and Node's patched release retain older Brotli version strings;
check their distributor package versions instead of rejecting those strings.
"""

import json
import pathlib
import re
import subprocess
import sys


def command(*args):
    return subprocess.check_output(args, text=True).strip()


def verify():
    report = {"cve": "CVE-2026-111497", "result": "fail", "errors": []}
    errors = report["errors"]
    os_release = pathlib.Path("/etc/os-release").read_text()
    if 'VERSION_ID="24.04"' not in os_release or '\nID=ubuntu\n' not in os_release:
        errors.append("Review Brotli's fixed package version for this base OS.")
    packages = {}
    for package in ("libbrotli1", "libbrotli-dev"):
        version = command("dpkg-query", "-W", "-f=${Version}", package)
        packages[package] = version
        if subprocess.call(["dpkg", "--compare-versions", version, "ge", "1.1.0-2ubuntu0.1"]):
            errors.append(f"{package} {version} predates Ubuntu's Brotli fix.")
    report["ubuntu_packages"] = packages

    node = json.loads(command("/opt/shiny-server/ext/node/bin/node", "-p", "JSON.stringify(process.versions)"))
    report["node"] = {key: node[key] for key in ("node", "brotli")}
    version = tuple(map(int, node["node"].split(".")))
    minimum = {22: (22, 23, 4), 24: (24, 22, 1), 26: (26, 12, 1)}.get(version[0])
    if minimum is None or version < minimum:
        errors.append(f"Node {node['node']} is not a verified patched release.")

    from PIL import __version__ as pillow_version, _imagingft

    report["pillow_version"] = pillow_version
    vendored = sorted(str(p) for p in pathlib.Path(sys.prefix).rglob("*brotli*") if ".so" in p.name or p.suffix == ".a")
    report["vendored_brotli"] = vendored
    if vendored:
        errors.append("Application Python contains a vendored Brotli library; rebuild Pillow from source.")
    linkage = command("ldd", _imagingft.__file__)
    report["pillow_freetype_linkage"] = linkage.splitlines()
    managed = {pathlib.Path(p).resolve() for p in command("dpkg-query", "-L", "libbrotli1").splitlines()}
    decoders = re.findall(r"libbrotlidec[^\s]* => (\S+)", linkage)
    if len(decoders) != 1 or pathlib.Path(decoders[0]).resolve() not in managed:
        errors.append("Pillow must link transitively to the Ubuntu-managed Brotli decoder.")
    if "not found" in linkage:
        errors.append("Pillow has an unresolved shared-library dependency.")
    if not errors:
        report["result"] = "pass"
    return report


if __name__ == "__main__":
    try:
        result = verify()
    except Exception as exc:
        result = {"cve": "CVE-2026-111497", "result": "fail", "errors": [str(exc)]}
    print(json.dumps(result, indent=2))
    sys.exit(0 if result["result"] == "pass" else 1)
