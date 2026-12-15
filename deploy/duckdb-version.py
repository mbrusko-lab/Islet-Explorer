#!/usr/bin/env python3
"""Resolve the DuckDB runtime pin from an exported repository revision."""
from __future__ import annotations

import json
from pathlib import Path
import re
import sys


VERSION = re.compile(r"[0-9]+\.[0-9]+\.[0-9]+")
INSTALLER_PIN = re.compile(r"\bduckdb\s*=\s*[\"']([^\"']+)[\"']")


def expected_version(root: Path) -> str:
    lock_path = root / "deploy/duckdb-lock.json"
    if lock_path.is_file():
        lock = json.loads(lock_path.read_text(encoding="utf-8"))
        current = lock.get("current")
        if not isinstance(current, dict):
            raise ValueError("DuckDB lock is missing current")
        version = current.get("package_version")
    else:
        installer = (root / "deploy/install-production-r-deps.R").read_text(
            encoding="utf-8"
        )
        matches = INSTALLER_PIN.findall(installer)
        if len(matches) != 1:
            raise ValueError("Legacy DuckDB installer pin is missing or ambiguous")
        version = matches[0]
    if not isinstance(version, str) or VERSION.fullmatch(version) is None:
        raise ValueError("DuckDB pin is not a three-component version")
    return version


def main() -> int:
    if len(sys.argv) != 2:
        print("Usage: duckdb-version.py EXPORTED_REPOSITORY", file=sys.stderr)
        return 64
    try:
        print(expected_version(Path(sys.argv[1])))
    except (OSError, ValueError, json.JSONDecodeError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 65
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
