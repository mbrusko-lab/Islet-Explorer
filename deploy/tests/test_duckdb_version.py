#!/usr/bin/env python3
"""Exercise DuckDB pin resolution for current and historical split builds."""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path
import tempfile
import unittest


SPEC = importlib.util.spec_from_file_location(
    "duckdb_version", Path(__file__).resolve().parents[1] / "duckdb-version.py"
)
resolver = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(resolver)


class DuckDBVersion(unittest.TestCase):
    def test_current_lock_pin(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            (root / "deploy").mkdir()
            (root / "deploy/duckdb-lock.json").write_text(
                json.dumps({"current": {"package_version": "2.0.1"}})
            )
            self.assertEqual(resolver.expected_version(root), "2.0.1")

    def test_legacy_installer_pin(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            (root / "deploy").mkdir()
            (root / "deploy/install-production-r-deps.R").write_text(
                'expected <- c(destiny = "3.22.0", duckdb = "1.5.2")\n'
            )
            self.assertEqual(resolver.expected_version(root), "1.5.2")

    def test_ambiguous_or_malformed_pin_rejects(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            (root / "deploy").mkdir()
            installer = root / "deploy/install-production-r-deps.R"
            for contents in (
                'expected <- c(duckdb = "1.5.2", duckdb = "2.0.1")\n',
                'expected <- c(duckdb = "latest")\n',
            ):
                installer.write_text(contents)
                with self.subTest(contents=contents), self.assertRaises(ValueError):
                    resolver.expected_version(root)


if __name__ == "__main__":
    unittest.main()
