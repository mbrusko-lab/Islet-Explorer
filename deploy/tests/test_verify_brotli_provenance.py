#!/usr/bin/env python3
"""Unit checks for DuckDB source provenance independent of an image build."""
import hashlib
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest


SPEC = importlib.util.spec_from_file_location(
    "verify_brotli", Path(__file__).resolve().parents[1] / "verify-brotli.py"
)
verifier = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(verifier)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


class DuckDBSourceProvenance(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.lock = self.root / "duckdb-lock.json"
        self.installer = self.root / "install-duckdb-source.R"
        self.receipt = self.root / "duckdb-source.json"
        self.library = self.root / "library"
        self.library.mkdir()
        self.installer.write_text("# pinned installer\n", encoding="utf-8")
        self.lock_value = {
            "schema": "islet.duckdb_source_lock/1",
            "cve": "CVE-2026-111497",
            "current": {
                "package": "duckdb",
                "package_version": "2.0.1",
                "source_url": "https://example.invalid/duckdb_2.0.1.tar.gz",
                "source_sha256": "a" * 64,
            },
        }
        self.lock.write_text(json.dumps(self.lock_value), encoding="utf-8")
        self.receipt_value = {
            "schema": "islet.duckdb_source/2",
            "cve": "CVE-2026-111497",
            "package": "duckdb",
            "package_version": "2.0.1",
            "result": "source_verified",
            "source_url": self.lock_value["current"]["source_url"],
            "source_sha256": self.lock_value["current"]["source_sha256"],
            "lock_sha256": sha256(self.lock),
            "installer_sha256": sha256(self.installer),
            "library": str(self.library),
        }
        self.receipt.write_text(json.dumps(self.receipt_value), encoding="utf-8")

    def tearDown(self):
        self.temp.cleanup()

    def test_matching_current_receipt_passes(self):
        errors = []
        result = verifier.verify_current_duckdb_source(
            self.receipt, self.lock, self.installer, "2.0.1", errors
        )
        self.assertEqual(result["result"], "pass")
        self.assertEqual(errors, [])

    def test_receipt_tamper_fails(self):
        self.receipt_value["source_sha256"] = "b" * 64
        self.receipt.write_text(json.dumps(self.receipt_value), encoding="utf-8")
        errors = []
        result = verifier.verify_current_duckdb_source(
            self.receipt, self.lock, self.installer, "2.0.1", errors
        )
        self.assertEqual(result["result"], "fail")
        self.assertTrue(any("source_sha256" in error for error in errors))

    def test_unknown_runtime_version_fails(self):
        errors = []
        result = verifier.verify_current_duckdb_source(
            self.receipt, self.lock, self.installer, "2.0.2", errors
        )
        self.assertEqual(result["result"], "fail")
        self.assertTrue(any("runtime version" in error for error in errors))

    def test_installer_clears_and_restores_source_bypasses(self):
        source = (
            Path(__file__).resolve().parents[1] / "install-duckdb-source.R"
        ).read_text(encoding="utf-8")
        variables = {
            "DUCKDB_R_PREBUILT_ARCHIVE": "old_prebuilt",
            "DUCKDB_R_USE_SYSTEM_LIB": "old_system_lib",
        }
        for name, saved in variables.items():
            self.assertIn(f'{saved} <- Sys.getenv("{name}"', source)
            self.assertIn(f'Sys.unsetenv("{name}")', source)
            self.assertIn(f"if (is.na({saved}))", source)
            self.assertIn(f"Sys.setenv({name} =", source)


if __name__ == "__main__":
    unittest.main()
