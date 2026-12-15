#!/usr/bin/env python3
"""Regression checks for consumers of pinned pre-redesign checkout paths."""
from __future__ import annotations

import importlib.util
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import types
import unittest
from unittest import mock


REPO = Path(__file__).resolve().parents[2]


def git(repo, *args):
    return subprocess.check_output(["git", "-C", str(repo), *args])


class HistoricalLayoutPaths(unittest.TestCase):
    def test_roots_resolver_accepts_exactly_one_layout(self):
        script = (
            REPO
            / "data/generation/uniform/v33/generation/roots.py"
        )
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            for name in ("run", "data", "work"):
                (root / name).mkdir()
            env = {
                "V33_RUN": str(root / "run"),
                "V33_DATA_CHECKOUT": str(root / "data"),
                "V33_WORK_CHECKOUT": str(root / "work"),
            }
            with mock.patch.dict(os.environ, env, clear=False):
                spec = importlib.util.spec_from_file_location("v33_roots", script)
                module = importlib.util.module_from_spec(spec)
                spec.loader.exec_module(module)

            checkout = root / "checkout"
            (checkout / "app/shiny_app/config").mkdir(parents=True)
            old = checkout / "app/shiny_app/config/v33_cell_labels.json"
            old.write_text("{}")
            chosen = module.checkout_path(
                checkout,
                "pubapp/config/v33_cell_labels.json",
                "app/shiny_app/config/v33_cell_labels.json",
            )
            self.assertEqual(chosen, old)

            (checkout / "pubapp/config").mkdir(parents=True)
            (checkout / "pubapp/config/v33_cell_labels.json").write_text("{}")
            with self.assertRaises(FileNotFoundError):
                module.checkout_path(
                    checkout,
                    "pubapp/config/v33_cell_labels.json",
                    "app/shiny_app/config/v33_cell_labels.json",
                )

    def test_pinned_validator_blob_resolves_flat_and_legacy_commits(self):
        path = REPO / "data/generation/compose_release_parity.py"
        spec = importlib.util.spec_from_file_location("compose_release_parity", path)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        with tempfile.TemporaryDirectory() as temporary:
            repo = Path(temporary)
            subprocess.run(["git", "init", "-q", str(repo)], check=True)

            def commit(relative, content, message):
                target = repo / relative
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_text(content)
                subprocess.run(["git", "-C", str(repo), "add", "."], check=True)
                subprocess.run(
                    [
                        "git",
                        "-C",
                        str(repo),
                        "-c",
                        "user.name=Test",
                        "-c",
                        "user.email=test@example.invalid",
                        "commit",
                        "-qm",
                        message,
                    ],
                    check=True,
                )
                return git(repo, "rev-parse", "HEAD").decode().strip()

            legacy = commit(
                "scripts/verify_release_parity.R", "# legacy\n", "legacy"
            )
            self.assertEqual(
                module.pinned_validator_blob(repo, legacy), b"# legacy\n"
            )

            (repo / "scripts/verify_release_parity.R").unlink()
            flat = commit(
                "data/generation/verify_release_parity.R", "# flat\n", "flat"
            )
            self.assertEqual(module.pinned_validator_blob(repo, flat), b"# flat\n")

    def test_pseudotime_and_workbook_mounts_match_flat_or_legacy_source(self):
        root = REPO / "data/generation/uniform/v33/generation"
        run_fits = (root / "pseudotime/run_fits.sh").read_text()
        workbook = (root / "recompute/scripts/run_workbook_pinned.sh").read_text()
        self.assertIn("/scripts/fit.py", run_fits)
        self.assertNotIn("/data/generation/fit.py", run_fits)
        self.assertIn('"$n/app-source/pubapp/python"', workbook)
        self.assertIn('"$n/app-source/app/shiny_app/python"', workbook)
        compile_source = (
            root / "ki67_deployment/compile_cohort.py"
        ).read_text()
        assays_source = (
            root / "ki67_deployment/prepare_assays.py"
        ).read_text()
        self.assertIn("roots.checkout_path(APP", compile_source)
        self.assertIn("import roots", compile_source)
        self.assertIn("roots.checkout_path(\n    CODE", assays_source)
        self.assertIn("'scripts/uniform'", compile_source)
        self.assertIn("'scripts/uniform'", assays_source)

    def test_compile_cohort_executes_legacy_source_resolution(self):
        generation = (
            REPO / "data/generation/uniform/v33/generation"
        )
        path = generation / "ki67_deployment/compile_cohort.py"
        previous_roots = sys.modules.pop("roots", None)

        class ResolvedLegacyPath(Exception):
            pass

        def fake_spec(name, filename, *args, **kwargs):
            if name == "v33_candidate_trajectory_overlaps":
                self.assertEqual(
                    Path(filename),
                    old_app / "scripts/uniform/build_trajectory_overlap_inputs.py",
                )
                raise ResolvedLegacyPath
            raise AssertionError(f"Unexpected module load: {name}: {filename}")

        try:
            with tempfile.TemporaryDirectory() as temporary:
                root = Path(temporary)
                for name in ("run", "data", "work"):
                    (root / name).mkdir()
                old_app = root / "ki67/release/app-src"
                overlap = (
                    old_app
                    / "scripts/uniform/build_trajectory_overlap_inputs.py"
                )
                overlap.parent.mkdir(parents=True)
                overlap.write_text("# pinned legacy producer\n")

                assembly = types.ModuleType("assemble_pubapp_sources")
                assembly.OUT = root / "ki67/deployment"
                for name in (
                    "SCI",
                    "STAGE",
                    "HOME",
                    "META",
                    "PROJECT",
                    "SUMMARY",
                    "MACRO",
                    "a",
                    "ENDO",
                    "IMMUNE",
                    "prepare_cohort",
                ):
                    setattr(assembly, name, root / name)

                stubs = {
                    "anndata": types.ModuleType("anndata"),
                    "numpy": types.ModuleType("numpy"),
                    "pandas": types.ModuleType("pandas"),
                    "assemble_pubapp_sources": assembly,
                    "build_scientific_inputs": types.SimpleNamespace(
                        digest=lambda value: value, RETIREMENTS={}
                    ),
                    "public_vocabulary": types.SimpleNamespace(
                        CONTRACT=Path("contract"), verified_labels=lambda value: value
                    ),
                    "final_state_guard": types.SimpleNamespace(
                        final_state=lambda *args: None
                    ),
                    "app_phenotype_rules": types.SimpleNamespace(
                        write_rules=lambda *args: None
                    ),
                    "verified_reference_tables": types.SimpleNamespace(
                        rules_entry=lambda *args: None
                    ),
                    "single_object_census": types.SimpleNamespace(
                        current_table_file=lambda *args: None,
                        manifest_entry=lambda *args: None,
                    ),
                }
                env = {
                    "V33_RUN": str(root / "run"),
                    "V33_DATA_CHECKOUT": str(root / "data"),
                    "V33_WORK_CHECKOUT": str(root / "work"),
                }
                with (
                    mock.patch.dict(os.environ, env, clear=False),
                    mock.patch.dict(sys.modules, stubs, clear=False),
                    mock.patch.object(
                        sys,
                        "path",
                        [str(generation), *(str(item) for item in sys.path)],
                    ),
                    mock.patch(
                        "importlib.util.spec_from_file_location",
                        side_effect=fake_spec,
                    ),
                ):
                    source = {
                        "__file__": str(path),
                        "__name__": "compile_cohort_layout_probe",
                    }
                    with self.assertRaises(ResolvedLegacyPath):
                        exec(
                            compile(path.read_text(), str(path), "exec"),
                            source,
                        )
        finally:
            sys.modules.pop("roots", None)
            if previous_roots is not None:
                sys.modules["roots"] = previous_roots


if __name__ == "__main__":
    unittest.main()
