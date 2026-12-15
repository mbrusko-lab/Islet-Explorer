#!/usr/bin/env python3
"""Guard the canonical repository layout after the 2026 file migration."""
from __future__ import annotations

import json
from pathlib import Path
import re
import subprocess
import unittest


REPO = Path(__file__).resolve().parents[2]
SKIPPED_PARTS = {".git", "node_modules", "__pycache__", "output"}
MARKDOWN_LINK = re.compile(r"(?<!!)\[[^\]]*\]\(([^)]+)\)")


class RepositoryLayout(unittest.TestCase):
    def test_canonical_roots_exist_and_legacy_roots_do_not(self):
        required = [
            "pubapp/app.R",
            "pubapp/R",
            "pubapp/python",
            "pubapp/tests",
            "data/generation/build_release_data.R",
            "data/generation/uniform/v33/generation/run_generation.sh",
            "data/metadata/DATA_PROVENANCE.md",
            "notebook/README.md",
            "notebook/build_notebooks.py",
            "notebook/app_reference",
            "notebook/src",
        ]
        for relative in required:
            with self.subTest(path=relative):
                self.assertTrue((REPO / relative).exists(), relative)
        for relative in ("app", "scripts", "pubapp/shiny", "notebook/analysis/pubapp-validation"):
            with self.subTest(path=relative):
                self.assertFalse((REPO / relative).exists(), relative)

    def test_data_source_additions_are_trackable(self):
        trackable = (
            "data/generation/new-source.py",
            "data/generation/uniform/new-source.py",
            "data/metadata/new-input.csv",
        )
        generated = (
            "data/private/input.h5ad",
            "data/generation/tools/tool.jar",
            "output/result.csv",
            "notebook/app_reference/out/generated.csv",
        )
        for relative in trackable:
            result = subprocess.run(
                ["git", "-C", str(REPO), "check-ignore", "-q", "--no-index", relative],
                check=False,
            )
            with self.subTest(path=relative):
                self.assertNotEqual(result.returncode, 0, relative)
        for relative in generated:
            result = subprocess.run(
                ["git", "-C", str(REPO), "check-ignore", "-q", "--no-index", relative],
                check=False,
            )
            with self.subTest(path=relative):
                self.assertEqual(result.returncode, 0, relative)

    def test_flat_notebook_commands_and_release_resolver(self):
        readme = (REPO / "notebook/README.md").read_text(encoding="utf-8")
        common = (REPO / "notebook/pubapp_common.py").read_text(encoding="utf-8")
        environment = (REPO / "notebook/environment.yml").read_text(encoding="utf-8")
        for path in ("notebook/environment.yml", "cd notebook", "cd notebook/app_reference"):
            self.assertIn(path, readme)
        self.assertNotIn("notebook/analysis/pubapp-validation", readme)
        self.assertIn("APP_DIR / 'pubapp'", common)
        self.assertIn("APP_DIR / 'app' / 'shiny_app'", common)
        self.assertIn("conda env create -f notebook/environment.yml", environment)

    def test_flat_release_and_ci_roots(self):
        package = (REPO / "deploy/release-artifacts.py").read_text(encoding="utf-8")
        workflow = (REPO / ".github/workflows/shiny-app-ci.yml").read_text(encoding="utf-8")
        self.assertIn('"pubapp",\n                  "data/generation/verify_release_data.R"', package)
        self.assertIn("Rscript pubapp/tests/parse_check.R", workflow)
        self.assertIn('Path("data/generation")', workflow)
        self.assertNotIn('Path("scripts")', workflow)
        self.assertNotIn('list.files("scripts"', workflow)
        lint_source = (REPO / "deploy/lint-runtime-r.R").read_text(encoding="utf-8")
        self.assertIn('runtime_root <- "pubapp"', lint_source)
        layout = (REPO / "deploy/release-layout.sh").read_text(encoding="utf-8")
        self.assertIn('APP_BUNDLE_DIR', layout)
        self.assertIn('APP_LAYOUT) app_layout=', layout)
        self.assertIn('app_validator_container=/srv/islet-explorer/app-bundle', layout)
        verifier = (REPO / "deploy/verify-deployment.sh").read_text(encoding="utf-8")
        self.assertIn('test -r "${LOCAL_IMAGE_ROOT}"', verifier)
        self.assertNotIn(
            "test -r /srv/islet-explorer/pubapp/www/local_images", verifier
        )

    def test_pyright_includes_generation_code(self):
        config = json.loads((REPO / "pyrightconfig.json").read_text(encoding="utf-8"))
        self.assertIn("data/generation", config["include"])
        self.assertNotIn("data", config["exclude"])

    def test_generation_root_depth_contracts(self):
        python_roots = {
            "data/generation/audit_phenotype_rule_replay.py": "parents[2]",
            "data/generation/uniform/public_cell_labels.py": "parents[3]",
            "data/generation/uniform/v33/generation/roots.py": "CODE.parents[4]",
            "data/generation/hpg/gate_dump.py": "parents[3]",
        }
        for relative, expression in python_roots.items():
            with self.subTest(path=relative):
                self.assertIn(expression, (REPO / relative).read_text(encoding="utf-8"))
        shell_roots = {
            "data/generation/clear_shiny_cache.sh": '")/../.."',
            "data/generation/uniform/v33/generation/run_generation.sh": "$here/../../../../..",
            "data/generation/uniform/v33/generation/pseudotime/run_pseudotime.sh": "$here/../../../../../..",
            "data/generation/uniform/v33/generation/recompute/scripts/scientific/recompute.sh": "$scripts_dir/../../../../../../../..",
        }
        for relative, expression in shell_roots.items():
            with self.subTest(path=relative):
                self.assertIn(expression, (REPO / relative).read_text(encoding="utf-8"))
        for relative in (
            "data/generation/build_release_data.R",
            "data/generation/verify_release_data.R",
            "data/generation/verify_release_parity.R",
        ):
            source = (REPO / relative).read_text(encoding="utf-8")
            with self.subTest(path=relative):
                self.assertIn("dirname(dirname(dirname(", source)
                self.assertIn("pubapp", source)
                self.assertNotIn("app/shiny_app", source)

    def test_first_party_markdown_links_resolve(self):
        problems = []
        for path in REPO.rglob("*.md"):
            relative = path.relative_to(REPO)
            if "data" in relative.parts and "development" in relative.parts:
                continue
            if any(part in SKIPPED_PARTS for part in relative.parts):
                continue
            for line_number, line in enumerate(
                path.read_text(encoding="utf-8").splitlines(), start=1
            ):
                for match in MARKDOWN_LINK.finditer(line):
                    raw = match.group(1).strip()
                    target = raw.split()[0].strip("<>")
                    if not target or target.startswith(
                        ("#", "http://", "https://", "mailto:")
                    ):
                        continue
                    target = target.split("#", 1)[0].split("?", 1)[0]
                    if not target:
                        continue
                    resolved = (path.parent / target).resolve()
                    try:
                        resolved.relative_to(REPO.resolve())
                    except ValueError:
                        problems.append(f"{relative}:{line_number}: outside repository: {raw}")
                        continue
                    if not resolved.exists():
                        problems.append(f"{relative}:{line_number}: missing: {raw}")
        self.assertEqual(problems, [])

    def test_deployment_example_uses_an_unbaselined_runtime_change(self):
        deployment = (
            REPO / "docs/admin/deployment.md"
        ).read_text(encoding="utf-8")
        example = deployment.split("python3 deploy/release-artifacts.py assemble", 1)[1]
        example = example.split("python3 deploy/release-artifacts.py verify", 1)[0]
        self.assertIn("--change-kind runtime", example)
        self.assertNotIn("--change-kind app", example)
        self.assertNotIn("--base-release", example)


if __name__ == "__main__":
    unittest.main()
