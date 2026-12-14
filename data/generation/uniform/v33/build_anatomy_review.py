"""Rebuild the current v33 owner review in a separate output directory."""

import argparse
import importlib.util
import json
import shutil
from pathlib import Path

from anatomy_memberships import reconcile
from approved_pdpn import qupath
from build_vascular_review import build
from check_split_islets import run as check_split_islets
from recheck_endocrine import analyze
from render_anatomy_fields import render
from replay_anatomy_typing import check_replay, replay
from summarize_anatomy_review import summarize
from vascular_review import REVIEWED


def prepare_project(source, dest):
    dest.mkdir(parents=True)
    raw = json.loads((source / "project.qpproj").read_text())
    raw["uri"] = (dest / "project.qpproj").as_uri()
    for sub in ["classifiers", "resources"]:
        shutil.copytree(source / sub, dest / sub)
    for entry in raw["images"]:
        data = Path("data") / str(entry["entryID"])
        (dest / data).mkdir(parents=True)
        for name in ["server.json", "thumbnail.jpg"]:
            if (source / data / name).exists():
                shutil.copy2(source / data / name, dest / data / name)
    (dest / "project.qpproj").write_text(json.dumps(raw, indent=2) + "\n")
    return [e["imageName"] for e in raw["images"]]


def rebuild(release, archive, work, executable):
    if work.exists() and any(work.iterdir()):
        raise ValueError(f"Rebuild destination contains files: {work}")
    work.mkdir(parents=True, exist_ok=True)
    source = release / "restored-typing"
    bundle = release.parents[1] / "data/development/v33-pubapp-handoff"
    native = work / "qupath"
    donors = prepare_project(source / "review/qupath", native)
    # Use the dated release's exact cell-centroid and contour coverage convention.
    module = importlib.util.spec_from_file_location(
        "native_context", source / "native_context.py"
    )
    coverage = importlib.util.module_from_spec(module)
    module.loader.exec_module(coverage)
    coverage.HERE = coverage.BUNDLE = work
    (work / "contours").symlink_to(source / "contours")
    (work / "structure-context").mkdir()
    for donor in sorted(donors):
        (work / "native_masks" / donor).mkdir(parents=True)
        if donor in REVIEWED:
            build(bundle, work / "vascular", donor)
        for baseline in (bundle / "native_masks" / donor).glob("*.tif"):
            replacement = work / "vascular" / donor / baseline.name
            (work / "native_masks" / donor / baseline.name).symlink_to(
                replacement if replacement.exists() else baseline
            )
        if donor in REVIEWED:
            coverage.measure(donor)
        else:
            (work / "structure-context" / (donor + ".parquet")).symlink_to(
                source / "structure-context" / (donor + ".parquet")
            )
        folder = work / "endocrine" / donor
        analyze(release, archive, donor, folder)
        reconcile(release, work, donor)
        qupath(
            executable,
            Path(__file__).with_name("save_anatomy_review.groovy"),
            [
                source / "review/qupath/project.qpproj",
                native / "project.qpproj",
                work,
                bundle,
                donor,
            ],
            folder / "qupath.log",
        )
        qupath(
            executable,
            Path(__file__).with_name("verify_anatomy_hierarchy.groovy"),
            [
                source / "review/qupath/project.qpproj",
                native / "project.qpproj",
                work,
                donor,
            ],
            folder / "edge_cell_readback.log",
        )
    summarize(release, work)
    check_split_islets(release, work, archive, work / "split-islet-audit", workers=3)
    render(release, work)
    for donor in donors:
        replay(release, work, donor)
    check_replay(release, work)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("release", type=Path)
    p.add_argument("archive", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--qupath", type=Path, default=Path.home() / "QuPath/bin/QuPath")
    args = p.parse_args()
    rebuild(
        args.release.resolve(),
        args.archive.resolve(),
        args.output.resolve(),
        args.qupath,
    )
