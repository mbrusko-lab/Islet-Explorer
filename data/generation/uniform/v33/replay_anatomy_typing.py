"""Evaluate canonical v33 typing with revised anatomical evidence, by original cell UUID."""

import argparse
import json
import sys
from pathlib import Path

import pandas as pd


def replay(release, output, donor):
    methods = release / "restored-typing"
    sys.path.insert(0, str(methods))
    import current_identity as original

    # Reuse the dated run's marker measurements, pixel calibrations and image references.
    source = methods / "terminal-review/run"
    for key in (
        "cells",
        "cell_geojson",
        "qupath",
        "project_manifest.json",
        "typing/redsea",
        "typing/levels.csv",
        "typing/levels_differentiation.csv",
        "typing/canary_levels.csv",
        "typing/levels_selection.csv",
    ):
        dest = output / "typing-run" / key
        dest.parent.mkdir(exist_ok=True, parents=True)
        if not dest.is_symlink():
            try:
                dest.symlink_to(source / key)
            except FileExistsError:
                pass
        if dest.resolve() != (source / key).resolve():
            raise ValueError(dest)
    parent = output / "typing-run/typing/context"
    if not parent.is_symlink():
        try:
            parent.symlink_to(output / "typing/context")
        except FileExistsError:
            pass
    assert parent.resolve() == (output / "typing/context").resolve()
    original.ID.AC.read_validated = original.calibrated_coverage
    calls, _ = original.ID.classify_image(
        output / "typing-run", donor, review_revision=True
    )
    cols = [
        "label",
        "status",
        "compartment",
        "lineage",
        "excluded_reason",
        "confirmed",
        "named_by",
    ]
    calls = calls.set_index("object_id")[cols]
    prior = pd.read_parquet(
        methods / "terminal-review/native-identity" / (donor + ".parquet"),
        columns=["object_id", *cols],
    ).set_index("object_id")
    assert (
        prior.index.is_unique
        and calls.index.is_unique
        and prior.index.symmetric_difference(calls.index).empty
    )
    prior = prior.reindex(calls.index)
    changed = ~(calls.eq(prior) | (calls.isna() & prior.isna())).all(axis=1)
    delta = (
        prior.loc[changed]
        .add_prefix("previous_rule_")
        .join(calls.loc[changed].add_prefix("current_rule_"))
    )
    inv = pd.read_parquet(
        output / "inventory" / (donor + ".parquet"),
        columns=["phenotype", "disposition", "typing_route", "assigned_core_uuid"],
    )
    out = output / "typing-rule-replay"
    out.mkdir(exist_ok=True)
    delta.join(inv).to_parquet(out / (donor + ".parquet"), compression="zstd")
    stats = {
        "donor": donor,
        "eligible_cells": len(calls),
        "changed_rule_results": len(delta),
        "changed_rule_labels": int(
            (calls.label.fillna("") != prior.label.fillna("")).sum()
        ),
    }
    (out / (donor + ".json")).write_text(json.dumps(stats, indent=2) + "\n")
    print(stats, flush=True)


def check_replay(release, output):
    root = output / "typing-rule-replay"
    plan = sorted(pd.read_csv(release / "cohort-features/donor_counts.csv").donor)
    rows = []
    for donor in plan:
        prior = json.loads((root / (donor + ".json")).read_text())
        frame = pd.read_parquet(root / (donor + ".parquet"))
        touched = pd.read_parquet(
            output / "typing-impact" / (donor + ".parquet"), columns=["typing_route"]
        )
        assert frame.index.is_unique and frame.index.isin(touched.index).all()
        labels = frame.current_rule_label.fillna("").ne(
            frame.previous_rule_label.fillna("")
        )
        assert prior["changed_rule_labels"] == int(labels.sum()) and prior[
            "changed_rule_results"
        ] == len(frame)
        prior["changed_restored_labels"] = int(
            (labels & frame.typing_route.ne("prior_reviewed_call")).sum()
        )
        rows.append(prior)
    stats = pd.DataFrame(rows).set_index("donor")
    stats.to_csv(root / "donor_counts.csv")
    totals = stats.sum().astype(int).to_dict()
    (root / "verification.json").write_text(json.dumps(totals, indent=2) + "\n")
    return totals


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("donor")
    args = parser.parse_args()
    replay(args.release.resolve(), args.output.resolve(), args.donor)
