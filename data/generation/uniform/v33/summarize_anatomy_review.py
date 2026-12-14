"""Validate the reopened v33 anatomy and prepare the review and PubApp tables."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd


def write_frame(frame, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp")
    frame.to_parquet(tmp, compression="zstd")
    tmp.replace(path)


def check_donor(release, work, donor):
    tag = donor + ".parquet"
    sub = work / "endocrine" / donor
    readback = json.loads((sub / "native_readback.json").read_text())
    edge = json.loads((sub / "edge_cell_readback.json").read_text())
    stats = json.loads((sub / "summary.json").read_text())
    old_folder = release / "restored-typing"
    cells = pd.read_parquet(work / "inventory" / tag)
    old = pd.read_parquet(old_folder / "review/inventory" / tag)
    obj = pd.read_parquet(work / "objects" / tag)
    cross = pd.read_parquet(sub / "object_review.parquet")
    mem = pd.read_parquet(work / "memberships" / tag)
    assert edge["cells"] == len(cells) and edge["cores"] == len(obj)
    assert edge["edge_incomplete"] == int((~obj.corrected_core_complete).sum())
    assert stats["original_objects"] == len(cross)
    assert cells.index.is_unique and len(cells) == readback["cells"]
    assert obj.index.is_unique and set(obj.index) == set(cross.current_uuid)
    assert (
        len(obj)
        == readback["cores"]
        == stats["original_objects"] - stats["merged_fragments"]
    )
    assert obj.new_class.ne("EndocrineSingle").sum() == readback["bands"]
    assert old.drop(columns="assigned_core_uuid").equals(
        cells.loc[:, old.columns.drop("assigned_core_uuid")]
    )
    assert not mem.duplicated(["cell_uuid", "endocrine_object_uuid"]).any()
    assert mem.endocrine_object_uuid.isin(obj.index).all()
    core = mem.loc[mem.region.eq("core")].set_index("cell_uuid").endocrine_object_uuid
    assert core.index.is_unique and core.reindex(cells.index).fillna("").equals(
        cells.assigned_core_uuid.fillna("")
    )
    assert mem.core_complete.eq(
        mem.endocrine_object_uuid.map(obj.corrected_core_complete)
    ).all()
    for reg in ("core", "peri"):
        counts = mem.loc[
            mem.region.eq(reg) & mem.edge_adjusted_physical_eligible
        ].endocrine_object_uuid.value_counts()
        assert (
            counts.reindex(obj.index, fill_value=0)
            .eq(obj["physical_" + reg].fillna(0))
            .all()
        )
    assert not (obj.eligible_pair_current & ~obj.corrected_core_complete).any()
    old_context = pd.read_parquet(old_folder / "structure-context" / tag).loc[
        cells.index
    ]
    context = pd.read_parquet(work / "structure-context" / tag).loc[cells.index]
    assert len(readback["mask_sha256"]) == 5 and old_context.index.equals(context.index)
    diff = ~(old_context.eq(context) | (old_context.isna() & context.isna()))
    assert not diff.filter(like="nerve").any(axis=None)
    anatomy_changed = old.assigned_core_uuid.fillna("").ne(
        cells.assigned_core_uuid.fillna("")
    )
    source_ctx = pd.read_parquet(
        old_folder / "terminal-review/run/typing/context" / tag
    ).set_index("object_id")
    assert (
        source_ctx.index.is_unique
        and source_ctx.index.symmetric_difference(cells.index).empty
    )
    previous_class = source_ctx.endocrine_object_class.reindex(cells.index)
    current_class = cells.assigned_core_uuid.map(obj.new_class)
    class_changed = previous_class.fillna("").ne(current_class.fillna(""))
    changes = cells.loc[
        diff.any(axis=1) | anatomy_changed | class_changed,
        [
            "donor",
            "phenotype",
            "typing_route",
            "disposition",
            "assigned_core_uuid",
            "edge_adjusted_physical_eligible",
        ],
    ].copy()
    changes["previous_core_uuid"] = old.assigned_core_uuid.reindex(changes.index)
    changes["previous_core_class"] = previous_class.reindex(changes.index)
    changes["current_core_class"] = current_class.reindex(changes.index)
    changes = changes.join(old_context.add_prefix("previous_")).join(
        context.add_prefix("current_")
    )
    write_frame(changes, work / "typing-impact" / tag)
    # Keep the canonical typing inputs consumable by identity.classify_image.
    ctx = source_ctx
    parent = cells.assigned_core_uuid.reindex(ctx.index)
    ctx["endocrine_object_class"] = parent.map(obj.new_class)
    ctx["islet_num"] = parent.map(obj.new_name)
    ctx["endocrine_object_id"] = parent
    ctx["in_islet"] = parent.notna()
    ctx["object_context"] = "tissue"
    for key, name, suffix in [
        ("lymphatic", "Lymphatic", "lymphatic"),
        ("nerve", "Nerve", "nerve"),
        ("blood", "Blood vessel", "vessel"),
    ]:
        ctx["in_" + name] = context[key + "_centroid"]
        ctx["crossed_frac_" + suffix] = context[key + "_coverage_if_centered"].fillna(
            0.0
        )
        ctx.loc[ctx["in_" + name], "object_context"] = name
    ctx["context"] = ctx.object_context.where(~ctx.in_islet, "islet")
    write_frame(ctx.reset_index(), work / "typing/context" / tag)
    eligible = cells.loc[cells.edge_adjusted_physical_eligible]
    ct = dict(
        stats,
        current_objects=len(obj),
        edge_incomplete=int((~obj.corrected_core_complete).sum()),
        cells=len(cells),
        physical_cells=len(eligible),
        nuclear_cells=int(cells.edge_adjusted_nucleus_eligible.sum()),
        eligible_pairs=int(obj.eligible_pair_current.sum()),
        complete_peri20_pairs=int(obj.eligible_pair_complete_peri20.sum()),
        changed_structure_coverage=int(diff.any(axis=1).sum()),
        changed_centroid=int(diff.filter(like="centroid").any(axis=1).sum()),
        changed_core_class=int(class_changed.sum()),
        changed_core=int(anatomy_changed.sum()),
        affected_typing_inputs=len(changes),
        affected_restored=int(
            (
                ~changes.typing_route.isin(["geometry_excluded", "prior_reviewed_call"])
            ).sum()
        ),
    )
    return obj.reset_index(), ct, eligible.phenotype.value_counts().to_dict()


def summarize(release, work):
    donors = sorted(pd.read_csv(release / "cohort-features/donor_counts.csv").donor)
    bundle = release.parents[1] / "data/development/v33-pubapp-handoff"
    assert set(donors) == set(json.loads((bundle / "donor_inputs.json").read_text()))
    objects, census, types = [], [], []
    for donor in donors:
        obj, ct, count = check_donor(release, work, donor)
        objects.append(obj)
        census.append(ct)
        types.append(count)
    cohort = pd.concat(objects, ignore_index=True)
    # A class absent from the donor contributes zero on a measured region.
    for region in ["core", "peri"]:
        columns = [k for k in cohort if k.startswith(region + "_count__")]
        measured = cohort["physical_" + region].notna()
        cohort.loc[measured, columns] = cohort.loc[measured, columns].fillna(0)
        assert (
            cohort[columns].sum(axis=1).eq(cohort["physical_" + region].fillna(0)).all()
        )
    stats = pd.DataFrame(census).set_index("donor")
    frozen = json.loads(
        (release / "restored-typing/native_final_receipt.json").read_text()
    )
    assert (
        stats.cells.sum() == frozen["rows"]
        and stats.restored_cells.sum() == frozen["restored"]
    )
    assert (
        stats.physical_cells.sum() == frozen["spatial"]
        and stats.nuclear_cells.sum() == frozen["nuclear"]
    )
    out = work / "cohort-features"
    write_frame(cohort, out / "core_peri_by_object.parquet")
    counts = pd.DataFrame(types, index=stats.index).fillna(0).astype(int)
    assert counts.sum(axis=1).eq(stats.physical_cells).all()
    stats.join(counts).to_csv(out / "donor_counts.csv")
    pairs = cohort.loc[cohort.eligible_pair_current].copy()
    pairs["core_size"] = pd.cut(
        pairs.physical_core, [0, 1, 3, 9, np.inf], labels=["1", "2–3", "4–9", "10+"]
    )
    pairs.groupby(["new_class", "core_size"], observed=False).size().rename(
        "objects"
    ).to_csv(out / "eligible_objects_by_size.csv")
    totals = stats.sum().astype(int).to_dict()
    totals.update(donors=len(donors), native_masks_verified=5 * len(donors))
    (work / "verification.json").write_text(json.dumps(totals, indent=2) + "\n")
    print(json.dumps(totals), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("release", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    summarize(args.release.resolve(), args.output.resolve())
