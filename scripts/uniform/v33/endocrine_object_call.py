"""Assign every v33 endocrine object its class from its QC-passing endocrine intra cells.

Owner rule, 2026-12-07 (see core_crosswalk.classify_object): count the object's intra whole
cells that pass cell QC and carry one of the four endocrine identities of the public label
vocabulary (Beta, Alpha, Delta, CHGA+ hormone-negative), before the edge inset. No such
cell: no class, kept as a record with disposition no_qc_endocrine_cell and left out of
every count. One cell: Single. Two or more: Islet at a core area of at least 962 µm²,
otherwise Cluster. No cell is retyped. A changed class gets a new name by the crosswalk
rule; UUIDs never change.

--rule served keeps every served class. The generation run with it must reproduce the
served data exactly, which shows that the generalised steps change nothing else.

Writes object_calls.parquet, object_call_changes.csv and object_calls.json to --out.
"""
import argparse
import hashlib
import json
from pathlib import Path

import pandas as pd

from core_crosswalk import NO_QC_ENDOCRINE_CELL, PREFIX, classify_object, rename_changed

SINGLE = "EndocrineSingle"
CLASSIFIED = "classified"
CELL_COLUMNS = ["assigned_core_uuid", "qc_typing_eligible", "phenotype"]
OBJECT_COLUMNS = ["new_class", "new_name", "core_area_um2"]


def sha256(path):
    with open(path, "rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def endocrine_labels(vocabulary):
    """The terminal labels the vocabulary files under the Endocrine broad class."""
    labels = [label for label, broad in vocabulary["terminal_to_broad"].items() if broad == "Endocrine"]
    if len(labels) != 4 or len(set(labels)) != 4:
        raise ValueError(f"Expected the four endocrine identities, found {labels}")
    return labels


def call_donor(tag, cells, objects, retired, labels, rule):
    """Return one row per retained object of a donor with its counts and final class."""
    if not cells.index.is_unique or not objects.index.is_unique:
        raise ValueError(f"{tag}: duplicate cell or object key")
    if not set(OBJECT_COLUMNS) <= set(objects.columns) or not set(CELL_COLUMNS) <= set(cells.columns):
        raise ValueError(f"{tag}: missing object or cell columns")
    retired = set(retired)
    unknown = retired - set(objects.index)
    if unknown:
        raise ValueError(f"{tag}: retired objects missing from the baseline: {sorted(unknown)}")
    kept = objects.loc[~objects.index.isin(retired)]
    core = cells.loc[cells.assigned_core_uuid.notna()]
    stray = set(core.assigned_core_uuid) - set(objects.index)
    if stray:
        raise ValueError(f"{tag}: cells assigned to unknown objects: {sorted(stray)[:3]}")
    core = core.loc[~core.assigned_core_uuid.isin(retired)]
    passed = core.qc_typing_eligible.astype("boolean").fillna(False).astype(bool)
    if core.loc[~passed, "phenotype"].isin(labels).any():
        raise ValueError(f"{tag}: a QC-failed cell carries an endocrine identity")
    qualifying = core.loc[passed & core.phenotype.isin(labels)]

    def per_object(frame):
        return frame.assigned_core_uuid.value_counts().reindex(kept.index, fill_value=0).astype("int64")

    rows = pd.DataFrame(index=kept.index)
    rows.index.name = "object_id"
    rows["donor"] = tag
    for column in ["old_class", "old_name"]:
        if column in kept:
            rows["native_" + column.split("_", 1)[1]] = kept[column].astype("string")
    rows["served_class"] = kept.new_class.astype("string")
    rows["served_name"] = kept.new_name.astype("string")
    rows["core_area_um2"] = kept.core_area_um2.astype(float)
    rows["core_cells_all"] = per_object(core)
    rows["core_cells_qc"] = per_object(core.loc[passed])
    rows["qc_endocrine_core_cells"] = per_object(qualifying)
    for label in labels:
        rows["qc_endocrine__" + label] = per_object(qualifying.loc[qualifying.phenotype.eq(label)])
    if rule == "served":
        final = rows.served_class.astype(object)
    elif rule == "qc-endocrine":
        final = pd.Series([classify_object(a, n) for a, n in zip(rows.core_area_um2, rows.qc_endocrine_core_cells)],
                          index=rows.index, dtype=object)
    else:
        raise ValueError(f"Unknown rule {rule}")
    rows["final_class"] = pd.array(final.where(final.notna(), None), dtype="string")
    rows["disposition"] = pd.array([CLASSIFIED if c is not None else NO_QC_ENDOCRINE_CELL for c in final], dtype="string")
    rows["class_changed"] = rows.final_class.notna() & rows.final_class.ne(rows.served_class)
    rows["class_changed"] = rows.class_changed.fillna(False).astype(bool)
    changed = [(tag, uid, cls) for uid, cls in rows.loc[rows.class_changed, "final_class"].items()]
    names = rename_changed([(tag, name) for name in objects.new_name], changed)
    rows["final_name"] = rows.served_name.copy()
    for (_, uid), name in names.items():
        rows.at[uid, "final_name"] = name
    rows.loc[rows.final_class.isna(), "final_name"] = pd.NA
    rows["renamed"] = rows.final_name.notna() & rows.final_name.ne(rows.served_name)
    rows["renamed"] = rows.renamed.fillna(False).astype(bool)
    check_calls(rows, labels, rule)
    return rows.reset_index()


def check_calls(rows, labels, rule):
    """Invariant: every final class agrees with the qualifying count and the core area."""
    per_type = rows[["qc_endocrine__" + label for label in labels]].sum(axis=1)
    if not per_type.eq(rows.qc_endocrine_core_cells).all():
        raise ValueError("Per-type counts do not add up to the qualifying count")
    if not (rows.qc_endocrine_core_cells.le(rows.core_cells_qc) & rows.core_cells_qc.le(rows.core_cells_all)).all():
        raise ValueError("Qualifying cells exceed QC-passing or assigned cells")
    if rule == "qc-endocrine":
        expected = [classify_object(a, n) for a, n in zip(rows.core_area_um2, rows.qc_endocrine_core_cells)]
        if [None if pd.isna(c) else c for c in rows.final_class] != expected:
            raise ValueError("A final class disagrees with its qualifying count and area")
    named = rows.loc[rows.final_class.notna()]
    if not all(name.rsplit("_", 1)[0] == PREFIX[cls] for name, cls in zip(named.final_name, named.final_class)):
        raise ValueError("A final name does not match its class")
    if named.final_name.duplicated().any():
        raise ValueError("Duplicate final name")
    if rows.loc[rows.final_class.isna(), "disposition"].ne(NO_QC_ENDOCRINE_CELL).any():
        raise ValueError("An object without a final class lacks its disposition")


def summarize(calls):
    matrix = pd.crosstab(calls.served_class, calls.final_class.fillna("none"))
    final = calls.final_class.fillna("none").value_counts()
    return dict(
        objects=len(calls), classified=int(calls.final_class.notna().sum()),
        no_qc_endocrine_cell=int(calls.final_class.isna().sum()),
        final_classes={k: int(final.get(k, 0)) for k in ["Islet", "EndocrineCluster", SINGLE, "none"]},
        class_changes=int(calls.class_changed.sum()), renamed=int(calls.renamed.sum()),
        served_to_final={s: {f: int(v) for f, v in row.items() if v} for s, row in matrix.iterrows()},
        singles_by_type={c.split("__", 1)[1]: int(calls.loc[calls.final_class.eq(SINGLE), c].sum())
                         for c in calls.columns if c.startswith("qc_endocrine__")})


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--inventory", type=Path, required=True, help="typing inventory directory, one parquet per donor")
    parser.add_argument("--objects", type=Path, required=True, help="object table directory, one parquet per donor")
    parser.add_argument("--roster", type=Path, required=True, help="retired_clusters.csv (donor, object_uuid)")
    parser.add_argument("--vocabulary", type=Path, required=True, help="app/shiny_app/config/v33_cell_labels.json")
    parser.add_argument("--rule", choices=["qc-endocrine", "served"], required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    if args.out.exists() and any(args.out.iterdir()):
        parser.error(f"{args.out} is not empty")
    labels = endocrine_labels(json.loads(args.vocabulary.read_text()))
    roster = pd.read_csv(args.roster, dtype=str)
    if roster.duplicated(["donor", "object_uuid"]).any():
        raise ValueError("Duplicate retirement")
    tags = sorted(p.stem for p in args.objects.glob("*.parquet"))
    if sorted(p.stem for p in args.inventory.glob("*.parquet")) != tags or not tags:
        raise ValueError("Inventory and object donors differ")
    if not set(roster.donor) <= set(tags):
        raise ValueError("Roster names an unknown donor")
    frames, inputs = [], {}
    for tag in tags:
        cells = pd.read_parquet(args.inventory / f"{tag}.parquet", columns=CELL_COLUMNS)
        objects = pd.read_parquet(args.objects / f"{tag}.parquet")
        retired = roster.loc[roster.donor.eq(tag), "object_uuid"]
        frames.append(call_donor(tag, cells, objects, retired, labels, args.rule))
        inputs[tag] = dict(inventory_sha256=sha256(args.inventory / f"{tag}.parquet"),
                           objects_sha256=sha256(args.objects / f"{tag}.parquet"))
    calls = pd.concat(frames, ignore_index=True)
    if calls.object_id.duplicated().any():
        raise ValueError("Object UUID repeated across donors")
    args.out.mkdir(parents=True, exist_ok=True)
    calls.to_parquet(args.out / "object_calls.parquet", index=False, compression="zstd")
    changes = calls.loc[calls.class_changed | calls.final_class.isna()]
    changes.to_csv(args.out / "object_call_changes.csv", index=False)
    receipt = dict(
        rule=args.rule, rule_text=classify_object.__doc__.strip() if args.rule == "qc-endocrine" else "served classes kept",
        endocrine_labels=labels, roster_sha256=sha256(args.roster), vocabulary_sha256=sha256(args.vocabulary),
        inputs=inputs, totals=summarize(calls),
        by_donor={tag: summarize(group) for tag, group in calls.groupby("donor")},
        outputs={name: sha256(args.out / name) for name in ["object_calls.parquet", "object_call_changes.csv"]})
    (args.out / "object_calls.json").write_text(json.dumps(receipt, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps(receipt["totals"], indent=1))


if __name__ == "__main__":
    main()
