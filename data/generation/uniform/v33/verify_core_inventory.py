"""Verify a complete v33 object table against the approved QuPath export and reviewed successors.

The anatomy directory is the directory containing <donor>/object_review.parquet and
<donor>/native_cores.tsv.gz. Write the JSON receipt from stdout to an audit location.
"""
import argparse
import hashlib
import json
from pathlib import Path
from uuid import UUID

import pandas as pd


KEY = ["image", "object_id"]


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def keyed(rows, label):
    for field in KEY:
        if rows[field].isna().any() or rows[field].astype(str).str.strip().eq("").any():
            raise ValueError(f"{label} contains an empty {field}")
    for uid in rows.object_id.unique():
        UUID(uid)
    if rows.duplicated(KEY).any():
        raise ValueError(f"Duplicate donor/UUID in {label}")
    return rows.set_index(KEY).sort_index()


def same_keys(expected, actual, label):
    missing = expected.difference(actual)
    extra = actual.difference(expected)
    if len(missing) or len(extra):
        raise ValueError(f"{label}: missing {len(missing)} {missing[:3].tolist()}, "
                         f"extra {len(extra)} {extra[:3].tolist()}")


def classifier_coverage(outline_dir, successor_file, association_file, object_table):
    """Require a successor or an audited zero-cell association for each source."""
    source = []
    hashes = {}
    for path in sorted(outline_dir.glob("*.geojson")):
        hashes[path.stem] = digest(path)
        for feature in json.loads(path.read_text())["features"]:
            if not feature.get("geometry"):
                raise ValueError(f"Missing classifier polygon in {path}")
            source.append((path.stem, feature["id"]))
    if not source:
        raise ValueError(f"No classifier outlines found in {outline_dir}")
    source = keyed(pd.DataFrame(source, columns=KEY), "classifier outlines")
    crosswalk = pd.read_csv(successor_file, dtype=str, keep_default_na=False).rename(columns={"script1_uuid": "object_id"})
    crosswalk = keyed(crosswalk, "classifier successor crosswalk")
    same_keys(source.index, crosswalk.index, "Classifier crosswalk vs archived outlines")
    audit = pd.read_csv(association_file, dtype={"image": str, "script1_uuid": str}).rename(columns={"script1_uuid": "object_id"})
    audit = keyed(audit, "InstanSeg association audit")
    if len(audit.index.difference(source.index)):
        raise ValueError("InstanSeg association audit references an unknown source outline")
    counts = pd.to_numeric(audit.assigned_instanseg_cells, errors="raise")
    if (counts.dropna() < 0).any() or (counts.dropna() % 1 != 0).any():
        raise ValueError("Invalid InstanSeg whole-cell association count")
    no_cell = set(audit.index[counts.eq(0)])
    unverified = int(counts.isna().sum())
    current = keyed(pd.read_parquet(object_table, columns=KEY), "complete object table")
    links = set()
    leaked = set()
    lost = []
    for (donor, uid), value in crosswalk.linked_current_v33_uuids.items():
        if (donor, uid) in no_cell:
            if value or (donor, uid) in current.index:
                leaked.add((donor, uid))
            continue
        if not value:
            lost.append((donor, uid))
            continue
        successors = value.split(";")
        if len(set(successors)) != len(successors):
            raise ValueError(f"Duplicate successor for {donor} {uid}")
        for successor in successors:
            UUID(successor)
            links.add((donor, successor))
    actual = set(current.index)
    return {
        "status": "passed" if not lost and not leaked and not unverified and links == actual else "failed",
        "source_outlines": len(source), "source_sha256_by_donor": hashes,
        "successor_crosswalk_sha256": digest(successor_file),
        "instanseg_association_audit_sha256": digest(association_file),
        "audited_sources_without_assigned_instanseg_cells": len(no_cell),
        "zero_association_sources_present_or_linked_in_release": len(leaked),
        "unverified_instanseg_associations_in_audit": unverified,
        "unexplained_source_outlines_without_successor": len(lost),
        "current_objects_without_confirmed_source": len(actual - links),
        "successors_missing_from_current_inventory": len(links - actual),
        "source_outlines_without_successor_by_donor": pd.Series([d for d, _ in lost], dtype=str).value_counts().to_dict(),
    }


def verify(reviewed_cores, anatomy, object_table):
    receipt_path = reviewed_cores.with_suffix(".json")
    receipt = json.loads(receipt_path.read_text())
    approved_digest = digest(reviewed_cores)
    if approved_digest != receipt["sha256"]:
        raise ValueError("Approved QuPath export digest differs from its receipt")
    originals = keyed(pd.read_csv(reviewed_cores, sep="\t"), "approved QuPath export")
    donors = originals.index.unique("image")
    classes = originals.old_class.value_counts().to_dict()
    if (not len(originals) or len(originals) != receipt["rows"] or
            len(donors) != receipt["donors"] or classes != receipt["original_class_counts"]):
        raise ValueError("Approved QuPath export census differs from its receipt")

    decisions = []
    native = []
    retired = []
    lineage_hashes = {}
    for filename in ("object_review.parquet", "native_cores.tsv.gz", "retired.tsv"):
        found = pd.Index([p.parent.name for p in anatomy.glob(f"*/{filename}")])
        same_keys(donors, found, f"Donors in {filename}")
    for donor in donors:
        folder = anatomy / donor
        decision_path = folder / "object_review.parquet"
        native_path = folder / "native_cores.tsv.gz"
        retired_path = folder / "retired.tsv"
        decisions.append(pd.read_parquet(decision_path, columns=["object_id", "current_uuid"]).reset_index().assign(image=donor))
        native.append(pd.read_csv(native_path, sep="\t", usecols=["object_id", "old_name", "new_name", "new_class"]).assign(image=donor))
        retired.append(pd.read_csv(retired_path, sep="\t", usecols=["object_id", "current_uuid"]).assign(image=donor))
        lineage_hashes[donor] = [digest(decision_path), digest(native_path), digest(retired_path)]

    mapping = keyed(pd.concat(decisions), "successor crosswalk")
    same_keys(originals.index, mapping.index, "Successor crosswalk vs approved QuPath objects")
    surviving = mapping[mapping.current_uuid == mapping.index.get_level_values("object_id")].index
    targets = pd.MultiIndex.from_arrays([mapping.index.get_level_values("image"), mapping.current_uuid], names=KEY)
    same_keys(surviving, targets.unique(), "Every successor must be a surviving original in the same donor")
    retired_manifest = keyed(pd.concat(retired), "native retired core manifest")
    expected_retired = mapping.index.difference(surviving)
    same_keys(expected_retired, retired_manifest.index, "Native retired core manifest vs merged UUIDs")
    if not mapping.loc[expected_retired, "current_uuid"].eq(retired_manifest.current_uuid).all():
        raise ValueError("A retired core has a different successor in the native manifest")
    expected = keyed(pd.concat(native), "native core manifest")
    same_keys(surviving, expected.index, "Native core manifest vs reviewed successors")
    if not expected.old_name.equals(originals.loc[surviving, "old_name"]):
        raise ValueError("Original object name differs from the native core manifest")
    if expected[["new_name", "new_class"]].isna().any().any() or expected.reset_index().duplicated(["image", "new_name"]).any():
        raise ValueError("Missing native name/class or repeated name within donor")

    columns = ["image", "object_id", "new_name", "new_class", "core_known_endocrine", "eligible_pair_current"]
    table = keyed(pd.read_parquet(object_table, columns=columns), "complete object table")
    same_keys(surviving, table.index, "Complete object table vs reviewed successors")
    if not table[["new_name", "new_class"]].equals(expected[["new_name", "new_class"]]):
        raise ValueError("Object table name/class differs from the native core manifest")
    counts = table.core_known_endocrine
    if counts.isna().any() or (counts < 0).any() or (counts % 1 != 0).any():
        raise ValueError("Invalid named endocrine cell counts")
    zero = table[counts == 0]
    return {
        "status": "passed", "approved_qupath_export": str(reviewed_cores.resolve()),
        "approved_qupath_sha256": approved_digest, "reviewed_anatomy": str(anatomy.resolve()),
        "successor_and_native_input_digest": hashlib.sha256(json.dumps(lineage_hashes, sort_keys=True).encode()).hexdigest(),
        "complete_object_table": str(object_table.resolve()), "complete_object_table_sha256": digest(object_table),
        "donors": len(donors), "original_objects": len(originals), "original_by_class": classes,
        "merged_original_ids": len(originals) - len(surviving), "surviving_objects": len(table),
        "surviving_by_class": table.new_class.value_counts().to_dict(), "eligible_pairs": int(table.eligible_pair_current.sum()),
        "zero_named_endocrine_core": len(zero), "zero_named_endocrine_core_by_class": zero.new_class.value_counts().to_dict(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reviewed_cores", type=Path, help="approved reviewed_cores.tsv with its sibling .json receipt")
    parser.add_argument("anatomy", type=Path, help="owner-anatomy-review/endocrine")
    parser.add_argument("object_table", type=Path, help="complete core_peri_by_object.parquet including Singles")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--classifier-lineage", nargs=3, type=Path,
                      metavar=("SCRIPT1_OUTLINES", "SOURCE_TO_CURRENT_CSV", "INSTANSEG_ASSOCIATION_AUDIT"),
                      help="release check from the independently archived classifier outlines")
    mode.add_argument("--reviewed-stage-only", action="store_true", help="diagnose the post-fitting stages only")
    args = parser.parse_args()
    report = verify(args.reviewed_cores, args.anatomy, args.object_table)
    if args.classifier_lineage:
        coverage = classifier_coverage(*args.classifier_lineage, args.object_table)
        report["classifier_coverage"] = coverage
        report["status"] = coverage["status"]
    print(json.dumps(report, indent=2))
    raise SystemExit(0 if report["status"] == "passed" else 1)
