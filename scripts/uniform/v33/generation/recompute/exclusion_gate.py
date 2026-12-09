"""Freeze and verify the twelve authorized v33 object exclusions.

Run with the existing scvi-env Python (pandas and pyarrow). Default verifies
the frozen inputs. --freeze writes them once. --candidate DATA TYPING SCIENCE
also checks the successor's registered objects, cell identities and membership
counts. This gate neither builds a release nor deploys one.
"""
import argparse
import csv
import hashlib
import io
import json
from collections import Counter
from pathlib import Path

import pandas as pd


import roots
HERE = roots.RUN
PREVIOUS = roots.KI67
PRIOR_DATA = PREVIOUS / "deployment/data-v33-ki67-384d2c5553bc"
PRIOR_TYPING = PREVIOUS / "typing"
PRIOR_SCIENCE = PREVIOUS / "deployment/scientific"
PRIOR_APP = PREVIOUS / "release/package/apps/v33-drilldown-legend-20261203"
SOURCE_SHA = {
    "app": "dd74a1a7b84c97816d57c3868194f58d8acff4dd0a47c1d580ce5e6e10779f25",
    "data": "381114e63323a41f480792887103a8bf3bb479a57cc785022c9331464cd94806",
    "typing": "384d2c5553bc7bed55b1d4d8b091f4329be408430773ecd4e4d73838e2d0a28c",
    "science": "1c7db9740b1a3dcaf94a110996c15b62502aaf9019fa7ba3c5c7a6e5a246a976",
    "review": "8a839b3e2071e7267dbdab839ded5fa63833cd9b43bdb2501e25ba8677364b3f",
}
OBJECT_CLASSES = {"Islet": "islets", "EndocrineCluster": "clusters", "EndocrineSingle": "singles"}
CELL_FIELDS = ["phenotype", "edge_adjusted_physical_eligible", "edge_adjusted_nucleus_eligible", "Ki67_pos"]
MACROPHAGES = {"Macrophage_LGALS3+", "Macrophage_LGALS3-"}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read_json(path):
    return json.loads(path.read_text())


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def artifact(root, manifest, name):
    record = manifest["artifacts"][name]
    path = root / record["relative_path"]
    require(sha(path) == record["sha256"], f"Checksum mismatch: {path}")
    return path


def object_inventory(root, donor):
    columns = ["donor", "object_id", "new_name", "new_class"]
    objects = pd.read_parquet(root / "objects" / f"{donor}.parquet", columns=columns)
    require((objects.donor == donor).all(), f"Object donor mismatch: {donor}")
    require(objects.new_class.isin(OBJECT_CLASSES).all() and objects.new_name.is_unique,
            f"Invalid class or repeated object name in {donor}")
    if "object_id" in objects:
        objects = objects.set_index("object_id", verify_integrity=True)
    require(objects.index.name == "object_id" and objects.index.is_unique and not objects.index.hasnans,
            f"Invalid final object UUID: {donor}")
    return objects[["new_name", "new_class"]]


def cell_inventory(root, donor, ready):
    path = root / "inventory" / f"{donor}.parquet"
    require(sha(path) == ready["inventory_sha256"][donor], f"Cell inventory checksum mismatch: {donor}")
    cells = pd.read_parquet(path, columns=["object_id", "donor", "assigned_core_uuid", *CELL_FIELDS])
    require((cells.donor == donor).all(), f"Cell donor mismatch: {donor}")
    if "object_id" in cells:
        cells = cells.set_index("object_id", verify_integrity=True)
    require(cells.index.name == "object_id" and cells.index.is_unique and not cells.index.hasnans,
            f"Invalid or duplicate cell UUID: {donor}")
    return cells


def build_inputs():
    known = {"app": PRIOR_APP / "MANIFEST.sha256", "data": PRIOR_DATA / "manifest.json",
             "typing": PRIOR_TYPING / "READY.json", "science": PRIOR_SCIENCE / "READY.json",
             "review": PRIOR_DATA / "macrophage_intra_reportability.csv"}
    for name, path in known.items():
        require(sha(path) == SOURCE_SHA[name], f"Unrecognized baseline {name}: {path}")
    manifest = read_json(known["data"])
    ready = read_json(known["typing"])
    info = read_json(artifact(PRIOR_DATA, manifest, "uniform_release"))
    require(info["typing_ready_sha256"] == SOURCE_SHA["typing"] and
            info["scientific_ready_sha256"] == SOURCE_SHA["science"], "Baseline data sources disagree")
    ledger = rows(artifact(PRIOR_DATA, manifest, "macrophage_intra_reportability"))
    selected = sorted((r for r in ledger if r["qc_measured_intra_macrophage_ratio"] and
                       float(r["qc_measured_intra_macrophage_ratio"]) == 1), key=lambda r: (r["donor"], r["object_uuid"]))
    require(len(selected) == len({r["object_uuid"] for r in selected}) == 12, "Expected twelve distinct clusters")
    lookup = {(r["case_id"], r["qupath_object_id"]): r["islet_key"]
              for r in rows(artifact(PRIOR_DATA, manifest, "islet_spatial_lookup"))}
    require(len(lookup) == 5023, "Unexpected baseline object lookup")
    targets, retained, donor_counts = [], {}, {}
    for donor in sorted(ready["donors"]):
        objects = object_inventory(PRIOR_SCIENCE, donor)
        cells = cell_inventory(PRIOR_TYPING, donor, ready)
        local = [r for r in selected if r["donor"] == donor]
        for r in local:
            uid, name = r["object_uuid"], r["object_name"]
            require(r["object_class"] == "EndocrineCluster" and objects.loc[uid].tolist() == [name, "EndocrineCluster"]
                    and lookup[(r["case_id"], uid)] == name and int(donor.split("_")[-1]) == int(r["case_id"]),
                    f"Review, donor, lookup or native object mismatch: {donor} {uid}")
            children = cells[cells.assigned_core_uuid.eq(uid)]
            physical = children[children.edge_adjusted_physical_eligible]
            require(len(physical) == int(r["qc_eligible_intra_cells"]) == int(r["qc_measured_intra_macrophages"])
                    and physical.phenotype.isin(MACROPHAGES).all(), f"Physical macrophage mismatch: {donor} {uid}")
            retained[uid] = {"all_assigned_cell_uuids": sorted(children.index),
                             "physical_macrophage_uuids": sorted(physical.index)}
            targets.append({"donor": donor, "case_id": r["case_id"], "object_uuid": uid, "object_name": name,
                            "object_class": r["object_class"], "assigned_outlines": len(children),
                            "physical_macrophages": len(physical)})
        surviving = objects.drop(index=[r["object_uuid"] for r in local])
        counts = surviving.new_class.value_counts()
        donor_counts[donor] = {label: int(counts.get(cls, 0)) for cls, label in OBJECT_CLASSES.items()}
        donor_counts[donor]["cell_outlines"] = len(cells)
    totals = {key: sum(c[key] for c in donor_counts.values()) for key in ("islets", "clusters", "singles", "cell_outlines")}
    require(len(donor_counts) == 20 and totals == dict(islets=1216, clusters=3795, singles=4738, cell_outlines=3525894),
            "Unexpected post-exclusion donor census")
    require(sum(r["assigned_outlines"] for r in targets) == 33 and sum(r["physical_macrophages"] for r in targets) == 19,
            "Unexpected affected cells")
    out = io.StringIO()
    writer = csv.DictWriter(out, fieldnames=list(targets[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(targets)
    roster = out.getvalue().encode()
    inputs = {"scope": "2026-12-04 owner-authorized object-only exclusions; pre-recompute inputs",
              "baseline_sha256": SOURCE_SHA, "retired_clusters_csv_sha256": hashlib.sha256(roster).hexdigest(),
              "donor_census_expected": donor_counts, "cohort_expected": {**totals, "all_objects": 9749,
                  "islets_and_clusters": 5011, "eligible_intra_memberships_islets_clusters": 124058,
                  "eligible_peri_memberships_islets_clusters": 225890, "all_memberships_including_singles": 393652},
              "retained_cells_by_retired_object": retained,
              "historical_checks_to_replace": [
                  "T1D_6533 Cluster_147 was already retired. The new T1D_6533 exclusions are Cluster_76 and Cluster_290; Aab_6090 Cluster_147 is distinct.",
                  "ND_6539 Cluster_64 is retired; verify the retained macrophage's Ki67 call in its new spatial context.",
                  "Reconstruct seven expanded neighboring peri regions. The prior zero-neighbor-change assertion does not apply."]}
    return targets, inputs, roster


def check_candidate(data, typing, science, targets, inputs):
    manifest = read_json(data / "manifest.json")
    info = read_json(artifact(data, manifest, "uniform_release"))
    require(str(manifest["schema_version"]) == "5" and info["objects"] == 5011 and info["donors"] == 20,
            "Expected post-exclusion schema-5 cohort with 5,011 islets and clusters from 20 donors")
    require(info["typing_ready_sha256"] == sha(typing / "READY.json") and
            info["scientific_ready_sha256"] == sha(science / "READY.json"), "Candidate generations disagree")
    new_ready, old_ready = read_json(typing / "READY.json"), read_json(PRIOR_TYPING / "READY.json")
    donors = set(inputs["donor_census_expected"])
    require(donors == set(new_ready["donors"]), "Candidate donor roster mismatch")
    retired = {r["object_uuid"] for r in targets}
    expected_lookup = {}
    expected_reportability = {}
    physical_regions = Counter()
    all_memberships = 0
    for donor in sorted(donors):
        uuids = [r["object_uuid"] for r in targets if r["donor"] == donor]
        old_objects = object_inventory(PRIOR_SCIENCE, donor)
        new_objects = object_inventory(science, donor)
        pd.testing.assert_frame_equal(old_objects.drop(uuids).sort_index(), new_objects.sort_index(), check_dtype=False)
        old = cell_inventory(PRIOR_TYPING, donor, old_ready)
        new = cell_inventory(typing, donor, new_ready)
        require(old.index.difference(new.index).empty and new.index.difference(old.index).empty,
                f"Cell UUIDs changed: {donor}")
        assigned = old.index[old.assigned_core_uuid.isin(uuids)]
        pd.testing.assert_frame_equal(old.loc[assigned, CELL_FIELDS], new.loc[assigned, CELL_FIELDS], check_dtype=False)
        require(not new.assigned_core_uuid.isin(retired).any(), f"Retired cell parent in {donor}")
        pairs = new_objects[new_objects.new_class != "EndocrineSingle"]
        case_id = str(int(donor.split("_")[-1]))
        for uid, row in new_objects.iterrows():
            expected_reportability[(case_id, uid)] = (row.new_name, row.new_class)
            if row.new_class != "EndocrineSingle":
                expected_lookup[(case_id, uid)] = (row.new_name, row.new_class)
        membership = pd.read_parquet(science / "memberships" / f"{donor}.parquet",
                                    columns=["donor", "cell_uuid", "endocrine_object_uuid", "region", "edge_adjusted_physical_eligible"])
        require((membership.donor == donor).all() and membership.endocrine_object_uuid.isin(new_objects.index).all()
                and membership.cell_uuid.isin(new.index).all(), f"Stale membership in {donor}")
        require(not membership.duplicated(["endocrine_object_uuid", "cell_uuid", "region"]).any(), f"Duplicate memberships: {donor}")
        all_memberships += len(membership)
        eligible = membership[membership.edge_adjusted_physical_eligible & membership.endocrine_object_uuid.isin(pairs.index)]
        physical_regions.update(eligible.region.value_counts().to_dict())
    require(all_memberships == 393652 and physical_regions == {"core": 124058, "peri": 225890},
            f"Post-exclusion membership mismatch: {all_memberships}, {physical_regions}")
    lookup = rows(artifact(data, manifest, "islet_spatial_lookup"))
    actual = {(r["case_id"], r["qupath_object_id"]): (r["islet_key"], r["object_class"]) for r in lookup}
    require(len(lookup) == len(actual) == 5011 and actual == expected_lookup, "Published lookup differs from successor anatomy")
    census = rows(artifact(data, manifest, "endocrine_objects_by_donor"))
    expected_census = {str(int(d.split("_")[-1])): tuple(c[k] for k in ("islets", "clusters", "singles"))
                       for d, c in inputs["donor_census_expected"].items()}
    actual_census = {r["case_id"]: tuple(int(r[k]) for k in ("islets", "clusters", "singles")) for r in census}
    require(len(census) == len(actual_census) == 20 and actual_census == expected_census, "Published donor census differs")
    ledger = rows(artifact(data, manifest, "macrophage_intra_reportability"))
    reported = {(r["case_id"], r["object_uuid"]): (r["object_name"], r["object_class"]) for r in ledger}
    require(len(ledger) == len(reported) == 9749 and reported == expected_reportability, "Stale macrophage reportability rows")
    expected_files = {f"{case}_{name}.csv" for (case, _), (name, _) in expected_lookup.items()}
    require(expected_files == {f.name for f in (data / "cells").glob("*.csv")}, "Stale/missing object data files")
    print("Successor passed the object-exclusion gate. Native/project, assay, graph, app and rollout verification remain separate.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--freeze", action="store_true", help="Create missing approved input files; existing files must match.")
    parser.add_argument("--candidate", nargs=3, type=Path, metavar=("DATA", "TYPING", "SCIENCE"))
    args = parser.parse_args()
    targets, inputs, roster = build_inputs()
    for name, expected in {"retired_clusters.csv": roster, "recompute_input.json": (json.dumps(inputs, indent=2) + "\n").encode()}.items():
        path = HERE / name
        if args.freeze and not path.exists():
            with path.open("xb") as out:
                out.write(expected)
        require(path.read_bytes() == expected, f"Frozen exclusion input mismatch: {path}")
    print("Verified exclusion inputs: 12 object UUIDs, 33 retained outlines, 19 physical macrophages, 20 donors.")
    if args.candidate:
        check_candidate(*args.candidate, targets, inputs)


if __name__ == "__main__":
    main()
