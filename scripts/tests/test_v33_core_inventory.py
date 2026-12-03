import json
import sys
from pathlib import Path
from uuid import UUID

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "uniform" / "v33"))
from verify_core_inventory import classifier_coverage, digest, verify


def test_classifier_coverage_rejects_loss_before_approved_snapshot(tmp_path):
    source = tmp_path / "outlines"
    source.mkdir()
    ids = [str(UUID(int=i)) for i in range(1, 6)]
    polygon = {"type": "Polygon", "coordinates": [[[0, 0], [1, 0], [0, 1], [0, 0]]]}
    (source / "D.geojson").write_text(json.dumps({
        "features": [{"id": uid, "geometry": polygon} for uid in ids[:2]]
    }))
    current = tmp_path / "objects.parquet"
    pd.DataFrame({"image": "D", "object_id": ids[2:]}).to_parquet(current)
    crosswalk = pd.DataFrame({"image": "D", "script1_uuid": ids[:2],
                              "linked_current_v33_uuids": [";".join(ids[2:4]), ids[4]]})
    csv = tmp_path / "links.csv"
    crosswalk.to_csv(csv, index=False)
    audit = tmp_path / "instanseg.csv"
    columns = ["image", "script1_uuid", "assigned_instanseg_cells"]
    pd.DataFrame(columns=columns).to_csv(audit, index=False)
    assert classifier_coverage(source, csv, audit, current)["status"] == "passed"
    crosswalk.loc[1, "linked_current_v33_uuids"] = ""
    crosswalk.to_csv(csv, index=False)
    failure = classifier_coverage(source, csv, audit, current)
    assert failure["status"] == "failed"
    assert failure["unexplained_source_outlines_without_successor"] == 1
    assert failure["current_objects_without_confirmed_source"] == 1
    pd.DataFrame([["D", ids[1], 0]], columns=columns).to_csv(audit, index=False)
    assert classifier_coverage(source, csv, audit, current)["status"] == "failed"
    pd.read_parquet(current).iloc[:2].to_parquet(current)
    assert classifier_coverage(source, csv, audit, current)["status"] == "passed"
    crosswalk.loc[1, "linked_current_v33_uuids"] = ids[2]
    crosswalk.to_csv(csv, index=False)
    failure = classifier_coverage(source, csv, audit, current)
    assert failure["zero_association_sources_present_or_linked_in_release"] == 1
    assert failure["status"] == "failed"
    crosswalk.iloc[:1].to_csv(csv, index=False)
    with pytest.raises(ValueError, match="missing 1"):
        classifier_coverage(source, csv, audit, current)


@pytest.fixture
def sources(tmp_path):
    ids = [str(UUID(int=i)) for i in range(1, 5)]
    source = pd.DataFrame({
        "image": ["A", "A", "A", "B"], "object_id": [*ids[:3], ids[0]],
        "old_name": ["Islet_1", "Cluster_2", "Single_3", "Cluster_4"],
        "old_class": ["Islet", "EndocrineCluster", "EndocrineSingle", "EndocrineCluster"],
    })
    export = tmp_path / "reviewed_cores.tsv"
    source.to_csv(export, sep="\t", index=False)
    export.with_suffix(".json").write_text(json.dumps({
        "rows": 4, "donors": 2, "original_class_counts": source.old_class.value_counts().to_dict(),
        "sha256": digest(export),
    }))
    root = tmp_path / "anatomy"
    table = []
    for donor, rows in source.groupby("image"):
        folder = root / donor
        folder.mkdir(parents=True)
        mapping = rows[["object_id"]].copy()
        mapping["current_uuid"] = mapping.object_id.replace({ids[1]: ids[0]})
        mapping.set_index("object_id").to_parquet(folder / "object_review.parquet")
        mapping[mapping.object_id != mapping.current_uuid].to_csv(folder / "retired.tsv", sep="\t", index=False)
        native = rows[rows.object_id != ids[1]].copy()
        native["new_name"], native["new_class"] = native.old_name, native.old_class
        native.to_csv(folder / "native_cores.tsv.gz", sep="\t", index=False)
        native["core_known_endocrine"] = (native.new_class != "EndocrineSingle").astype(int)
        native["eligible_pair_current"] = native.core_known_endocrine > 0
        table.append(native)
    result = tmp_path / "object_table.parquet"
    pd.concat(table).to_parquet(result, index=False)
    return export, root, result


def test_merges_keep_all_surviving_classes_and_donor_specific_ids(sources):
    receipt = verify(*sources)
    assert (receipt["original_objects"], receipt["merged_original_ids"], receipt["surviving_objects"]) == (4, 1, 3)
    assert receipt["zero_named_endocrine_core_by_class"] == {"EndocrineSingle": 1}
    assert receipt["eligible_pairs"] == 2


@pytest.mark.parametrize("problem", ["missing_zero_core", "duplicate", "extra", "wrong_name"])
def test_incomplete_or_inconsistent_object_table_fails(sources, problem):
    output = sources[-1]
    data = pd.read_parquet(output)
    if problem == "missing_zero_core":
        data = data[data.core_known_endocrine != 0]
    elif problem == "duplicate":
        data = pd.concat([data, data.iloc[[0]]])
    elif problem == "extra":
        data = pd.concat([data, data.iloc[[0]].assign(object_id=str(UUID(int=99)))])
    else:
        data.loc[0, "new_name"] = "Islet_43"
    data.to_parquet(output, index=False)
    with pytest.raises(ValueError, match="missing|extra|Duplicate|name/class"):
        verify(*sources)


@pytest.mark.parametrize("problem", ["unknown_target", "lost_original", "undocumented_merge"])
def test_rejects_incomplete_lineage(sources, problem):
    folder = sources[1] / "A"
    mapping = pd.read_parquet(folder / "object_review.parquet")
    if problem == "unknown_target":
        mapping.iloc[1, 0] = str(UUID(int=99))
    elif problem == "lost_original":
        mapping = mapping.drop(mapping.index[1])
    else:
        retired = folder / "retired.tsv"
        pd.read_csv(retired, sep="\t").iloc[:0].to_csv(retired, sep="\t", index=False)
    mapping.to_parquet(folder / "object_review.parquet")
    with pytest.raises(ValueError, match="missing|extra"):
        verify(*sources)
