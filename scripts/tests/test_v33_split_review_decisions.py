"""Mixed fields can contain two separate confirmed groups and an unrelated neighbor."""

import json
import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "uniform/v33"))
from write_split_islet_review import summarize


def test_separate_groups_in_one_field_and_stale_outlines(tmp_path):
    visual = tmp_path / "visual"
    visual.mkdir()
    source = {
        "outlines_sha256": "initial",
        "registered_image_manifest_sha256": "image",
        "calibration_sha256": "calibration",
    }
    (visual / "source_geometry.json").write_text(json.dumps({"donor": source}))
    image = tmp_path / "discovery/donor"
    image.mkdir(parents=True)
    receipt = image / "receipt.json"
    receipt.write_text(json.dumps({"donor": "donor", **source}))
    pd.DataFrame(
        [
            {
                "donor": "donor",
                "field_id": "f",
                "x_um": 10,
                "y_um": 20,
                "members": "a;b;c;d;e",
                "object_names": "A;B;C;D;E",
            }
        ]
    ).to_csv(tmp_path / "review_fields.csv", index=False)
    pd.DataFrame([{"donor": "donor", "current_objects": 5}]).to_csv(
        tmp_path / "donor_counts.csv", index=False
    )
    decision = visual / "fields.csv"
    pd.DataFrame(
        [
            {
                "field_id": "f",
                "disposition": "mixed",
                "observation": "Two separate split groups flank a satellite.",
            }
        ]
    ).to_csv(decision, index=False)
    parts = visual / "subsets.csv"
    rows = pd.DataFrame(
        [
            {
                "field_id": "f",
                "donor": "donor",
                "members": key,
                "observation": "Continuous staining",
            }
            for key in ["a;b", "c;d"]
        ]
    )
    rows.to_csv(parts, index=False)
    _, groups, counts = summarize(tmp_path, [decision], [parts])
    assert list(groups.members.sort_values()) == ["a;b", "c;d"]
    assert counts.at["donor", "confirmed_groups"] == 2
    rows.loc[1, "members"] = "b;c"
    rows.to_csv(parts, index=False)
    with pytest.raises(ValueError, match="more than one split group"):
        summarize(tmp_path, [decision], [parts])
    receipt.write_text(
        json.dumps({"donor": "donor", **source, "outlines_sha256": "different"})
    )
    with pytest.raises(ValueError, match="different source"):
        summarize(tmp_path, [decision], [parts])
