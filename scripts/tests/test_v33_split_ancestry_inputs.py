"""Exercise ancestry validation when a saved override or positive control is missing."""

import json
import sys
from pathlib import Path

import pandas as pd
import pytest
from shapely import box

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "uniform/v33"))
from audit_split_ancestry import controls, cores


def test_native_outlines_and_fixed_controls(tmp_path):
    donor = "T1D_6563"
    fixed = json.loads(
        (
            Path(__file__).resolve().parents[1]
            / "uniform/v33/split_islet_controls.json"
        ).read_text()
    )["confirmed_islands"][donor][0]
    survivor, fragment = fixed["members"]
    release = tmp_path / "output/v33"
    review = release / "review"
    source = release / "reviewed-cores/outlines"
    source.mkdir(parents=True)
    folder = review / "endocrine" / donor
    folder.mkdir(parents=True)
    bundle = tmp_path / "data/development/v33-pubapp-handoff"
    bundle.mkdir(parents=True)
    (bundle / "donor_inputs.json").write_text(
        json.dumps({donor: {"native_pitch_um_xy": [1, 1]}})
    )
    ids = [survivor, fragment, "other-island", "other-fragment"]
    original = pd.DataFrame(
        {
            "object_id": ids,
            "object_class": ["Islet"] * 4,
            "wkb": [box(i, i, i + 1, i + 1).wkb_hex for i in range(4)],
        }
    )
    original_path = source / f"{donor}.tsv.gz"
    original.to_csv(original_path, index=False, sep="\t")
    cross = pd.DataFrame(
        {
            "object_id": ids,
            "current_uuid": [survivor, survivor, "other-island", "other-island"],
        }
    ).set_index("object_id")
    cross.to_parquet(folder / "object_review.parquet")
    native = pd.DataFrame(
        {
            "object_id": [survivor, "other-island"],
            "wkb": [box(0, 0, 2, 2).wkb_hex, None],
        }
    )
    native.to_csv(folder / "native_cores.tsv.gz", index=False, sep="\t")
    native.dropna().to_csv(folder / "corrected_cores.tsv.gz", index=False, sep="\t")
    before, after = cores(release, review, donor)
    assert after[survivor].area == 4
    assert after["other-island"] == before["other-island"]

    groups = pd.DataFrame(
        {
            "donor": [donor, donor],
            "state": ["previous", "previous"],
            "component": [1, 2],
            "current_uuids": [
                ";".join(fixed["members"]),
                "other-fragment;other-island",
            ],
            "rank": [2, 2],
        }
    )
    positive, _ = controls(release, review, groups, [donor])
    assert positive.known_survivor.tolist() == [survivor]
    assert positive.pass_check.tolist() == [True]
    missed, _ = controls(release, review, groups.iloc[1:], [donor])
    assert missed.pass_check.tolist() == [False]
    assert missed.detected_members.tolist() == [0]

    native.assign(wkb=None).to_csv(
        folder / "native_cores.tsv.gz", index=False, sep="\t"
    )
    with pytest.raises(ValueError, match="native overrides"):
        cores(release, review, donor)
    original.loc[0, "wkb"] = None
    original.to_csv(original_path, index=False, sep="\t")
    with pytest.raises(ValueError, match="missing historical"):
        cores(release, review, donor)
