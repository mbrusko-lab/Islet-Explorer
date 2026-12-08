"""Verify split detection and real-neighbor rejection on a registered image pyramid."""

import json
import sys
from pathlib import Path

import cv2
import numpy as np
import pandas as pd
import pytest
import shapely
import tifffile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "uniform/v33"))
from screen_split_islets import (
    aggregate,
    discover,
    export_candidates,
    geometry_digest,
    image_inputs,
    make_maps,
    native_footprint,
)


def test_image_evidence_localizes_split_and_preserves_separate_neighbors(tmp_path):
    channels = ["CHGA", "SST", "GCG", "INS"]
    data = np.zeros((4, 320, 480), np.uint16)
    # The two parts of one endocrine island have different dominant hormones.
    data[3, 60:200, 20:92] = 200
    data[2, 60:200, 92:180] = 200
    data[1, 70:170, 215:290] = 200
    data[0, 20:55, 320:400] = 200
    data[3, 260:300, 20:180] = 200
    slide = tmp_path / "registered.ome.tif"
    with tifffile.TiffWriter(slide, ome=True) as writer:
        writer.write(
            data,
            subifds=2,
            photometric="minisblack",
            metadata={"axes": "CYX", "Channel": {"Name": channels}},
        )
        for ds in (2, 4):
            writer.write(data[:, ::ds, ::ds], subfiletype=1, photometric="minisblack")

    (tmp_path / "donor_inputs.json").write_text(
        json.dumps({"A": {"native_pitch_um_xy": [1, 1]}})
    )
    (tmp_path / "registered_images.json").write_text(
        json.dumps({"A": {"path": str(slide)}})
    )
    snapshot = tmp_path / "qupath-snapshot"
    classifiers = snapshot / "classifiers/pixel_classifiers"
    classifiers.mkdir(parents=True)
    (classifiers / "Islets_A.json").write_text(
        json.dumps(
            {
                "op": {
                    "colorTransforms": [{"channelName": name} for name in channels],
                    "op": {"ops": [{"values": [0.01] * len(channels)}]},
                }
            }
        )
    )
    tissue_dir = snapshot / "review/inputs/A"
    tissue_dir.mkdir(parents=True)
    tissue = np.zeros(data.shape[-2:], np.uint8)
    tissue[:240] = 255
    assert cv2.imwrite(str(tissue_dir / "tissue.png"), tissue)

    maps, hormone, dense, ds, pitch = make_maps(tmp_path, "A")
    assert ds == 4 and pitch == 1
    assert maps[0][9, 90] == 0  # CHGA alone.
    assert maps[0][70, 25] == 0  # Hormone signal outside reviewed Tissue.
    cores = pd.Series(
        {
            "left": shapely.box(28, 84, 88, 150),
            "right": shapely.box(93, 84, 140, 150),
            "satellite": shapely.box(164, 100, 176, 116),
            "neighboring_islet": shapely.box(218, 85, 278, 150),
        }
    )
    objects, pairs = discover(maps, hormone, dense, ds, pitch, cores)
    assert objects.at["left", "broad"] == objects.at["satellite", "broad"] > 0
    assert objects.at["left", "broad"] != objects.at["neighboring_islet", "broad"]
    assert any(
        {p.first, p.second} == {"right", "satellite"} for p in pairs.itertuples()
    )
    islands = export_candidates(pairs, cores, maps, ds, pitch, tmp_path, "A")
    assert islands.members.tolist() == ["left;right"]
    assert pd.read_csv(tmp_path / "islands.csv").members.tolist() == ["left;right"]
    saved = pd.read_parquet(tmp_path / "islands.parquet").iloc[0]
    footprint = shapely.from_wkb(saved.footprint_wkb)
    assert footprint.covers(cores.left) and footprint.covers(cores.right)
    assert footprint.covers(shapely.Point(90, 105))  # Native-pixel seam.
    assert footprint.disjoint(cores.satellite) and footprint.disjoint(
        cores.neighboring_islet
    )

    # A saved core inside a putative bridge must retain its own native pixels.
    cores["protected"] = shapely.box(89, 100, 92, 111)
    protected_footprint = native_footprint(
        maps[0],
        saved.image_region,
        [cores.left, cores.right],
        ds,
        pitch,
        shapely.STRtree(cores.to_numpy()),
        cores,
        {"left", "right"},
    )
    assert footprint.covers(cores.protected)
    assert protected_footprint.intersection(cores.protected).area == 0


@pytest.mark.parametrize("snapshot", ["current", "before"])
@pytest.mark.parametrize(
    "field",
    ["registered_image_manifest_sha256", "calibration_sha256", "native_pitch_um"],
)
def test_aggregate_rejects_stale_image_input(tmp_path, snapshot, field):
    donor = "A"
    bundle = tmp_path / "data/development/v33-pubapp-handoff"
    classifiers = bundle / "qupath-snapshot/classifiers/pixel_classifiers"
    classifiers.mkdir(parents=True)
    (classifiers / "Islets_A.json").write_text('{"settings": 1}')
    registry = bundle / "registered_images.json"
    plan = bundle / "donor_inputs.json"
    registry.write_text(json.dumps({donor: {"sha256": "original"}}))
    plan.write_text(json.dumps({donor: {"native_pitch_um_xy": [1, 1]}}))
    release = tmp_path / "output/v33"
    review = release / "review"
    original = release / "reviewed-cores/outlines"
    original.mkdir(parents=True)
    core = shapely.box(0, 0, 2, 2)
    ids = pd.Index(["core"], name="object_id")
    table = pd.DataFrame({"wkb": [core.wkb_hex]}, index=ids)
    table.to_csv(original / "A.tsv.gz", sep="\t")
    endocrine = review / "endocrine/A"
    endocrine.mkdir(parents=True)
    table.iloc[:0].to_csv(endocrine / "corrected_cores.tsv.gz", sep="\t")
    pd.DataFrame({"current_uuid": ids}, index=ids).to_parquet(
        endocrine / "object_review.parquet"
    )
    (review / "objects").mkdir()
    table.to_parquet(review / "objects/A.parquet")
    dest = tmp_path / "result"
    folder = dest / donor
    (folder / "before").mkdir(parents=True)
    table.to_parquet(folder / "objects.parquet")
    digest = geometry_digest(pd.Series([core], index=ids))
    old = {"outlines_sha256": digest, **image_inputs(bundle, donor)}

    if field == "registered_image_manifest_sha256":
        registry.write_text(json.dumps({donor: {"sha256": "replaced"}}))
    elif field == "calibration_sha256":
        (classifiers / "Islets_A.json").write_text('{"settings": 2}')
    else:
        plan.write_text(json.dumps({donor: {"native_pitch_um_xy": [0.5, 0.5]}}))
    new = {"outlines_sha256": digest, **image_inputs(bundle, donor)}
    (folder / "receipt.json").write_text(
        json.dumps(old if snapshot == "current" else new)
    )
    (folder / "before/receipt.json").write_text(
        json.dumps(old if snapshot == "before" else new)
    )
    with pytest.raises(ValueError, match=f"{field} changed after screening"):
        aggregate(release, review, dest)
