"""Native classifier output and refinement provenance on a known physical image."""
import csv
import gzip
import json
import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest


UNIFORM = Path(__file__).resolve().parents[1] / "uniform"


def test_classifier_sources_account_for_splits_and_removals(tmp_path, monkeypatch):
    qupath = shutil.which("QuPath") or Path.home() / "QuPath/bin/QuPath"
    if not Path(qupath).is_file():
        pytest.skip("QuPath unavailable")
    tifffile = pytest.importorskip("tifffile")
    wkb = pytest.importorskip("shapely.wkb")
    monkeypatch.syspath_prepend(str(UNIFORM))
    from islet_classifier_fit import classifier_json

    pixels = np.zeros((4, 256, 512), dtype=np.uint16)
    signal = pixels[1]
    signal[30:100, :9] = 1000         # fully inside the excluded image edge
    signal[20:120, 50:54] = 1000      # narrower than the erosion diameter
    signal[50:100, 100:150] = 1000
    signal[50:100, 180:230] = 1000
    signal[73:77, 145:185] = 1000     # bridge between the two areas above
    signal[150:220, 400:460] = 1000
    signal[120:141, :28] = 1000       # after the inset, below the fragment minimum
    signal[196:234, :28] = 1000       # partially clipped survivor
    tifffile.imwrite(tmp_path / "fixture.ome.tif", pixels, photometric="minisblack", metadata={
        "axes": "CYX", "Channel": {"Name": ["CHGA", "INS", "GCG", "SST"]},
        "PhysicalSizeX": 0.3774, "PhysicalSizeY": 0.3774,
        "PhysicalSizeXUnit": "µm", "PhysicalSizeYUnit": "µm",
    })
    classifier = classifier_json({"INS": 500}, px_um=0.3774)
    # The fixture classifier uses one threshold so the expected raw contours are exact.
    classifier["op"]["op"]["ops"] = [
        {"type": "op.threshold.constant", "thresholds": [500]},
        {"type": "op.core.convert", "pixelType": "UINT8"},
    ]
    classifiers = tmp_path / "classifiers/pixel_classifiers"
    classifiers.mkdir(parents=True)
    (classifiers / "Islets_Synthetic.json").write_text(json.dumps(classifier))
    shutil.copytree(UNIFORM / "qupath/lib", tmp_path / "scripts/lib")
    create = tmp_path / "create.groovy"
    create.write_text("""
import java.awt.image.BufferedImage
import qupath.lib.projects.Projects
import qupath.lib.images.ImageData
import qupath.lib.images.servers.ImageServers
import qupath.lib.objects.PathObjects
import qupath.lib.regions.ImagePlane
import qupath.lib.roi.ROIs
import qupath.lib.objects.classes.PathClass
def root = new File(args[0])
def project = Projects.createProject(root, BufferedImage.class)
def server = ImageServers.buildServer(new File(root, 'fixture.ome.tif').toURI(), '--classname',
        'qupath.lib.images.servers.bioformats.BioFormatsServerBuilder')
def image = new ImageData(server, ImageData.ImageType.FLUORESCENCE)
def tissue = ROIs.createRectangleROI(0, 0, server.width, server.height, ImagePlane.getDefaultPlane())
image.hierarchy.addObject(PathObjects.createAnnotationObject(tissue, PathClass.fromString('Tissue')))
def entry = project.addImage(server.builder)
entry.setImageName('Synthetic')
entry.saveImageData(image)
project.syncChanges()
server.close()
""")

    def run(*args):
        result = subprocess.run([str(qupath), "script", *map(str, args)], capture_output=True, text=True,
                                timeout=90, env={**os.environ, "JAVA_TOOL_OPTIONS": "-Xmx1g -XX:ActiveProcessorCount=2"})
        assert result.returncode == 0, result.stdout + result.stderr

    run("-a", tmp_path, create)
    run("-p", tmp_path / "project.qpproj", "-i", "Synthetic", "-a", tmp_path / "audit",
        UNIFORM / "qupath/1_islet_objects.groovy")
    audit, = (tmp_path / "audit").iterdir()
    lineage = json.loads((audit / "refinement.json").read_text())

    def outlines(name):
        with gzip.open(audit / name, "rt") as handle:
            return {r["object_uuid"]: r for r in csv.DictReader(handle, delimiter="\t")}

    raw = outlines("classifier_annotations.tsv.gz")
    final = outlines("refined_annotations.tsv.gz")
    assert not lineage["errors"]
    assert lineage["classifier_annotations"] == len(raw) == 6
    assert lineage["refined_annotations"] == len(final) == 4
    sources = {s["classifier_source_uuid"]: s for s in lineage["sources"]}
    assert sources.keys() == raw.keys()
    assert all(row["classifier_source_uuid"] == uid for uid, row in raw.items())
    assert sorted((s["disposition"], len(s["refined_uuids"])) for s in sources.values()) == [
        ("removed_by_erosion", 0), ("removed_by_inset", 0), ("removed_by_refinement", 0),
        ("retained", 1), ("retained", 1), ("retained", 2)]
    assert {uid: sid for sid, s in sources.items() for uid in s["refined_uuids"]} == {
        uid: row["classifier_source_uuid"] for uid, row in final.items()}
    for sid, row in raw.items():
        geometry = wkb.loads(row["wkb"], hex=True)
        if geometry.bounds == (0, 196, 28, 234):
            assert 0 < sources[sid]["after_inset_area_px2"] < geometry.area
            assert len(sources[sid]["refined_uuids"]) == 1
            break
    else:
        pytest.fail("Missing expected partial-edge source geometry")
