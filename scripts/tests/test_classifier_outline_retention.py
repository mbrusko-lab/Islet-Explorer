"""Exercise the native whole-cell fitter on an isolated QuPath hierarchy."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import pytest


FITTER = Path(__file__).resolve().parents[1] / "uniform/qupath/1b_islet_outlines_to_cells.groovy"


def test_native_fit_reconciles_assigned_cells_exclusions_and_split_lineage(tmp_path):
    executable = shutil.which("QuPath") or Path.home() / "QuPath/bin/QuPath"
    if not Path(executable).is_file():
        pytest.skip("QuPath unavailable")
    common = tmp_path / "common.groovy"
    common.write_text("// Test bindings supply project functions.\n")
    for sub in ('script1_outlines', 'islets', 'cell_geojson'):
        (tmp_path / sub).mkdir()
    (tmp_path / 'provenance/fixture').mkdir(parents=True)
    fixture = tmp_path / "verify.groovy"
    fixture.write_text("""
import com.google.gson.Gson
import qupath.lib.images.ImageData
import qupath.lib.images.servers.PixelCalibration
import qupath.lib.images.servers.WrappedBufferedImageServer
import qupath.lib.io.PathIO
import qupath.lib.objects.PathObjects
import qupath.lib.objects.classes.PathClass
import qupath.lib.objects.hierarchy.PathObjectHierarchy
import qupath.lib.regions.ImagePlane
import qupath.lib.roi.ROIs
import qupath.lib.scripting.QP
import qupath.lib.roi.GeometryTools
import java.awt.image.BufferedImage

def plane = ImagePlane.getDefaultPlane()
def rect = { x,y,w,h -> ROIs.createRectangleROI(x,y,w,h,plane) }
def hierarchy = new PathObjectHierarchy()
String tag = 'fixture'
def islet = PathClass.fromString('Islet')
def source = { roi ->
    def obj = PathObjects.createAnnotationObject(roi, islet)
    hierarchy.addObject(obj)
    obj
}
def cell = { x,y ->
    def obj = PathObjects.createCellObject(rect(x,y,6,6),rect(x+2,y+2,2,2),null,null)
    hierarchy.addObject(obj)
}
def noCell = source(rect(70,10,6,6))
def competitor = source(rect(11,11,2,2))
def winner = source(rect(8,8,12,12))
def split = source(GeometryTools.geometryToROI(
    rect(30,30,9,9).getGeometry().union(rect(55,30,9,9).getGeometry()), plane))
split.getMetadata().put('Classifier test tag', 'inherited')
cell(10,10); cell(31,31); cell(56,31)
def noNucleusSource = source(rect(80,40,8,8))
def noNucleus = PathObjects.createCellObject(rect(80,40,6,6),null,null,null)
hierarchy.addObject(noNucleus)
def genericOnly = source(rect(80,60,8,8))
hierarchy.addObject(PathObjects.createDetectionObject(rect(80,60,6,6)))
def path = { sub -> new File(args[3],sub+"/${tag}.geojson") }
def export = { objects, sub -> QP.exportObjectsToGeoJson(objects, path(sub).path, 'FEATURE_COLLECTION') }
def inputs = { ->
    export(hierarchy.getAnnotationObjects(), 'script1_outlines')
    export(hierarchy.getDetectionObjects(), 'cell_geojson')
    int n = hierarchy.getDetectionObjects().size()
    def file = new File(args[3], "provenance/$tag/0.json")
    file.parentFile.mkdirs()
    file.text = new Gson().toJson([tag:tag, step:'0', status:'pass', attempt_id:'verified-fixture', counts:[detections:n],
        step_result:[ok:true,details:[detections:n,instanseg:[tiles:1,failed_tiles:0,interrupted:false,objects:n]]]])
}
inputs()
def cal = new PixelCalibration.Builder().pixelSizeMicrons(1,1).build()
def image = new Expando(getHierarchy:{->hierarchy},getServer:{->new Expando(getPixelCalibration:{->cal})})
def local = new Binding([
    args:[args[3]] as String[], PROJECT_BASE_DIR:'.', CLASS_ISLET:'Islet', buildFilePath:{Object... parts -> args[1]},
    getProjectEntry:{->new Expando(getImageName:{->tag})}, getCurrentImageData:{->image},
    getDetectionObjects:{->hierarchy.getDetectionObjects()}, getAnnotationObjects:{->hierarchy.getAnnotationObjects()},
    getPathClass:{n->PathClass.fromString(n)}, getMeas:{o,k->o.getMeasurementList().get(k)},
    putMeas:{o,k,v->o.getMeasurementList().put(k,v)}, addObjects:{obs->hierarchy.addObjects(obs)},
    removeObjects:{obs,keep->hierarchy.removeObjects(obs,keep)}, fireHierarchyUpdate:{->}
])
def run = { ->
    new GroovyShell(this.class.classLoader,local).evaluate(new File(args[0]))
    assert local.V3_RESULT.ok
    local.V3_RESULT.details
}
def receipt = run()
assert receipt.source_to_output_uuids.size() == 3
assert receipt.source_to_output_uuids[split.getID().toString()].size() == 2
def audit = new Gson().fromJson(new File(receipt.association_audit).text, Map.class)
assert audit.sources.size() == 6
assert audit.sources[genericOnly.getID().toString()].status == 'excluded_no_candidate'
assert audit.sources[noCell.getID().toString()].status == 'excluded_no_candidate'
assert audit.sources[competitor.getID().toString()].status == 'excluded_competing_assignment'
assert audit.sources[competitor.getID().toString()].candidate_cell_uuids == audit.sources[winner.getID().toString()].assigned_cell_uuids
assert audit.sources[noNucleusSource.getID().toString()].assigned_without_nucleus == [noNucleus.getID().toString()]
assert hierarchy.getAnnotationObjects().size() == 4
def server = new WrappedBufferedImageServer('fixture',new BufferedImage(100,100,BufferedImage.TYPE_BYTE_GRAY))
def saved = new File(args[2])
PathIO.writeImageData(saved,new ImageData(server,hierarchy,ImageData.ImageType.FLUORESCENCE))
hierarchy = PathIO.readImageData(saved,server).getHierarchy()
def byID = hierarchy.getAnnotationObjects().collectEntries {[(it.getID()):it]}
assert [noCell,competitor,genericOnly].every { !byID.containsKey(it.getID()) }
assert byID[noNucleusSource.getID()].getMeasurementList().get('Whole cells') == 1
assert byID[noNucleusSource.getID()].getMeasurementList().get('Assigned cells without nucleus') == 1
receipt.source_to_output_uuids[split.getID().toString()].each { id ->
    def child = byID[UUID.fromString(id)]
    assert child.getMetadata().get('Whole-cell fit source UUID') == split.getID().toString()
    assert child.getMetadata().get('Classifier test tag') == 'inherited'
}
export(hierarchy.getAnnotationObjects(), 'islets')
def retried = run()
assert !retried.islets_from_script_1
assert retried.source_to_output_uuids == receipt.source_to_output_uuids
assert hierarchy.getAnnotationObjects().size() == 4
def reject = { reason ->
    try { run(); assert false: 'unexpected success' } catch (Exception e) { assert e.toString().contains(reason): e.toString() }
}
hierarchy.removeObject(byID[split.getID()],true)
reject('does not match')
tag = 'zero'
hierarchy = new PathObjectHierarchy()
def lonely = source(rect(8,8,9,9))
inputs()
def cellFile = path('cell_geojson'), valid = cellFile.text
cellFile.delete(); reject('Missing archived'); assert hierarchy.getAnnotationObjects().size() == 1
cellFile.text = '{"type":"FeatureCollection"}'; reject('Invalid feature collection')
cellFile.text = valid
assert run().outlines_without_a_cell_removed == 1
assert hierarchy.getAnnotationObjects().isEmpty()
assert run().islets_from_script_1 == 0
export(hierarchy.getAnnotationObjects(), 'islets')
tag = 'emptyimage'
inputs()
assert run().source_to_output_uuids.isEmpty()
assert run().source_to_output_uuids.isEmpty()
tag = 'fitfailure'
hierarchy = new PathObjectHierarchy()
def failedSource = source(rect(8,8,9,9)); cell(9,9); inputs()
local.setVariable('putMeas',{o,k,v -> throw new IllegalStateException('injected fit failure')})
reject('with assigned InstanSeg cells')
def failedFile = new File(args[3], 'instanseg_association').listFiles().find { it.name.startsWith('fitfailure.failed-') }
def failure = new Gson().fromJson(failedFile.text, Map.class)
assert failure.source_uuid == failedSource.getID().toString()
assert failure.disposition.status == 'failed_fit_with_assigned_cell'
assert failure.disposition.assigned_cell_uuids.size() == 1
assert !new File(args[3], 'instanseg_association/fitfailure.json').exists()
// Exercise the detector's actual completed-zero receipt block without invoking its model or a real project.
def detector = new File(new File(args[0]).parentFile, '0_cell_detection.groovy').text
def guard = detector.substring(detector.indexOf('boolean completedEmpty ='), detector.indexOf('def cells = getDetectionObjects()'))
def metrics = new Expando(wasInterrupted:{->false}, nTilesProcessed:{->4}, nTilesFailed:{->0}, nObjectsDetected:{->0})
def sim = new Binding([results:metrics, getDetectionObjects:{->[]}, entry:new Expando(getImageName:{->'blank'}),
    v3cfg:[out:args[3],tag:'blank',attempt_id:'trial'], selected:[failedSource], before:7])
try { new GroovyShell(this.class.classLoader,sim).evaluate('import java.nio.file.Files\\n'+guard); assert false }
catch (IllegalStateException e) { assert e.message.contains('zero cells') }
def zeroProof = new Gson().fromJson(new File(args[3],'instanseg_zero_attempts/blank/trial.json').text,Map.class)
assert zeroProof.instanseg.tiles == 4 && zeroProof.previous_detections == 7 && zeroProof.cell_outlines.features.isEmpty()
println('Verified original InstanSeg associations')
""")
    result = subprocess.run(
        [str(executable), "script", "-a", str(FITTER), "-a", str(common),
         "-a", str(tmp_path / "saved.qpdata"), "-a", str(tmp_path), str(fixture)],
        capture_output=True, text=True, timeout=90,
        env={**os.environ, "JAVA_TOOL_OPTIONS": "-Xmx1g -XX:ActiveProcessorCount=2"},
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert "Verified original InstanSeg associations" in result.stdout

    checker = [sys.executable, str(FITTER.parents[1] / "check_islet_objects.py"),
               "--out", str(tmp_path), "--images", "fixture"]
    checked = subprocess.run(checker, capture_output=True, text=True)
    assert checked.returncode == 0, checked.stdout + checked.stderr
    row = json.loads(checked.stdout.splitlines()[0])
    assert row["excluded_no_candidate"] == 2 and row["excluded_competing_assignment"] == 1
    zero = subprocess.run(checker[:-1] + ["zero"], capture_output=True, text=True)
    assert zero.returncode == 0, zero.stdout + zero.stderr
    audit = tmp_path / "instanseg_association/fixture.json"
    before = audit.read_text()
    ledger = json.loads(before)
    competitor = next(row for row in ledger["sources"].values() if row["status"] == "excluded_competing_assignment")
    competitor["candidate_cell_uuids"] = []
    competitor["status"] = "excluded_no_candidate"
    audit.write_text(json.dumps(ledger))
    corrupt = subprocess.run(checker, capture_output=True, text=True)
    assert corrupt.returncode == 1, corrupt.stdout + corrupt.stderr
    audit.write_text(before)
    saved = tmp_path / "islets/fixture.geojson"
    features = json.loads(saved.read_text())
    features["features"].pop()
    saved.write_text(json.dumps(features))
    missing = subprocess.run(checker, capture_output=True, text=True)
    assert missing.returncode == 1, missing.stdout + missing.stderr
