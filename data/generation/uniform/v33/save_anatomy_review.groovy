import qupath.lib.projects.ProjectIO
import qupath.lib.objects.PathObjects
import qupath.lib.objects.PathObjectTools
import qupath.lib.objects.classes.PathClass
import qupath.lib.regions.ImagePlane
import qupath.lib.roi.GeometryTools
import org.locationtech.jts.algorithm.locate.IndexedPointInAreaLocator
import org.locationtech.jts.geom.util.GeometryFixer
import org.locationtech.jts.precision.GeometryPrecisionReducer
import org.locationtech.jts.geom.PrecisionModel
import org.locationtech.jts.geom.Coordinate
import org.locationtech.jts.geom.Location
import org.locationtech.jts.geom.util.AffineTransformation
import org.locationtech.jts.geom.util.GeometryCombiner
import org.locationtech.jts.io.WKBReader
import org.locationtech.jts.operation.distance.IndexedFacetDistance
import qupath.lib.io.GsonTools
import java.awt.Color
import java.awt.image.BufferedImage
import java.security.MessageDigest
import java.util.zip.GZIPInputStream

def (srcPath, dstPath, workPath, baseline, donor) = args
def lookup = { path -> ProjectIO.loadProject(new File(path),BufferedImage.class).imageList.find { it.imageName == donor } }
def src=lookup(srcPath), dst=lookup(dstPath)
assert src && dst && src.entryPath.toRealPath()!=dst.entryPath.toRealPath()
def work=new File(workPath), folder=new File(work,"endocrine/"+donor)
def table = { filename, visit ->
    def f=new File(folder,filename), stream=new FileInputStream(f)
    if(filename.endsWith(".gz")) stream=new GZIPInputStream(stream)
    stream.withReader("UTF-8"){ r ->
        def keys=r.readLine().split('\t',-1)
        String line
        while ((line=r.readLine())!=null) {
            def vals=line.split('\t',-1)
            assert keys.length==vals.length
            visit((0..<keys.length).collectEntries { i -> [(keys[i]):vals[i]] })
        }
    }
}
def reader=new WKBReader()
def asRoi={hex ->
    def raw=reader.read(WKBReader.hexToBytes(hex))
    def rounded=GeometryPrecisionReducer.reduce(raw,new PrecisionModel(100d))
    assert Math.abs(raw.area-rounded.area)<=0.008*raw.length+0.01
    return GeometryTools.geometryToROI(rounded,ImagePlane.getDefaultPlane())
}
def data=src.readImageData(), h=data.hierarchy, cal=data.server.pixelCalibration
def old=h.annotationObjects.collectEntries { [(it.ID.toString()):it] }
def cells=h.cellObjects.collectEntries { [(it.ID.toString()):it] }
def tissue=old.values().find { it.pathClass?.toString()=="Tissue" }
def bandClass=PathClass.fromString("Core and 20 um peri region")
def bands=old.values().findAll { it.pathClass==bandClass }.collectEntries { [(it.name):it] }
def current=[:], currentBands=[:], remove=[], expectedGeometry=[:], bandNames=[:]
table("native_cores.tsv.gz"){ r ->
    def obj=old[r.object_id]
    assert obj && obj.pathClass.toString() in ["EndocrineSingle","EndocrineCluster","Islet"]
    if(r.wkb) {
        obj.setROI(asRoi(r.wkb))
        expectedGeometry[r.object_id]=obj.ROI.geometry
    }
    obj.setPathClass(PathClass.fromString(r.new_class));obj.setName(r.new_name)
    obj.metadata.put("core_complete",r.corrected_core_complete)
    current[r.object_id]=obj
    if(r.new_class!="EndocrineSingle" && bands[r.old_name+"_exp20um"]) {
        currentBands[r.object_id]=bands[r.old_name+"_exp20um"]
        currentBands[r.object_id].setName(r.new_name+"_exp20um")
    }
}
table("updated_bands.tsv.gz"){ r ->
    def roi=asRoi(r.wkb)
    def band=currentBands[r.object_id]
    if(!band) {
        band=PathObjects.createAnnotationObject(roi,bandClass)
        band.setID(UUID.nameUUIDFromBytes(("v33/peri/"+donor+"/"+r.object_id).getBytes("UTF-8")))
        band.setLocked(true)
        h.rootObject.addChildObject(band)
        currentBands[r.object_id]=band
    } else band.setROI(roi)
    band.setName(r.name+"_exp20um")
    expectedGeometry[band.ID.toString()]=band.ROI.geometry
}
table("retired.tsv"){ r ->
    assert current[r.current_uuid] && old[r.object_id]
    remove << old[r.object_id]
    def band=bands[r.old_name+"_exp20um"]
    if(band) remove << band
}
assert currentBands.size()==current.values().count { it.pathClass.toString()!="EndocrineSingle" }
def parentIds=[:]
table("native_cells.tsv.gz"){ r ->
    def cell=cells[r.object_id]
    assert cell && !parentIds.containsKey(r.object_id)
    def parent=r.native_parent_kind=="core" ? current[r.display_parent] :
               r.native_parent_kind=="peri" ? currentBands[r.display_parent] : tissue
    assert parent
    if(cell.parent!=parent) parent.addChildObject(cell)
    parentIds[r.object_id]=parent.ID
    cell.metadata.put("cell_region",r.display_region)
    if(r.display_name) cell.metadata.put("islet_name",r.display_name)
    else cell.metadata.remove("islet_name")
}
assert parentIds.size()==cells.size()
assert remove.every { it.nChildObjects()==0 }
h.removeObjects(remove,true)
def rasterHash={ shapes ->
    def img=new BufferedImage(data.server.width,data.server.height,BufferedImage.TYPE_BYTE_GRAY)
    def pen=img.createGraphics()
    try { pen.color=Color.WHITE;shapes.each { pen.fill(it.ROI.shape) } } finally { pen.dispose() }
    MessageDigest.getInstance("SHA-256").digest(img.raster.dataBuffer.data).encodeHex().toString()
}
def vascular=new File(work,"vascular/"+donor), layerNames=[pdpn:"Lymphatic",cd34:"CD34 sensitive",cd31:"Capillary",nerve:"Nerve",collagen:"Collagen IV"]
def manifest=GsonTools.getInstance().fromJson(new File(baseline,"qupath-snapshot/review/"+donor+".json").text,Map).layers
def expectedMasks=manifest.collectEntries { k,v -> [(k):v.sha256] }
def changedMarkerClass=null
if(new File(vascular,"marker.json").isFile()){
    def m=GsonTools.getInstance().fromJson(new File(vascular,"marker.json").text,Map)
    changedMarkerClass=layerNames[m.layer]
    def cls=PathClass.fromString(changedMarkerClass), prior=old.values().findAll { it.pathClass==cls }
    assert rasterHash(prior)==m.prior_sha256 && prior.every{ it.nChildObjects()==0 }
    // Preserve existing UUIDs for components whose native geometry is identical.
    def byEnvelope=prior.groupBy { it.ROI.geometry.envelopeInternal }
    def additions=[], retained=[] as Set
    new DataInputStream(new BufferedInputStream(new FileInputStream(new File(vascular,m.layer+".wkb")))).withCloseable { input ->
        int count=input.readInt(); assert count==m.objects
        count.times {
            def bytes=input.readNBytes(input.readInt())
            def roi=GeometryTools.geometryToROI(reader.read(bytes),ImagePlane.getDefaultPlane())
            def geom=roi.geometry
            def match=byEnvelope[geom.envelopeInternal]?.find { !retained.contains(it.ID) && it.ROI.geometry.equalsNorm(geom) }
            if(match) retained << match.ID
            else {
                def obj=PathObjects.createAnnotationObject(roi,cls)
                def digest=MessageDigest.getInstance("SHA-256").digest(bytes).encodeHex().toString()
                obj.setID(UUID.nameUUIDFromBytes((donor+"/"+m.layer+"/"+digest).getBytes("UTF-8")))
                additions << obj
            }
        }
        assert input.read()==-1
    }
    h.removeObjects(prior.findAll{ !retained.contains(it.ID) },true)
    h.rootObject.addChildObjects(additions)
    expectedMasks[m.layer]=m.sha256
}
// Recompute the same signed, calibrated nucleus-or-cell centroid distances as
// data/generation/uniform/qupath/3_signed_distance.groovy for the revised annotation classes.
def factory=GeometryTools.getDefaultFactory()
def physical=AffineTransformation.scaleInstance(cal.pixelWidthMicrons,cal.pixelHeightMicrons)
def distanceTargets=current.values().groupBy { it.pathClass.toString() }
if (changedMarkerClass) distanceTargets[changedMarkerClass]=h.annotationObjects.findAll {it.pathClass?.toString()==changedMarkerClass}
(["EndocrineSingle","EndocrineCluster","Islet"] + (changedMarkerClass ? [changedMarkerClass] : [])).each { cls ->
    def polys=(distanceTargets[cls] ?: []).collect { physical.transform(it.ROI.geometry) }
    def key="Signed distance to annotation with "+cls+" "+cal.pixelWidthUnit
    if(polys) {
        def combined=GeometryCombiner.combine(polys)
        def facets=new IndexedFacetDistance(combined), locator=new IndexedPointInAreaLocator(combined)
        locator.locate(new Coordinate(0,0))
        cells.values().parallelStream().forEach { cell ->
            def roi=PathObjectTools.getROI(cell,true)
            def point=new Coordinate(roi.centroidX*cal.pixelWidthMicrons,roi.centroidY*cal.pixelHeightMicrons)
            combined.precisionModel.makePrecise(point)
            int location=locator.locate(point)
            double value=location==Location.BOUNDARY ? 0d : facets.distance(factory.createPoint(point))
            cell.measurementList.put(key,location==Location.INTERIOR ? -value : value)
            cell.measurementList.close()
        }
    } else {
        cells.values().each { it.measurementList.put(key,Double.NaN);it.measurementList.close() }
    }
}
h.fireHierarchyChangedEvent(this)
dst.saveImageData(data)
def saved=dst.readHierarchy()
def savedAnnotations=saved.annotationObjects.collectEntries { [(it.ID.toString()):it] }
def expectedIds=current.keySet()
assert savedAnnotations.values().findAll{it.pathClass?.toString() in ["EndocrineSingle","EndocrineCluster","Islet"]}.collect{it.ID.toString()}.toSet()==expectedIds
assert savedAnnotations.values().count{it.pathClass==bandClass}==currentBands.size()
expectedGeometry.each { id,geom ->
    def actual=savedAnnotations[id]?.ROI?.geometry
    assert actual && Math.abs(actual.area-geom.area)<=0.008*geom.length+0.01
    assert geom.equalsNorm(actual) || GeometryFixer.fix(geom).symDifference(GeometryFixer.fix(actual)).area<=0.008*geom.length+0.01
}
def byClass=saved.annotationObjects.groupBy{it.pathClass?.toString()}
layerNames.each{ key,cls -> assert rasterHash(byClass[cls])==expectedMasks[key] }
assert saved.cellObjects.size()==cells.size()
saved.cellObjects.each { c ->
    assert c.parent.ID==parentIds.remove(c.ID.toString())
    assert c.pathClass==cells[c.ID.toString()].pathClass
}
assert parentIds.isEmpty()
data.close()
new File(folder,"native_readback.json").text=GsonTools.getInstance(true).toJson(
    [donor:donor,cells:cells.size(),cores:current.size(),bands:currentBands.size(),mask_sha256:expectedMasks,
     changed_geometries:expectedGeometry.size()])+"\n"
