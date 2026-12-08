import qupath.lib.projects.ProjectIO
import qupath.lib.objects.classes.PathClass
import qupath.lib.io.GsonTools
import java.awt.image.BufferedImage
import java.util.zip.GZIPInputStream

// Read source hierarchies and write exclusively to the independent review project.
def (from, to, folder, donor) = args
def locate = { p -> ProjectIO.loadProject(new File(p).canonicalFile, BufferedImage.class).imageList.find { it.imageName == donor } }
def src = locate(from), dest = locate(to)
assert src && dest && src.entryPath.toRealPath() != dest.entryPath.toRealPath()
def input = src.readImageData()
def hierarchy = input.hierarchy
def byUUID = hierarchy.cellObjects.collectEntries { [(it.ID.toString()):it] }
assert byUUID.size() == hierarchy.detectionObjects.size()
def pending = PathClass.getInstance('Unresolved identity', 0xC58C39)
def expected = [:]
def annotationIds = hierarchy.annotationObjects*.ID.toSet()
def setMeta = { map, key, value -> if (value) map.put(key, value.intern()) else map.remove(key) }
new GZIPInputStream(new FileInputStream(new File(folder, 'native_updates/'+donor+'.tsv.gz'))).withReader('UTF-8') { reader ->
    assert reader.readLine().split('\t') as List == ['object_id','v33_class','qc_typing_eligible','qc_nucleus_eligible','typing_route','qc_reasons','prior_conflict_rule']
    String line
    while ((line=reader.readLine())!=null) {
        def (id, oldClass, typing, nuclear, route, reason, conflict) = line.split('\t',-1)
        def c=byUUID.remove(id)
        assert c && c.pathClass.toString()==oldClass
        def meta=c.metadata
        boolean eligible=typing=='True'
        assert !eligible || nuclear=='False' || c.nucleusROI != null
        setMeta(meta,'qc_typing_eligible',typing)
        setMeta(meta,'qc_nucleus_eligible',nuclear)
        setMeta(meta,'eligibility_route',route)
        if (route!='prior_reviewed_call') {
            setMeta(meta,'prior_qc_class',oldClass)
            setMeta(meta,'prior_excluded_reason',meta.get('excluded_reason'))
            setMeta(meta,'excluded_reason',reason)
        }
        if (eligible && route!='prior_reviewed_call') {
            c.setPathClass(pending)
            setMeta(meta,'phenotype_label','Unresolved identity')
            setMeta(meta,'prior_conflict_rule',conflict)
            setMeta(meta,'status','awaiting_type_resolution')
        }
        if (nuclear=='False' && c.measurementList.containsKey('Typing Ki67_pos')) {
            c.measurementList.put('Typing Ki67_pos',Double.NaN)
            c.measurementList.close()
        }
        expected[id]=[c.pathClass.toString(),eligible,nuclear=='True',c]
    }
}
assert byUUID.isEmpty()
hierarchy.fireHierarchyChangedEvent(this)
dest.saveImageData(input)
input.close()
def saved=dest.readHierarchy()
assert saved.annotationObjects*.ID.toSet()==annotationIds
def counts=[:].withDefault{0}
saved.cellObjects.each { cell ->
    def rec=expected.remove(cell.ID.toString())
    assert rec && cell.pathClass.toString()==rec[0]
    assert cell.metadata.get('qc_typing_eligible').toBoolean()==rec[1]
    assert cell.metadata.get('qc_nucleus_eligible').toBoolean()==rec[2]
    assert rec[2] || Double.isNaN(cell.measurementList.get('Typing Ki67_pos'))
    def before=rec[3]
    assert cell.parent.ID==before.parent.ID && cell.ROI.geometry.equalsExact(before.ROI.geometry)
    assert (cell.nucleusROI==null)==(before.nucleusROI==null)
    if (cell.nucleusROI!=null) assert cell.nucleusROI.geometry.equalsExact(before.nucleusROI.geometry)
    counts[cell.pathClass.toString()]++
}
assert expected.isEmpty()
new File(folder,'native_verification/'+donor+'.json').text=GsonTools.getInstance(true).toJson([donor:donor,annotations:annotationIds.size(),classes:counts])
