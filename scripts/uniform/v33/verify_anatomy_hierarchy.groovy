import qupath.lib.io.GsonTools
import qupath.lib.projects.ProjectIO
import java.awt.image.BufferedImage
import java.util.zip.GZIPInputStream

def (source, target, work, tag) = args
def read = { path -> ProjectIO.loadProject(new File(path),BufferedImage.class).imageList.find{it.imageName==tag}.readHierarchy() }
def baseline=read(source), saved=read(target)
def folder=new File(work,"endocrine/"+tag)
def revised=["Islet","EndocrineSingle","EndocrineCluster","Core and 20 um peri region"] as Set
def marker=new File(work,"vascular/"+tag+"/marker.json")
if(marker.isFile()){
    def layer=GsonTools.getInstance().fromJson(marker.text,Map).layer
    revised.add([cd34:"CD34 sensitive",pdpn:"Lymphatic"][layer])
}
def fixed = { hierarchy -> hierarchy.annotationObjects.findAll { !revised.contains(it.pathClass?.toString()) }.collectEntries { [(it.ID):it] } }
def original=fixed(baseline), finalObjects=fixed(saved)
assert finalObjects.size()==original.size()
finalObjects.each { id,obj ->
    def prev=original[id]
    assert prev && obj.pathClass==prev.pathClass && obj.name==prev.name && obj.ROI.geometry.equalsExact(prev.ROI.geometry)
}
["Tissue","Analysis Tissue","Visible image field","5 µm inset"].each{ name ->
    assert finalObjects.values().count { it.pathClass?.toString()==name }==1
}
def cells=baseline.cellObjects.collectEntries{[(it.ID):it]}
def counted=cells.size()
saved.cellObjects.each { cell ->
    def before=cells.remove(cell.ID)
    assert before && cell.pathClass==before.pathClass && cell.ROI.geometry.equalsExact(before.ROI.geometry)
    assert (cell.nucleusROI==null)==(before.nucleusROI==null)
    if(cell.nucleusROI!=null) assert cell.nucleusROI.geometry.equalsExact(before.nucleusROI.geometry)
    for(key in ["edge_adjusted_physical_eligible","edge_adjusted_nucleus_eligible","phenotype_label","release_rule_version"]){
        assert cell.metadata.get(key)==before.metadata.get(key)
    }
}
assert cells.isEmpty()
def cores=saved.annotationObjects.findAll { it.pathClass?.toString() in ["Islet","EndocrineSingle","EndocrineCluster"] }.collectEntries{ [(it.ID.toString()):it] }
def total=cores.size(), incomplete=0
new GZIPInputStream(new FileInputStream(new File(folder,"native_cores.tsv.gz"))).withReader("UTF-8"){ r ->
    assert r.readLine().split('\t').toList()==["object_id","old_name","new_name","new_class","corrected_core_complete","wkb"]
    String row
    while((row=r.readLine())!=null){
        def (id,oldName,name,cls,complete,geom)=row.split('\t',-1)
        def core=cores.remove(id)
        assert core && core.name==name && core.pathClass.toString()==cls && core.metadata.get("core_complete")==complete
        if(complete=="False")incomplete++
    }
}
assert cores.isEmpty()
new File(folder,"edge_cell_readback.json").text=GsonTools.getInstance(true).toJson(
    [donor:tag,cells:counted,cores:total,edge_incomplete:incomplete,preserved_annotations:finalObjects.size()])+"\n"
