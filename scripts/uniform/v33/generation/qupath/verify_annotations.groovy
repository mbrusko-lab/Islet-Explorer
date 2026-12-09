// Compare one donor's edited hierarchy with the hierarchy it was copied from, independently of the edit script.
// Every annotation must remain at its parent with its expected class and name; outside the endocrine objects and
// their bands its shape must be unchanged; only the bands the object call names may be removed or added; the
// cells must all remain. An endocrine object keeps its outline, except a reshaped Single, a closed core and display-only
// ring fills of edge-cut and uncounted objects; no object outline keeps a ring. Derived from the served generation's
// verify_annotation_parents.groovy.
import java.awt.image.BufferedImage
import java.util.zip.GZIPInputStream
import org.locationtech.jts.algorithm.distance.DiscreteHausdorffDistance
import org.locationtech.jts.io.WKBReader
import org.locationtech.jts.operation.union.UnaryUnionOp
import qupath.lib.projects.ProjectIO
import qupath.lib.io.GsonTools
import qupath.lib.roi.GeometryTools
def (sourcePath,stagePath,tag,out)=args
def json=GsonTools.getInstance(true), root=new File(out)
def read={folder->ProjectIO.loadProject(new File(folder,'project.qpproj'),BufferedImage).imageList.find{it.imageName==tag}.readHierarchy()}
def old=read(sourcePath), fresh=read(stagePath)
def cfg=json.fromJson(new File(root,'inputs/'+tag+'.json').text,Map)
def label={it?.pathClass?.toString()?:''}
String NONE='no_qc_endocrine_cell', ARTIFACT='staining_artifact', MERGED='merged_into_core', EDGE='acquisition_edge_cut', bandClass='Core and 20 um peri region'
def excluded=[(NONE):'Excluded - no QC-passing endocrine cell',(ARTIFACT):'Excluded - staining artifact',
              (MERGED):'Excluded - merged into another core',(EDGE):'Excluded - acquisition edge']
def banded=['Islet','EndocrineCluster']
def calls=cfg.objects.collectEntries{[(it.object_uuid):it]}
def gone={it.disposition in [NONE,ARTIFACT,MERGED]}
def edited=[:], reader=new WKBReader(GeometryTools.getDefaultFactory())
new GZIPInputStream(new FileInputStream(cfg.precision)).withReader('UTF-8'){r->
    assert r.readLine()=='object_id\tregion\tsource_wkb_hex\tdisplay_wkb_hex'
    String line
    while((line=r.readLine())!=null){
        def values=line.split('\t',-1)
        if(values[1]=='intra' && calls[values[0]]?.core_geometry_edited)
            edited[values[0]]=reader.read(WKBReader.hexToBytes(values[3]))
    }
}
def finalClass={r->r.disposition in excluded.keySet()?excluded[r.disposition]:r.final_class}
def finalName={r->gone(r)?r.served_name:r.final_name}
// Counted Islets and Clusters keep a band; an object cut by the acquisition edge shows none (owner, 2026-12-08).
def keepsBand={r->!gone(r) && r.disposition!=EDGE && r.final_class in banded}
def source=old.annotationObjects, staged=fresh.annotationObjects.collectEntries{[(it.ID.toString()):it]}
assert staged.size()==fresh.annotationObjects.size() && fresh.cellObjects.size()==old.cellObjects.size()
def removed=source.findAll{label(it)==bandClass && !keepsBand(calls[it.metadata['parent_core_uuid']])}.collect{it.ID.toString()} as Set
def added=cfg.objects.findAll{keepsBand(it) && !(it.served_class in banded)}.collect{it.band_uuid} as Set
def sourceIds=source.collect{it.ID.toString()} as Set
def freshCells=fresh.cellObjects.collectEntries{[(it.ID.toString()):it]}
int checked=0, reshaped=0, renamed=0, reclassed=0, outlines=0, edgeFills=0, excludedFills=0
def ringsOf={g->(0..<g.numGeometries).sum(0){i->def p=g.getGeometryN(i);p instanceof org.locationtech.jts.geom.Polygon?p.numInteriorRing:0}}
source.each{o->
    String id=o.ID.toString()
    if(removed.contains(id)){assert !staged.containsKey(id):[tag,id];return}
    def n=staged[id]
    assert n && n.parent && o.parent && (o.parent.isRootObject()?n.parent.isRootObject():o.parent.ID==n.parent.ID):[tag,id,o.name]
    def r=calls[id]
    if(r!=null){
        assert label(o)==r.served_class && o.name==r.served_name:[tag,id,label(o),o.name]
        assert label(n)==finalClass(r) && n.name==finalName(r):[tag,id,label(n),n.name]
        if(r.outline_cell_uuid){
            // The Single's outline is its one cell's whole-cell outline, up to the 0.01-pixel display grid.
            def cell=freshCells[r.outline_cell_uuid], g=n.ROI.geometry
            assert cell && cell.parent?.ID==n.ID && n.childObjects.findAll{it.isCell()}.size()==1:[tag,id,'outline cell']
            assert g.valid && DiscreteHausdorffDistance.distance(g,cell.ROI.geometry)<=0.06:[tag,id,'outline differs from its cell']
            outlines++
        }else if(r.disposition==EDGE){
            def before=o.ROI.geometry, after=n.ROI.geometry
            def parts=(0..<before.numGeometries).collect{before.getGeometryN(it)}
            def shells=UnaryUnionOp.union(parts.collect{it.factory.createPolygon(it.exteriorRing)})
            assert after.valid && shells.equalsTopo(after):[tag,id,'edge display differs from original shells']
            if(parts.any{it.numInteriorRing>0})edgeFills++
        }else if(gone(r)){
            // An object that is not counted shows its native outline without holes (display only).
            def before=o.ROI.geometry, after=n.ROI.geometry
            if(ringsOf(before)>0){
                def parts=(0..<before.numGeometries).collect{before.getGeometryN(it)}.findAll{it instanceof org.locationtech.jts.geom.Polygon}
                def shells=UnaryUnionOp.union(parts.collect{it.factory.createPolygon(it.exteriorRing)})
                assert after.valid && shells.equalsTopo(after):[tag,id,'excluded display differs from original shells']
                excludedFills++
            }else assert before.equalsTopo(after):[tag,id,'object outline changed']
        }else if(r.core_geometry_edited){
            def g=n.ROI.geometry
            assert edited[id] && g.valid && g.equalsTopo(edited[id]):[tag,id,'edited core differs from certified display geometry']
        }else assert o.ROI.geometry.equalsTopo(n.ROI.geometry):[tag,id,'object outline changed']
        if(r.disposition==MERGED)
            assert r.merged_into_uuid && n.metadata['merged_into_uuid']==r.merged_into_uuid && staged.containsKey(r.merged_into_uuid):[tag,id,'merge lineage']
        if(label(n)!=label(o))reclassed++
        if(n.name!=o.name)renamed++
    }else if(label(o)==bandClass){
        def c=calls[o.metadata['parent_core_uuid']]
        assert c && label(n)==bandClass && n.name==finalName(c)+'_exp20um' && n.metadata['parent_core_uuid']==o.metadata['parent_core_uuid']:[tag,id,n.name]
        if(!o.ROI.geometry.equalsExact(n.ROI.geometry))reshaped++
    }else{
        assert label(n)==label(o) && n.name==o.name && o.ROI.geometry.equalsExact(n.ROI.geometry):[tag,id,label(o),o.name]
    }
    checked++
}
def appeared=staged.keySet()-sourceIds
assert appeared==added:[tag,appeared.size(),added.size()]
def holed=staged.values().findAll{calls.containsKey(it.ID.toString()) && ringsOf(it.ROI.geometry)>0}
assert holed.isEmpty():[tag,'object outlines with interior rings',holed*.name.take(5)]
appeared.each{id->
    def n=staged[id], c=calls[n.metadata['parent_core_uuid']]
    assert label(n)==bandClass && n.parent.isRootObject() && c && keepsBand(c) && c.band_uuid==id && n.name==c.final_name+'_exp20um':[tag,id]
}
assert checked+appeared.size()==staged.size() && source.size()-removed.size()==checked
def f=new File(root,'receipts/'+tag+'.annotations.json'), tmp=new File(f.toString()+'.partial')
tmp.text=json.toJson([donor:tag,annotations:staged.size(),checked:checked,removed:removed.sort(),added:appeared.sort(),
                      bands_reshaped:reshaped,objects_renamed:renamed,objects_reclassed:reclassed,outlines_from_cells:outlines,
                      edge_display_fills:edgeFills,excluded_display_fills:excludedFills,object_rings:0,
                      cells:fresh.cellObjects.size()])
assert tmp.renameTo(f)
System.exit(0)
