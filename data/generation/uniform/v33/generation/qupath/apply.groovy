// Write this generation's endocrine object call into one donor's hierarchy (phase 'apply'), or check it on a fresh
// open (phase 'native-measures'). Derived from the served generation's apply.groovy
// (output/v33_recompute_20261204/qupath), which removed twelve retired clusters. This version:
//   - gives each served object its final class and name, and removes the measurements of the class it left;
//   - adds the 20 um band of an object that becomes a counted Islet or Cluster and removes the band of one that does not
//     (an object cut by the acquisition edge shows no band; owner, 2026-12-08);
//   - moves cells to the parents the scientific tables give them, and the cells of the bands of edge-cut objects to the
//     parents the app shows them with (qupath_step.edge_band_view);
//   - writes this generation's edge-adjusted eligibilities (cell metadata) on the cells whose image edge changed them;
//   - shows an object that is not counted with a class that says why, and records object_disposition and its served
//     class and name in its metadata. An object without a QC-passing endocrine intra cell ('Excluded - no
//     QC-passing endocrine cell') or that the owner identifies as a staining artifact ('Excluded - staining artifact')
//     keeps its name, outline and UUID, holds no cells, has no band and loses its served measurements. An object cut by
//     the acquisition edge ('Excluded - acquisition edge') keeps its served class (in metadata), name, scientific
//     outline, cells and measurements; its presentation has no rings or band;
//   - gives a counted Single whose outline held other cells the whole-cell outline of its one qualifying cell (the
//     display geometry step replaces the outline; outline_cell_uuid names the cell) and moves the other cells out;
//   - records each object's count of QC-passing endocrine intra cells;
//   - recomputes the cells' signed distances to the objects of each endocrine class in the scientific tables (edge-cut
//     objects by their served class) and to the bands it shows.
// The display geometry and measurement scripts it calls are vendored beside it.
import java.awt.image.BufferedImage
import java.util.zip.GZIPInputStream
import qupath.lib.io.GsonTools
import qupath.lib.projects.ProjectIO
import qupath.lib.objects.PathObjectTools
import qupath.lib.objects.PathObjects
import qupath.lib.objects.classes.PathClass
import qupath.lib.roi.GeometryTools
import org.locationtech.jts.geom.Coordinate
import org.locationtech.jts.geom.Location
import org.locationtech.jts.geom.util.AffineTransformation
import org.locationtech.jts.geom.util.GeometryCombiner
import org.locationtech.jts.algorithm.locate.IndexedPointInAreaLocator
import org.locationtech.jts.io.WKBReader
import org.locationtech.jts.operation.distance.IndexedFacetDistance
import org.locationtech.jts.operation.union.UnaryUnionOp

def (folder,tag,destination,phase)=args
def dest=new File(destination), json=GsonTools.getInstance(true)
def cfg=json.fromJson(new File(dest,'inputs/'+tag+'.json').text,Map)
def entry=ProjectIO.loadProject(new File(folder,'project.qpproj'),BufferedImage).imageList.find{it.imageName==tag}
def image=entry.readImageData(), h=image.hierarchy, pc=image.server.pixelCalibration
assert tag==cfg.donor && pc.hasPixelSizeMicrons() && phase in ['apply','native-measures']
boolean verify=phase!='apply'
double sx=pc.pixelWidthMicrons, sy=pc.pixelHeightMicrons
String unit=pc.pixelWidthUnit
final String NONE='no_qc_endocrine_cell', ARTIFACT='staining_artifact', MERGED='merged_into_core', EDGE='acquisition_edge_cut', bandClass='Core and 20 um peri region'
// An object that is not counted shows a class that says why (grey: no qualifying cell; olive: staining artifact;
// lavender: acquisition edge).
def excluded=[(NONE):'Excluded - no QC-passing endocrine cell',(ARTIFACT):'Excluded - staining artifact',
              (MERGED):'Excluded - merged into another core',(EDGE):'Excluded - acquisition edge']
def excludedClass=[(NONE):PathClass.fromString(excluded[NONE],-8355712),(ARTIFACT):PathClass.fromString(excluded[ARTIFACT],-8355840),
                   (MERGED):PathClass.fromString(excluded[MERGED],-10066330),(EDGE):PathClass.fromString(excluded[EDGE],-4161281)]
def types=['Islet','EndocrineCluster','EndocrineSingle'], banded=['Islet','EndocrineCluster']
def kind=['Islet':'Islet','EndocrineCluster':'Cluster','EndocrineSingle':'Single']
def label={it?.pathClass?.toString()?:''}
// The class an object has in the scientific tables: its own, or for an edge-cut object its served class.
def physical={o->def l=label(o);l in types?l:(l==excluded[EDGE]?o.metadata['served_class_20261204']:null)}
def isObject={label(it) in types || label(it) in excluded.values()}
// Interior rings of a geometry's polygons; an endocrine object shows none in any phase (owner, 2026-12-08/09).
def ringsOf={g->(0..<g.numGeometries).sum(0){i->def p=g.getGeometryN(i);p instanceof org.locationtech.jts.geom.Polygon?p.numInteriorRing:0}}
int excludedDisplayFills=0
def ann=h.annotationObjects, cells=h.cellObjects, byCell=cells.collectEntries{[(it.ID.toString()):it]}
def cores=ann.findAll(isObject).collectEntries{[(it.ID.toString()):it]}
def bandOf=ann.findAll{label(it)==bandClass}.collectEntries{[(it.metadata['parent_core_uuid']):it]}
def tissue=ann.findAll{label(it)=='Tissue'}
assert tissue.size()==1 && cells.size()==byCell.size() && bandOf.size()==ann.count{label(it)==bandClass}
def objects=cfg.objects, callOf=objects.collectEntries{[(it.object_uuid):it]}
assert objects*.object_uuid.toSet()==cores.keySet():[tag,'the call and the hierarchy name different objects']
def gone={it.disposition in [NONE,ARTIFACT,MERGED]}
def edge={it.disposition==EDGE}
def counted={!gone(it) && !edge(it)}
def finalBanded={counted(it) && it.final_class in banded}
def newBand={finalBanded(it) && !(it.served_class in banded)}
def lostBand={it.served_class in banded && !finalBanded(it)}
// Measurements and metadata that describe a served object; the measurement script writes those of the final class.
def objectMeasures=['Whole cells','Assigned cells without nucleus','Mean caliper diameter '+unit,'Artifact overlap '+unit+'^2',
                    'Intra area '+unit+'^2','Physical analysis cells in intra region','Nuclear analysis cells in intra region']
def isletMeasures=['Nearest islet centroid distance '+unit,'Nearest islet edge distance '+unit]
def isletMetadata=['nearest_centroid_islet_uuid','nearest_edge_islet_uuid']
def callMetadata={r->
    def m=['qc_endocrine_core_cells':((long)r.qc_endocrine_core_cells).toString()]
    if(!counted(r) || r.final_class!=r.served_class){m.served_class_20261204=r.served_class;m.served_name_20261204=r.served_name}
    if(!counted(r))m.object_disposition=r.disposition
    if(r.outline_cell_uuid)m.outline_cell_uuid=r.outline_cell_uuid
    if(r.merged_into_uuid)m.merged_into_uuid=r.merged_into_uuid
    m
}
def display=[:]
new GZIPInputStream(new FileInputStream(cfg.precision)).withReader('UTF-8'){r->
    assert r.readLine()=='object_id\tregion\tsource_wkb_hex\tdisplay_wkb_hex'
    String l
    while((l=r.readLine())!=null){def v=l.split('\t',-1);if(v[1]=='combined')display[v[0]]=v[3]}
}
if(!verify){
    objects.each{r->
        def o=cores[r.object_uuid]
        assert label(o)==r.served_class && o.name==r.served_name && !o.metadata.containsKey('object_disposition'):[tag,r.object_uuid,label(o),o.name]
        assert !edge(r) || (r.final_class==r.served_class && r.final_name==r.served_name && !r.outline_cell_uuid):[tag,r.served_name,'edge']
        assert bandOf.containsKey(r.object_uuid)==(r.served_class in banded):[tag,r.served_name,'band']
        assert gone(r) || r.final_class!=r.served_class || r.final_name==r.served_name:[tag,r.served_name,'renamed without a class change']
    }
    // 1. Bands for objects that become Islets or Clusters, from the display geometry of their intra-plus-peri region.
    def reader=new WKBReader(GeometryTools.getDefaultFactory())
    def constructor=qupath.lib.roi.GeometryROI.getDeclaredConstructor(org.locationtech.jts.geom.Geometry,qupath.lib.regions.ImagePlane)
    constructor.setAccessible(true)
    objects.findAll(newBand).each{r->
        assert display[r.object_uuid]:[tag,r.final_name,'no display geometry']
        def g=reader.read(WKBReader.hexToBytes(display[r.object_uuid]))
        assert g.valid && !g.empty:[tag,r.final_name]
        def band=PathObjects.createAnnotationObject(constructor.newInstance(g,cores[r.object_uuid].ROI.imagePlane),PathClass.fromString(bandClass))
        band.setID(UUID.fromString(r.band_uuid));band.setName(r.final_name+'_exp20um')
        h.rootObject.addChildObject(band);bandOf[r.object_uuid]=band
    }
    // 2. Cells move to the parents the scientific tables give them; a peri parent is named by its core's UUID.
    def parent={k,id->assert k in ['core','peri','tissue'];k=='tissue'?tissue.first():k=='core'?cores[id]:bandOf[id]}
    cfg.parents.each{r->
        def c=byCell[r.cell_uuid], old=parent(r.previous_native_parent_kind,r.previous_display_parent), target=parent(r.final_native_parent_kind,r.final_display_parent)
        assert c && old && target && c.parent.is(old):[tag,r.cell_uuid,r.previous_display_parent,c?.parent?.ID]
        assert (c.metadata['islet_name']?:'')==r.previous_display_name && (c.metadata['cell_region']?:'')==r.previous_display_region:[tag,r.cell_uuid]
        assert r.final_native_parent_kind!='core' || (callOf[r.final_display_parent] && !gone(callOf[r.final_display_parent])):[tag,r.cell_uuid]
        if(!target.is(old))target.addChildObject(c)
        ['islet_name':r.final_display_name,'cell_region':r.final_display_region].each{k,v->if(v)c.metadata.put(k,v);else c.metadata.remove(k)}
    }
    // 2b. Cells whose edge-adjusted eligibilities this generation's image edge changed hold this generation's.
    cfg.edge_flags.each{r->
        def c=byCell[r.cell_uuid]
        assert c && c.metadata['edge_adjusted_physical_eligible']==r.previous_physical && c.metadata['edge_adjusted_nucleus_eligible']==r.previous_nucleus:[tag,r.cell_uuid,'edge flags before']
        c.metadata.put('edge_adjusted_physical_eligible',r.final_physical);c.metadata.put('edge_adjusted_nucleus_eligible',r.final_nucleus)
    }
    // 3. Final classes and names. An object that is not counted shows its exclusion class and keeps its name.
    objects.each{r->
        def o=cores[r.object_uuid], ml=o.measurementList
        if(gone(r)){
            ml.removeAll((objectMeasures+isletMeasures+[kind[r.served_class]+': UID']) as String[])
            isletMetadata.each{o.metadata.remove(it)}
            // An object that is not counted keeps its native outline, shown without holes (display only; it holds
            // no cells and is in no served table).
            def g=o.ROI.geometry
            if(ringsOf(g)>0){
                def parts=(0..<g.numGeometries).collect{g.getGeometryN(it)}.findAll{it instanceof org.locationtech.jts.geom.Polygon}
                def shells=UnaryUnionOp.union(parts.collect{it.factory.createPolygon(it.exteriorRing)})
                assert shells.valid && !shells.empty && ringsOf(shells)==0:[tag,r.served_name,'excluded display fill']
                o.setROI(constructor.newInstance(shells,o.ROI.imagePlane));excludedDisplayFills++
            }
        }else if(r.final_class!=r.served_class){
            ml.remove(kind[r.served_class]+': UID')
            if(r.served_class=='Islet'){ml.removeAll(isletMeasures as String[]);isletMetadata.each{o.metadata.remove(it)}}
            o.setPathClass(PathClass.fromString(r.final_class));o.setName(r.final_name)
        }
        if(!counted(r))o.setPathClass(excludedClass[r.disposition])
        ml.close()
        callMetadata(r).each{k,v->o.metadata.put(k,v)}
    }
    // 4. Bands of objects that are no longer counted Islets or Clusters (their peri cells have moved); renamed bands.
    def removed=objects.findAll(lostBand).collect{r->
        def band=bandOf.remove(r.object_uuid)
        assert band && band.name==r.served_name+'_exp20um' && band.childObjects.isEmpty():[tag,r.served_name]
        band
    }
    objects.findAll{finalBanded(it) && it.served_class in banded && it.final_name!=it.served_name}.each{r->bandOf[r.object_uuid].setName(r.final_name+'_exp20um')}
    if(removed)h.removeObjects(removed,true)
    h.fireHierarchyChangedEvent(this)
}
def shell=new GroovyShell(this.class.classLoader)
def checkDisplay=shell.evaluate(new File(cfg.display_script)), checkFeatures=shell.evaluate(new File(cfg.feature_script))
def features=[:]
new GZIPInputStream(new FileInputStream(cfg.features)).withReader('UTF-8'){r->
    def f=r.readLine().split('\t',-1);String l
    while((l=r.readLine())!=null){def v=l.split('\t',-1);assert v.size()==f.size();def row=(0..<f.size()).collectEntries{[(f[it]):v[it]]};assert !features.containsKey(row.object_id);features[row.object_id]=row}
}
def displayProof=checkDisplay(h,new File(cfg.precision),verify)
def checked=checkFeatures(image,h,features,tag,verify,displayProof.measurementCores)
// The call as it now stands in the hierarchy, in both phases.
def anns=h.annotationObjects
def coresNow=anns.findAll(isObject).collectEntries{[(it.ID.toString()):it]}
def objectRings=coresNow.values().sum(0){ringsOf(it.ROI.geometry)}
assert objectRings==0:[tag,'object outlines with interior rings',coresNow.values().findAll{ringsOf(it.ROI.geometry)>0}*.name.take(5)]
def bandsNow=anns.findAll{label(it)==bandClass}.collectEntries{[(it.metadata['parent_core_uuid']):it]}
assert coresNow.keySet()==objects*.object_uuid.toSet() && bandsNow.size()==anns.count{label(it)==bandClass}
assert bandsNow.keySet()==objects.findAll(finalBanded)*.object_uuid.toSet()
def written=['qc_endocrine_core_cells','served_class_20261204','served_name_20261204','object_disposition','outline_cell_uuid','merged_into_uuid']
objects.each{r->
    def o=coresNow[r.object_uuid], names=o.measurementList.getNames(), held=o.childObjects.findAll{it.isCell()}
    if(gone(r)){
        assert label(o)==excluded[r.disposition] && o.name==r.served_name && held.isEmpty():[tag,r.served_name]
        assert !names.any{it in objectMeasures+isletMeasures || it.endsWith(': UID')} && !isletMetadata.any{o.metadata.containsKey(it)}:[tag,r.served_name]
    }else{
        assert label(o)==(edge(r)?excluded[EDGE]:r.final_class) && physical(o)==r.final_class && o.name==r.final_name:[tag,r.object_uuid,label(o),o.name]
        // A counted Single holds one cell; one that took its cell's outline holds that cell.
        if(counted(r) && r.final_class=='EndocrineSingle')assert held.size()==1:[tag,r.final_name,held.size(),'cells in a Single']
        if(r.outline_cell_uuid)assert held*.ID*.toString()==[r.outline_cell_uuid]:[tag,r.final_name,'outline cell']
        assert names.findAll{it.endsWith(': UID')}==[kind[r.final_class]+': UID']:[tag,r.final_name,names]
        if(r.final_class!='Islet')assert !names.any{it in isletMeasures} && !isletMetadata.any{o.metadata.containsKey(it)}:[tag,r.final_name]
        if(finalBanded(r))assert bandsNow[r.object_uuid].name==r.final_name+'_exp20um'
        if(newBand(r))assert bandsNow[r.object_uuid].ID.toString()==r.band_uuid
    }
    def expected=callMetadata(r)
    written.each{k->assert o.metadata[k]==expected[k]:[tag,o.name,k,o.metadata[k],expected[k]]}
}
// The cells whose edge-adjusted eligibilities changed hold this generation's (certify compares every cell's).
cfg.edge_flags.each{r->
    def c=byCell[r.cell_uuid]
    assert c && c.metadata['edge_adjusted_physical_eligible']==r.final_physical && c.metadata['edge_adjusted_nucleus_eligible']==r.final_nucleus:[tag,r.cell_uuid,'edge flags']
}
// Signed distances of every cell to the served objects of each endocrine class and to the bands.
def distances=[:]
for(String type in types+[bandClass]){
    String key='Signed distance to annotation with '+type+' '+unit
    def measured=cells.findAll{it.measurementList.containsKey(key)}
    def xf=AffineTransformation.scaleInstance(sx,sy)
    def parts=anns.findAll{type==bandClass?label(it)==bandClass:physical(it)==type}.collect{
        xf.transform(displayProof.measurementCores[it.ID.toString()]?:it.ROI.geometry)
    }
    def combined=parts.empty?null:GeometryCombiner.combine(parts)
    def facets=combined?new IndexedFacetDistance(combined):null, locator=combined?new IndexedPointInAreaLocator(combined):null
    if(locator)locator.locate(new Coordinate(0,0))
    def factory=GeometryTools.getDefaultFactory(), changed=new java.util.concurrent.atomic.LongAdder()
    measured.parallelStream().forEach{c->
        double value=Double.NaN
        if(combined){
            def roi=PathObjectTools.getROI(c,true), p=new Coordinate(roi.centroidX*sx,roi.centroidY*sy);combined.precisionModel.makePrecise(p)
            int pos=locator.locate(p);value=pos==Location.BOUNDARY?0d:facets.distance(factory.createPoint(p));if(pos==Location.INTERIOR)value= -value
        }
        def ml=c.measurementList;double previous=ml.get(key)
        if(verify){assert Double.compare(previous,value)==0||Math.abs(previous-value)<=Math.max(0.0001d,Math.abs(value)*0.000003d):[tag,c.ID,key,previous,value]}
        else{ml.put(key,value);ml.close();if(Double.compare(previous,ml.get(key))!=0)changed.increment()}
    }
    distances[type]=[rows:measured.size(),changed:changed.sum()]
}
if(!verify)entry.saveImageData(image)
def classes=objects.countBy{gone(it)?it.disposition:it.final_class}
def receipt=[donor:tag,phase:phase,cells:cells.size(),annotations:anns.size(),classes:classes,bands:bandsNow.size(),
             counted_classes:objects.findAll(counted).countBy{it.final_class},acquisition_edge_cut:objects.count(edge),
             excluded_classes:excluded,single_cell_outlines:objects.count{it.outline_cell_uuid},
             bands_added:objects.count(newBand),bands_removed:objects.count(lostBand),
             edge_bands_removed:objects.count{edge(it) && it.served_class in banded},
             class_changes:objects.count{!gone(it) && it.final_class!=it.served_class},
             no_qc_endocrine_cell:objects.count{it.disposition==NONE},staining_artifact:objects.count{it.disposition==ARTIFACT},
             changed_parents:verify?null:cfg.parents.size(),edge_flags:cfg.edge_flags.size(),shapes:displayProof.shapes,
             edge_display_fills:displayProof.edgeDisplayFills,excluded_display_fills:verify?null:excludedDisplayFills,
             object_rings:objectRings,features:checked,distances:distances]
def f=new File(dest,'receipts/'+tag+'.'+phase+'.json');def tmp=new File(f.toString()+'.partial');tmp.text=json.toJson(receipt);assert tmp.renameTo(f)
image.server.close();System.exit(0)
