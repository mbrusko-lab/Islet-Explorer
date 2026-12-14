import org.locationtech.jts.algorithm.MinimumBoundingCircle
import org.locationtech.jts.algorithm.MinimumDiameter
import org.locationtech.jts.geom.Envelope
import org.locationtech.jts.index.strtree.STRtree
import org.locationtech.jts.operation.distance.IndexedFacetDistance
import org.locationtech.jts.operation.overlayng.OverlayNG
import org.locationtech.jts.operation.overlayng.OverlayNGRobust
// Return the same routine for in-memory application and independent checks on a freshly opened project.
return {image,hierarchy,features,tag,boolean verify,measurementCores->
    def listed=hierarchy.annotationObjects
    // The objects of the scientific tables, by the class they have there: the endocrine classes, and objects cut by the
    // acquisition edge with their served class (metadata). Objects without a QC-passing endocrine intra cell are not
    // in them (object call).
    def types=['Islet','EndocrineCluster','EndocrineSingle']
    def physical={o->def l=o.pathClass?.toString();l in types?l:(l=='Excluded - acquisition edge'?o.metadata['served_class_20261204']:null)}
    def endocrine=listed.findAll{physical(it)!=null}.collectEntries{[(it.ID.toString()):it]}
    def bands=listed.findAll{it.pathClass?.toString()=='Core and 20 um peri region'}.collectEntries{[(it.name):it]}
    assert endocrine.keySet()==features.keySet()
    int nBands=0,nIslets=0
    def pc=image.server.pixelCalibration;double um=pc.getAveragedPixelSizeMicrons(),areaScale=pc.pixelWidthMicrons*pc.pixelHeightMicrons
    def calibration=features.values().first()
    assert Math.abs(pc.pixelWidthMicrons-calibration.pixel_width_um.toDouble())<1e-9 && Math.abs(pc.pixelHeightMicrons-calibration.pixel_height_um.toDouble())<1e-9
    String unit=pc.pixelWidthUnit
    def artifacts=new STRtree()
    listed.findAll{it.pathClass?.toString()=='Artifact' && it.ROI?.isArea()}.each{def g=it.ROI.geometry;artifacts.insert(g.envelopeInternal,g)}
    artifacts.build()
    def eq={double a,double b->(Double.isNaN(a)&&Double.isNaN(b)) || Math.abs(a-b)<=Math.max(0.0001d,Math.abs(b)*0.000003d)}
    def property={ob,String key,String val->if(verify){assert (ob.metadata[key]?:'')==val}else if(val)ob.metadata.put(key,val);else ob.metadata.remove(key)}
    def measure={ob,String key,double value->def ml=ob.measurementList;if(verify){assert ml.containsKey(key)&&eq(ml.get(key),value):[tag,ob.name,key,ml.get(key),value]}else ml.put(key,value)}
    def islets=endocrine.values().findAll{physical(it)=='Islet'}
    def geometry={ob->measurementCores[ob.ID.toString()]?:ob.ROI.geometry}
    def centroid={ob->measurementCores[ob.ID.toString()]?.centroid?.coordinate ?:
        new org.locationtech.jts.geom.Coordinate(ob.ROI.centroidX,ob.ROI.centroidY)}
    endocrine.each{id,ob->
        def row=features[id],roi=ob.ROI,g=geometry(ob),kind=ob.name.split('_')[0]
        assert ob.name==row.name && physical(ob)==row.object_class:[tag,ob.name,physical(ob),row.object_class]
        double expectedArea=row.core_area_um2.toDouble()
        assert Math.abs(g.area*areaScale-expectedArea)<=Math.max(0.03d,(0.014*g.length+0.1)*areaScale)
        def coreKids=ob.childObjects.findAll{it.isCell()}
        assert coreKids.size()==row.core_all.toInteger()
        measure(ob,kind+': UID',ob.name.split('_')[1].toDouble())
        measure(ob,'Whole cells',coreKids.size());measure(ob,'Assigned cells without nucleus',coreKids.count{it.nucleusROI==null})
        measure(ob,'Mean caliper diameter '+unit,0.5*(2*new MinimumBoundingCircle(g).radius+new MinimumDiameter(g).length)*um)
        def parts=artifacts.query(g.envelopeInternal)
        measure(ob,'Artifact overlap '+unit+'^2',parts.isEmpty()?0d:OverlayNGRobust.overlay(g,OverlayNGRobust.union(parts),OverlayNG.INTERSECTION).area*areaScale)
        measure(ob,'Intra area '+unit+'^2',expectedArea)
        measure(ob,'Physical analysis cells in intra region',row.core_physical.toDouble());measure(ob,'Nuclear analysis cells in intra region',row.core_nuclear.toDouble())
        property(ob,'core_complete',row.core_complete.toLowerCase())
        if(kind=='Islet'){
            nIslets++;double bestC=Double.NaN,bestE=Double.NaN,window=3000d/um;def boundary=new IndexedFacetDistance(g)
            def bounds=new Envelope(g.envelopeInternal);bounds.expandBy(window)
            def center=centroid(ob)
            islets.each{other->
                if(other.is(ob)||roi.imagePlane!=other.ROI.imagePlane)return
                def at=centroid(other),otherGeometry=geometry(other)
                double dx=at.x-center.x,dy=at.y-center.y
                if(Math.abs(dx)<=window && Math.abs(dy)<=window){double d=Math.hypot(dx,dy)*um;if(Double.isNaN(bestC)||d<bestC)bestC=d}
                if(bounds.intersects(otherGeometry.envelopeInternal)){double d=boundary.distance(otherGeometry)*um;if(d<=3000 && (Double.isNaN(bestE)||d<bestE))bestE=d}
            }
            ['centroid':bestC,'edge':bestE].each{k,val->
                String source=row['nearest_islet_'+k+'_um'];double reference=source?source.toDouble():Double.NaN
                assert (Double.isNaN(val)&&Double.isNaN(reference))||Math.abs(val-reference)<0.025d:[tag,ob.name,k,val,reference]
                measure(ob,'Nearest islet '+k+' distance '+unit,val)
                property(ob,'nearest_'+k+'_islet_uuid',row['nearest_'+k+'_islet_uuid'])
            }
        }
        // An object cut by the acquisition edge shows no band (owner, 2026-12-08).
        if(ob.pathClass?.toString()=='Excluded - acquisition edge'){assert !bands.containsKey(ob.name+'_exp20um')}
        else if(kind!='Single'){
            nBands++;def band=bands[ob.name+'_exp20um'];assert band
            double unionArea=row.union_area_um2.toDouble(),observed=band.ROI.geometry.area*areaScale
            assert Math.abs(observed-unionArea)<=Math.max(0.03d,(0.014*band.ROI.geometry.length+0.1)*areaScale):[tag,ob.name,observed,unionArea]
            property(band,'parent_core_uuid',id);property(band,'parent_core_name',ob.name);property(band,'core_complete',row.core_complete.toLowerCase())
            property(band,'neighborhood_complete_20',row.neighborhood_complete_20.toLowerCase())
            measure(band,kind+': UID',ob.name.split('_')[1].toDouble())
            measure(band,'Intra plus peri area '+unit+'^2',unionArea);measure(band,'Peri area '+unit+'^2',row.peri_area_um2.toDouble())
            measure(band,'Physical analysis cells in peri',row.peri_physical.toDouble());measure(band,'Nuclear analysis cells in peri',row.peri_nuclear.toDouble())
        }
    }
    assert bands.size()==nBands
    return [cores:endocrine.size(),bands:nBands,islets:nIslets,nearest_window_um:3000]
}
