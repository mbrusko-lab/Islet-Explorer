import java.util.zip.GZIPInputStream
import org.locationtech.jts.io.WKBReader
import qupath.lib.roi.GeometryTools

// QuPath 0.7 reads every serialized GeometryROI on its fixed 0.01-pixel grid in float32.
// Retain the original WKB and require the reopened editable ROI to equal the valid, cell-preserving grid representation.
return {hierarchy,file,boolean verify->
    def annotations=hierarchy.annotationObjects
    // The objects of the scientific tables: the endocrine classes, and objects cut by the acquisition edge, which keep
    // their outlines; the project shows no band for these (owner, 2026-12-08), so their intra-plus-peri rows are not
    // applied. Objects without a class are not in the tables (object call).
    def intra=annotations.findAll{it.pathClass?.toString() in ['Islet','EndocrineCluster','EndocrineSingle','Excluded - acquisition edge']}.collectEntries{[(it.ID.toString()):it]}
    def levels=annotations.findAll{it.pathClass?.toString()=='Core and 20 um peri region'}.collectEntries{[(it.name):it]}
    def reader=new WKBReader(GeometryTools.getDefaultFactory())
    // The public geometryToROI helper may simplify a single polygon to a float-backed PolygonROI.
    // GeometryROI's normal native serialization preserves the verified fixed-grid JTS shape without that second conversion.
    def constructor=qupath.lib.roi.GeometryROI.getDeclaredConstructor(org.locationtech.jts.geom.Geometry,qupath.lib.regions.ImagePlane)
    constructor.setAccessible(true)
    int consumed=0, unshown=0
    new GZIPInputStream(new FileInputStream(file)).withReader('UTF-8'){r->
        assert r.readLine()=='object_id\tregion\tsource_wkb_hex\tdisplay_wkb_hex'
        String line
        while((line=r.readLine())!=null){
            def values=line.split('\t',-1);assert values.size()==4
            def inner=intra[values[0]];assert inner
            if(values[1]=='combined' && inner.pathClass?.toString()=='Excluded - acquisition edge'){
                assert !levels.containsKey(inner.name+'_exp20um');unshown++;continue
            }
            def annotation=values[1]=='intra'?inner:levels[inner.name+'_exp20um'];assert annotation
            def geometry=reader.read(WKBReader.hexToBytes(values[3]))
            assert geometry.valid && !geometry.empty
            String source=Base64.encoder.encodeToString(WKBReader.hexToBytes(values[2]))
            if(verify)assert annotation.metadata['v33_scientific_geometry_wkb_base64']==source
            else{
                annotation.metadata.put('v33_scientific_geometry_wkb_base64',source)
                if(!(annotation.ROI.geometry.isValid() && (annotation.ROI.geometry.equalsNorm(geometry)||annotation.ROI.geometry.equalsTopo(geometry)))){
                    annotation.setROI(constructor.newInstance(geometry,annotation.ROI.imagePlane))
                }
            }
            assert annotation.ROI.geometry.valid && (annotation.ROI.geometry.equalsNorm(geometry)||annotation.ROI.geometry.equalsTopo(geometry)):[values[0],values[1],annotation.name,annotation.ROI.geometry.geometryType,geometry.geometryType,annotation.ROI.geometry.area,geometry.area]
            consumed++
        }
    }
    assert consumed==intra.size()+levels.size()
    assert unshown==intra.values().count{it.pathClass?.toString()=='Excluded - acquisition edge' && it.metadata['served_class_20261204'] in ['Islet','EndocrineCluster']}
    return consumed
}
