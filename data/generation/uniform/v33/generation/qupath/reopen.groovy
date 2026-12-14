// Reopen the saved hierarchy and read registered image pixels, independent of the edit process.
import java.awt.image.BufferedImage
import java.security.MessageDigest
import java.util.zip.GZIPOutputStream
import qupath.lib.projects.ProjectIO
import qupath.lib.io.GsonTools
import qupath.lib.regions.RegionRequest

def (folder, tag, destination, phase)=args
def base=new File(folder), dest=new File(destination), json=GsonTools.getInstance(true)
def acquisition=json.fromJson(new File(dest,'inputs/native-acquisitions.json').text,Map)[tag]
def e=ProjectIO.loadProject(new File(base,'project.qpproj'),BufferedImage).imageList.find{it.imageName==tag}
assert e && e.entryPath.toFile().name==acquisition.entry_id.toInteger().toString()
def image=e.readImageData(), server=image.server, h=image.hierarchy, pc=server.pixelCalibration
assert server.URIs.size()==1 && new File(server.URIs.first()).canonicalFile==new File(new URI(acquisition.uri)).canonicalFile
assert server.width==acquisition.width && server.height==acquisition.height && pc.hasPixelSizeMicrons()
def channels=server.metadata.channels*.name
assert channels==acquisition.channels:[tag,channels,acquisition.channels]
def pixels=server.readRegion(RegionRequest.createInstance(server.path,1d,(int)(server.width/2), (int)(server.height/2), 32,32,0,0)).raster
assert pixels.numBands==channels.size()
def label={it?.pathClass?.toString()?:''}
def types=['Islet','EndocrineCluster','EndocrineSingle']
// Objects that are not counted show a class that says why (object call). One cut by the acquisition edge keeps its
// served class (metadata) and cells, and shows its outer outline without rings or a band; one without a class (no QC-passing endocrine intra
// cell, or a staining artifact) holds nothing.
String EDGE_CLASS='Excluded - acquisition edge'
def UNCLASSED=['Excluded - no QC-passing endocrine cell','Excluded - staining artifact','Excluded - merged into another core']
def physical={o->def l=label(o);l in types?l:(l==EDGE_CLASS?o.metadata['served_class_20261204']:null)}
def ann=h.annotationObjects, cores=ann.findAll{physical(it)!=null}, bands=ann.findAll{label(it)=='Core and 20 um peri region'}
def kept=ann.findAll{label(it) in UNCLASSED}
def coreByName=cores.collectEntries{[(it.name):it]}
def bandParents=bands.collectEntries{[(it.ID):it.metadata['parent_core_uuid']]}
assert bandParents.size()==bands.size() && cores.size()==coreByName.size()
bands.each{o->def parent=coreByName[o.metadata['parent_core_name']];assert parent && o.name==parent.name+'_exp20um' && o.metadata['parent_core_uuid']==parent.ID.toString()}
def expectedOwners=cores.findAll{label(it) in ['Islet','EndocrineCluster']}*.ID*.toString().sort()
def bandOwners=bandParents.values().toList().sort()
assert bandOwners==expectedOwners:[tag,'band owner UUIDs do not match counted Islets and Clusters']
cores.findAll{label(it)==EDGE_CLASS}.each{o->
    def g=o.ROI.geometry
    assert g.valid && (0..<g.numGeometries).every{g.getGeometryN(it).numInteriorRing==0}:[tag,o.name,'edge display has rings']
}
def tissue=ann.findAll{label(it)=='Tissue'};assert tissue.size()==1
int cells=0
def writing=new File(dest,'receipts/'+tag+'.'+phase+'.cells.tsv.gz.partial'), result=new File(dest,'receipts/'+tag+'.'+phase+'.cells.tsv.gz')
new GZIPOutputStream(new BufferedOutputStream(new FileOutputStream(writing))).withWriter('UTF-8'){out->
    out.write('cell_uuid\tnative_class\tparent_kind\tparent_uuid\tassigned_name\tregion\tphysical\tnuclear\n')
    h.cellObjects.each{c->
        def p=c.parent, id=p?.ID?.toString()?:'', kind=label(p)
        if(kind in types || kind==EDGE_CLASS){kind='core'} else if(kind in UNCLASSED){kind='unclassed'} else if(bandParents.containsKey(p?.ID)){kind='peri';id=bandParents[p.ID]}else if(p==tissue.first()){kind='tissue';id=''}
        def row=[c.ID,label(c),kind,id,c.metadata['islet_name'],c.metadata['cell_region'],c.metadata['edge_adjusted_physical_eligible'],c.metadata['edge_adjusted_nucleus_eligible']]
        out.write(row.collect{it==null?'':it.toString()}.join('\t')+'\n');cells++
    }
}
assert writing.renameTo(result)
def objects=cores.collect{[uuid:it.ID.toString(),name:it.name,type:physical(it),shown:label(it),cells:it.childObjects.count{c->c.isCell()},
                           outline_cell_uuid:it.metadata['outline_cell_uuid']?:'',disposition:it.metadata['object_disposition']?:'']}
def pixelDig=MessageDigest.getInstance('SHA-256')
for(int b=0;b<pixels.numBands;b++)for(int y=0;y<32;y++)for(int x=0;x<32;x++){int v=pixels.getSample(x,y,b);pixelDig.update((byte)(v>>8));pixelDig.update((byte)v)}
def notServed=kept.collect{[uuid:it.ID.toString(),name:it.name,type:label(it),served_class:it.metadata['served_class_20261204'],
                            disposition:it.metadata['object_disposition'],cells:it.childObjects.count{c->c.isCell()},
                            qc_endocrine_core_cells:it.metadata['qc_endocrine_core_cells']]}
def rec=[donor:tag,cells:cells,annotations:ann.size(),cores:objects,unclassed:notServed,peri:bands.size(),band_owners:bandOwners,uri:server.URIs.first().toString(),channels:channels,pixel_width_um:pc.pixelWidthMicrons,pixel_height_um:pc.pixelHeightMicrons,registered_sample_sha256:pixelDig.digest().encodeHex().toString()]
if(phase=='owner'){
    String donor=e.getMetadataValue('Donor');assert donor==tag:[tag,donor]
    def fields=new File(base,'review/fields.tsv').readLines('UTF-8').drop(1).collect{it.split('\t',-1)}.findAll{it[0]==donor}
    assert fields && new File(base,'data/generation/Go to review field.groovy').isFile()
    assert fields.collect{it[1]+' / '+it[2]}.toSet().size()==fields.size()
    fields.each{r->assert r[3].toInteger()>=0 && r[3].toInteger()<server.width && r[4].toInteger()>=0 && r[4].toInteger()<server.height}
    rec.review_bookmarks=fields.size()
}
def f=new File(dest,'receipts/'+tag+'.'+phase+'.json')
def tmp=new File(f.toString()+'.partial');tmp.text=json.toJson(rec);assert tmp.renameTo(f)
server.close()
System.exit(0)
