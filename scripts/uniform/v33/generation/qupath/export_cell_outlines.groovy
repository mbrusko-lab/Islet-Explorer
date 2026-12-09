// Write the whole-cell outlines of the listed cells of one donor, read from a QuPath project without saving it.
// Arguments: project folder, donor, gzip UUID list, gzip output, certified entry ID, optional native bounds TSV.
import java.awt.image.BufferedImage
import java.util.zip.GZIPInputStream
import java.util.zip.GZIPOutputStream
import qupath.lib.projects.ProjectIO
import org.locationtech.jts.geom.Envelope
import org.locationtech.jts.index.strtree.STRtree
import org.locationtech.jts.io.WKBWriter

def (folder, tag, listFile, destination, entryId, boundsFile) = args
def wanted = new GZIPInputStream(new FileInputStream(listFile)).withReader('UTF-8') { r -> r.readLines().drop(1).findAll { it } } as Set
def entry = ProjectIO.loadProject(new File(folder, 'project.qpproj'), BufferedImage).imageList.find { it.imageName == tag }
assert entry && entry.entryPath.toFile().name==entryId : [tag,entryId]
def bounds = new STRtree()
if(boundsFile!='-'){
    new File(boundsFile).withReader('UTF-8'){r->
        assert r.readLine()=='xmin\tymin\txmax\tymax'
        String line
        while((line=r.readLine())!=null){
            def v=line.split('\t')*.toDouble()
            assert v.size()==4 && v[0]<v[2] && v[1]<v[3]
            bounds.insert(new Envelope(v[0],v[2],v[1],v[3]),true)
        }
    }
}
bounds.build()
def image = entry.readImageData(), h = image.hierarchy
def writer = new WKBWriter()
int found = 0
def partial = new File(destination + '.partial')
new GZIPOutputStream(new BufferedOutputStream(new FileOutputStream(partial))).withWriter('UTF-8') { out ->
    out.write('cell_uuid\tcell_wkb_hex\tarea_px\n')
    h.cellObjects.each { c ->
        def id = c.ID.toString()
        def roi=c.ROI, listed=wanted.contains(id)
        if(!listed && (boundsFile=='-' || bounds.query(new Envelope(
                roi.boundsX,roi.boundsX+roi.boundsWidth,roi.boundsY,roi.boundsY+roi.boundsHeight)).isEmpty()))return
        def g = roi.geometry
        assert g.valid && g.area > 0 : [tag, id]
        out.write([id, WKBWriter.toHex(writer.write(g)), g.area].join('\t') + '\n')
        if(listed)found++
    }
}
assert found == wanted.size() : [tag, found, wanted.size()]
assert partial.renameTo(new File(destination))
image.server.close()
System.exit(0)
