// Write the whole-cell outlines of the listed cells of one donor, read from a QuPath project without saving it.
// Arguments: the project folder, the donor (image name), a gzipped list of cell UUIDs (one header line) and the
// gzipped TSV to write: cell_uuid, the outline as WKB hex in level-0 image pixels, its area in pixels.
import java.awt.image.BufferedImage
import java.util.zip.GZIPInputStream
import java.util.zip.GZIPOutputStream
import qupath.lib.projects.ProjectIO
import org.locationtech.jts.io.WKBWriter

def (folder, tag, listFile, destination) = args
def wanted = new GZIPInputStream(new FileInputStream(listFile)).withReader('UTF-8') { r -> r.readLines().drop(1).findAll { it } } as Set
def entry = ProjectIO.loadProject(new File(folder, 'project.qpproj'), BufferedImage).imageList.find { it.imageName == tag }
assert entry : tag
def image = entry.readImageData(), h = image.hierarchy
def writer = new WKBWriter()
int found = 0
def partial = new File(destination + '.partial')
new GZIPOutputStream(new BufferedOutputStream(new FileOutputStream(partial))).withWriter('UTF-8') { out ->
    out.write('cell_uuid\tcell_wkb_hex\tarea_px\n')
    h.cellObjects.each { c ->
        def id = c.ID.toString()
        if (!wanted.contains(id)) return
        def g = c.ROI.geometry
        assert g.valid && g.area > 0 : [tag, id]
        out.write([id, WKBWriter.toHex(writer.write(g)), g.area].join('\t') + '\n')
        found++
    }
}
assert found == wanted.size() : [tag, found, wanted.size()]
assert partial.renameTo(new File(destination))
image.server.close()
System.exit(0)
