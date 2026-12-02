import qupath.lib.projects.ProjectIO
import java.awt.image.BufferedImage
import java.util.zip.GZIPOutputStream
import org.locationtech.jts.io.WKBWriter

def project = ProjectIO.loadProject(new File(args[0]), BufferedImage.class)
def dir = new File(args[1])
def wkb = new WKBWriter()
args.drop(2).each { tag ->
    def entry = project.imageList.find { it.imageName == tag }
    def cells = entry.readHierarchy().detectionObjects
    def file = new File(dir, tag+'.tsv.gz')
    new PrintWriter(new BufferedWriter(new OutputStreamWriter(new GZIPOutputStream(new FileOutputStream(file)), 'UTF-8'))).withCloseable { writer ->
        writer.println('object_id\tv33_class\tcell_wkb\tnucleus_wkb')
        cells.each { c ->
            writer.println([c.ID,c.pathClass,WKBWriter.toHex(wkb.write(c.ROI.geometry)),
                c.nucleusROI == null ? '' : WKBWriter.toHex(wkb.write(c.nucleusROI.geometry))].join('\t'))
        }
    }
    println(tag+' '+cells.size())
    System.gc()
}
