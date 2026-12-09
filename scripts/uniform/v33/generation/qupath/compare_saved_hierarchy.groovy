import java.awt.image.BufferedImage
import java.security.MessageDigest
import org.locationtech.jts.io.WKBWriter
import qupath.lib.io.GsonTools
import qupath.lib.projects.ProjectIO

def (reference, owner, tag, entryId, destination) = args
def wkb = new WKBWriter(), json = GsonTools.getInstance()
def roi = { r ->
    r == null ? null : [r.getImagePlane().toString(), WKBWriter.toHex(wkb.write(r.getGeometry().norm()))]
}
def fingerprint = { folder ->
    def project = ProjectIO.loadProject(new File(folder, 'project.qpproj'), BufferedImage)
    def entries = project.imageList.findAll { it.imageName == tag }
    assert entries.size() == 1 && entries[0].entryPath.fileName.toString() == entryId : [tag, entryId]
    def hierarchy = entries[0].readHierarchy()
    def byId = new TreeMap(), rowHash = MessageDigest.getInstance('SHA-256')
    hierarchy.getFlattenedObjectList(null).each { o ->
        String id = o.isRootObject() ? 'root' : o.getID().toString()
        def parent = o.getParent()
        def m = o.getMeasurementList()
        def values = m.getNames().sort(false).collect { name ->
            [name, Long.toHexString(Double.doubleToLongBits(m.get(name)))]
        }
        def row = [id, o.getClass().getName(), o.getName(), o.getPathClass()?.toString(), o.isLocked(),
                   parent == null ? null : (parent.isRootObject() ? 'root' : parent.getID().toString()),
                   new TreeMap(o.getMetadata()), roi(o.getROI()), o.isCell() ? roi(o.getNucleusROI()) : null, values]
        assert byId.put(id, rowHash.digest(json.toJson(row).getBytes('UTF-8'))) == null : [tag, id]
    }
    def hash = MessageDigest.getInstance('SHA-256')
    byId.values().each { hash.update(it) }
    [sha256: hash.digest().encodeHex().toString(), objects: byId.size()]
}

def certified = fingerprint(reference), saved = fingerprint(owner)
def file = new File(destination), temporary = new File(destination + '.partial')
temporary.setText(json.toJson([schema: 'v33.qupath-hierarchy-content/1', donor: tag,
                               certified: certified, saved: saved, equal: certified == saved]), 'UTF-8')
assert temporary.renameTo(file)
System.exit(0)
