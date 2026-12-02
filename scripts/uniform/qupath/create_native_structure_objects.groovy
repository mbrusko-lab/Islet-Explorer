// Reclassify the current v32 donor from its registered full-resolution OME image.
// All five layers are validated before any existing annotations are replaced.
import qupath.lib.io.GsonTools
import java.nio.file.Files

def project=getProject()
def entry=getProjectEntry()
if (entry==null || project==null) throw new IllegalStateException('Open a v32 donor image first.')
def root=project.path.parent.toFile()
def method=new File(root,'review/method')
def config=GsonTools.getInstance().fromJson(new File(method,'runtime.json').text,Map)
def priors=new File(root,'review/inputs/'+entry.getMetadataValue('Donor'))
def uris=entry.serverBuilder.URIs
if (uris.size()!=1) throw new IllegalArgumentException('Expected one original donor OME image.')
def slide=new File(uris.first())
def temp=Files.createTempDirectory('native-qupath-structures-').toFile()
def execute={List args->
    def log=new File(temp,'command.log')
    def process=new ProcessBuilder(args.collect { it.toString() }).redirectErrorStream(true).redirectOutput(log).start()
    if (process.waitFor()!=0) throw new IOException(log.text.takeRight(3000))
}
try {
    execute([config.python,new File(method,'native_structure_objects.py'),slide,priors,temp])
    ['nerve','cd31','cd34','pdpn','collagen'].each { key ->
        execute([new File(method,'polygonize'),new File(temp,key+'.tif'),new File(temp,key+'.wkb')])
    }
    def replaceLayers=new GroovyShell(this.class.classLoader).evaluate(new File(method,'native_structure_hierarchy.groovy'))
    def result=replaceLayers(getCurrentHierarchy(),temp,false)
    println 'Created native-resolution annotations for '+entry.imageName+' '+result.counts
} finally { temp.deleteDir() }
