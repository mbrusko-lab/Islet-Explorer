// Read padded native crops through the same QuPath pixel model as the whole-slide classifier.
import qupath.opencv.ml.pixel.PixelClassifiers
import qupath.lib.images.ImageData
import qupath.lib.images.servers.ImageServers
import qupath.lib.regions.RegionRequest
import qupath.opencv.ml.pixel.PixelClassifierTools
import java.awt.image.BufferedImage
import javax.imageio.ImageIO

def root = new File(args[0])
def models = new File(args[1])
def classifiers = [Nerve: 'Nerve', Capillary: 'Capillary', Lymphatic: 'Lymphatics'].collectEntries { key, name ->
    [key, PixelClassifiers.readClassifier(new File(models, name + '.json').toPath())]
}
root.eachDir { donor ->
    donor.eachFileMatch(~/.*_input[.]ome[.]tif/) { input ->
        def prefix = input.name.replace('_input.ome.tif', '')
        def target = new File(donor, prefix + '_classifier.png')
        if (!target.exists()) {
            def server = ImageServers.buildServer(input.toURI())
            try {
                def data = new ImageData(server, ImageData.ImageType.FLUORESCENCE)
                def labelServer = PixelClassifierTools.createPixelClassificationServer(data, classifiers[prefix.split('_')[0]])
                try {
                    def plane = labelServer.readRegion(RegionRequest.createInstance(labelServer.getPath(), 1d, 20, 20, 256, 256))
                    def gray = new BufferedImage(256, 256, BufferedImage.TYPE_BYTE_GRAY)
                    for (int y=0; y<256; ++y)
                        for (int x=0; x<256; ++x)
                            gray.raster.setSample(x, y, 0, plane.raster.getSample(x,y,0) == 1 ? 255 : 0)
                    ImageIO.write(gray, 'png', target)
                } finally { labelServer.close() }
            } finally { server.close() }
        }
    }
}
