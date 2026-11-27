"""Generate review masks from native CD34 and compare them with frozen CD31 on the same Tissue grid."""
import argparse
import csv
import gzip
import json
import sys
from pathlib import Path
from xml.etree import ElementTree

import cv2
import numpy as np
from PIL import Image, ImageDraw
from skimage.filters import threshold_otsu
import tifffile


sys.path.insert(0, str(Path(__file__).resolve().parent / 'typing'))
from structure_thresholds import fill


def raster(features, cls, shape):
    mask = np.zeros(shape, np.uint8)
    for feature in features:
        if feature['properties']['classification']['name'] == cls:
            fill(mask, feature['geometry'])
    return mask


def viewer_stack(path, raw31, raw34, combined, pitch):
    """OME channels stay registered at every zoom level. Raw channels retain their measured values."""
    channels = ["CD31 stain", "CD34 stain", "CD31 mask", "CD34 mask", "CD31 only", "CD34 only", "Shared"]
    planes = np.stack([raw31, raw34, (combined & 1) * np.uint16(65535),
                       (combined >> 1) * np.uint16(65535),
                       *[(combined == k) * np.uint16(65535) for k in (1, 2, 3)]])
    metadata = dict(axes="CYX", Channel=dict(Name=channels), PhysicalSizeX=pitch[0],
                    PhysicalSizeY=pitch[1], PhysicalSizeXUnit="µm", PhysicalSizeYUnit="µm")
    opts = dict(tile=(256, 256), compression="zlib", compressionargs=dict(level=1),
                photometric="minisblack", maxworkers=4)
    pending = path.with_suffix(".part")
    with tifffile.TiffWriter(pending, bigtiff=True, ome=True) as writer:
        writer.write(planes, subifds=4, metadata=metadata, **opts)
        for _ in range(4):
            w, h = planes.shape[2] // 2, planes.shape[1] // 2
            planes = np.stack([cv2.resize(p, (w, h), interpolation=cv2.INTER_AREA) for p in planes])
            writer.write(planes, subfiletype=1, **opts)
    pending.replace(path)


def cd34_mask(raw, tissue, pixel_area):
    """Hysteresis on the CD34 channel. The slide's signal distribution sets the seed threshold."""
    smooth = cv2.GaussianBlur(cv2.medianBlur(raw, 3), (0, 0), 1)
    sample = smooth[::8, ::8][tissue[::8, ::8] > 0].astype(float)
    upper = np.percentile(sample, 99.8)
    seed = float(threshold_otsu(np.minimum(sample, upper)))
    background = np.median(sample)
    grow = background + 0.55 * (seed - background)
    low = ((smooth > grow) & (tissue != 0)).astype(np.uint8)
    n, labels, stats, _ = cv2.connectedComponentsWithStats(low, connectivity=8)
    keep = np.zeros(n, bool)
    keep[np.unique(labels[(smooth > seed) & (tissue != 0)])] = True
    keep &= stats[:, cv2.CC_STAT_AREA] * pixel_area >= 4
    keep[0] = False
    return keep[labels].astype(np.uint8), dict(seed=seed, grow=grow, background=background)


def matches(mask, other):
    n, labels = cv2.connectedComponents(mask, connectivity=8)
    common = np.unique(labels[(mask != 0) & (other != 0)])
    return n - 1, len(common)


def display(raw):
    lo, hi = np.percentile(raw, [1, 99.6])
    return np.uint8(255 * np.clip((raw.astype(float) - lo) / max(hi - lo, 1), 0, 1))


def review_panels(out, name, raw31, raw34, comparison):
    colors = np.array([[0, 0, 0], [0, 165, 255], [255, 95, 20], [255, 255, 255]], np.uint8)
    dimension = 352
    # Select fields high in discordant or shared area. These deliberately enriched fields support review.
    def tile_for(code):
        h, w = comparison.shape
        rows, cols = h // dimension, w // dimension
        blocks = comparison[:rows*dimension, :cols*dimension].reshape(rows, dimension, cols, dimension)
        counts = (blocks == code).sum(axis=(1, 3))
        y, x = np.unravel_index(np.argmax(counts), counts.shape)
        return int(x * dimension), int(y * dimension)
    panels = []
    fields = []
    for code, label in [(1, 'CD31 only'), (2, 'CD34 only'), (3, 'shared')]:
        x, y = tile_for(code)
        crop = np.s_[y:y+dimension, x:x+dimension]
        rows = [Image.fromarray(display(raw[crop])).convert('RGB') for raw in (raw31, raw34)]
        rows.append(Image.fromarray(colors[comparison[crop]]))
        panels.append(rows)
        fields.append(dict(field=label, x=x, y=y, width=dimension, height=dimension))
    overview = Image.fromarray(colors[comparison[::12, ::12]])
    overview.save(out / (name + '_whole.png'))
    board = Image.new('RGB', (dimension * 3, (dimension + 25) * 3))
    draw = ImageDraw.Draw(board)
    for i, row in enumerate(panels):
        for j, img in enumerate(row):
            y = i * (dimension + 25)
            draw.text((dimension*j+3, y+4), f"{name}  {fields[i]['field']}  {['CD31','CD34','overlap'][j]}", fill='white')
            board.paste(img, (dimension*j, y+25))
    board.save(out / (name + '_tiles.jpg'), quality=91)
    (out / (name + '_fields.json')).write_text(json.dumps(fields, indent=2))


def compare(image, root, out):
    tag = image.name.split('.')[0]
    donor = tag.split('_')[-1]
    with gzip.open(root / 'gson' / (donor + '.geojson.gz'), 'rt') as fh:
        features = json.load(fh)['features']
    with tifffile.TiffFile(image) as tif:
        pixels = ElementTree.fromstring(tif.ome_metadata).find('.//{*}Pixels')
        channels = [c.get('Name') for c in pixels.findall('{*}Channel')]
        scales = {'mm': 1000, 'µm': 1, 'um': 1, 'nm': 0.001}
        pitch = [float(pixels.attrib['PhysicalSize'+k]) * scales[pixels.get('PhysicalSize'+k+'Unit', 'µm')] for k in 'XY']
        area = np.prod(pitch)
        a, b = (tif.series[0].pages[channels.index(m)].asarray().astype(np.uint16) for m in ('CD31', 'CD34'))
    tissue = raster(features, 'Tissue', b.shape)
    cd31 = raster(features, 'Capillary', b.shape) & tissue
    del features
    cd34, levels = cd34_mask(b, tissue, area)
    combined = cd31 + 2 * cd34
    count31, matched31 = matches(cd31, cd34)
    count34, matched34 = matches(cd34, cd31)
    areas = np.bincount(combined.ravel(), minlength=4) * area
    tifffile.imwrite(out / (tag + '.tif'), combined, compression='zlib', tile=(256, 256),
                     metadata={'axes': 'YX', 'labels': ['background','CD31 only','CD34 only','shared']})
    (out / 'images').mkdir(exist_ok=True)
    viewer_stack(out / 'images' / ('vascular_' + image.name), a, b, combined, pitch)
    review_panels(out, tag, a, b, combined)
    return dict(donor=donor, image=tag, pixel_width_um=pitch[0], pixel_height_um=pitch[1],
                tissue_um2=tissue.sum()*area, cd31_um2=areas[1]+areas[3], cd34_um2=areas[2]+areas[3],
                shared_um2=areas[3], cd31_only_um2=areas[1], cd34_only_um2=areas[2],
                cd31_components=count31, cd31_matched=matched31, cd31_unmatched=count31-matched31,
                cd34_components=count34, cd34_matched=matched34, cd34_unmatched=count34-matched34, **levels)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('out', type=Path)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    cv2.setNumThreads(4)
    with (args.out / 'vascular_comparison.csv').open('w') as fh:
        writer = None
        for image in sorted((args.root / 'images').glob('*.ome.tif*')):
            if image.suffix not in ('.tif', '.tiff'):
                continue
            row = compare(image, args.root, args.out)
            if writer is None:
                writer = csv.DictWriter(fh, fieldnames=row)
                writer.writeheader()
            writer.writerow(row)
            fh.flush()
            print(row['image'], row['cd34_components'], flush=True)


if __name__ == '__main__':
    main()
