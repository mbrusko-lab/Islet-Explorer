"""Compare archived quantification planes against the named OME planes used in the native review."""
from pathlib import Path
import json
import math
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd
import tifffile

import roots
HERE = roots.OUTPUT / "ji_fig1_spatial_marker_refit_20261201/analysis"
OUT = HERE.parents[1]
DEPLOY = OUT / "v29-review-20261127/schema5"
ARCHIVE = (roots.WORK_CHECKOUT / "tmp/v24-replay")
REVIEW = (roots.WORK_CHECKOUT / "data/development/qupath-review-v32-native/project.qpproj")
FROZEN = (roots.WORK_CHECKOUT / "data/development/uniform-20donor-v29-frozen")
PATCH = 32


def read_patches(tif, path, channel, locations):
    series = tif.series[0]
    if len(series.shape)==2 and len(series.pages)==1 and not series.pages[0].is_tiled and series.pages[0].compression==1:
        if channel!=0:
            raise ValueError("A single-channel acquisition file has only plane 0")
        arr=tifffile.memmap(path,series=0,mode="r")
        return np.stack([arr[y:y+PATCH,x:x+PATCH].copy() for y,x in locations])
    if len(series.pages) == 1 and len(series.shape) == 3:
        arr = tifffile.memmap(path, series=0, mode="r")
        return np.stack([arr[channel,y:y+PATCH,x:x+PATCH].copy() for y,x in locations])
    page = series.pages[channel]
    key = page.keyframe
    if not key.is_tiled:
        raise ValueError(f"Unsupported arrangement in {path}")
    tw, th = key.tilewidth, key.tilelength
    stride = math.ceil(key.imagewidth/tw)
    patches = []
    handle = tif.filehandle
    for y,x in locations:
        if x//tw != (x+PATCH-1)//tw or y//th != (y+PATCH-1)//th:
            raise ValueError("Patch runs across a tile edge")
        index = (y//th)*stride + x//tw
        handle.seek(page.dataoffsets[index])
        decoded = key.decode(handle.read(page.databytecounts[index]), index)[0]
        tile = np.squeeze(decoded)
        if tile.ndim != 2:
            raise ValueError("Decoded tile is not a single channel")
        patches.append(tile[y%th:y%th+PATCH,x%tw:x%tw+PATCH].copy())
    return np.stack(patches)


def main():
    markers = json.loads((OUT / "ji_fig1_lineage_refit_20261201/analysis/whole_cell_source_record.json").read_text())["markers"]
    review = json.loads(REVIEW.read_text())
    by_name = {item["imageName"]:item for item in review["images"]}
    records = []
    for source in sorted((ARCHIVE/"coverage").glob("*.json")):
        tag = source.stem
        case = int(tag.split("_")[-1])
        names_raw = json.loads(source.read_text())["inputs"]
        original = Path(names_raw["image"]["path"])
        staged = DEPLOY / "images" / (tag + ".ome.tiff")
        item = by_name[tag]
        if not item["serverBuilder"]["uri"].endswith(str(staged)):
            raise ValueError(f"Mismatch with the current QuPath native review: {tag}")
        cells = pd.read_parquet(FROZEN / "cell_types" / f"{case}.parquet", columns=["x_um","y_um","phenotype"])
        cells = cells.loc[cells.phenotype.isin(["Endothelium Lymphatic","Endothelium Blood Vessel","B cell","Neural","Alpha cell","Acinar cell"])]
        with tifffile.TiffFile(original) as old, tifffile.TiffFile(staged) as new:
            pixels=ET.fromstring(new.ome_metadata).find(".//{*}Pixels")
            names_new=[n.get("Name") for n in pixels.findall("{*}Channel")]
            pitch = float(pixels.get("PhysicalSizeX")) * {"mm": 1000., "µm": 1.}[pixels.get("PhysicalSizeXUnit")]
            h,w=new.series[0].shape[-2:]
            if old.series[0].shape[-2:] != (h,w):
                raise ValueError(f"Spatial grids differ for {tag}")
            # Fixed, tissue-centered 32-pixel squares; integer multiples of the patch
            # size ensure each sample remains in one TIFF tile.
            rng=np.random.default_rng(case+20261201)
            coords=[]
            for label, sub in cells.groupby("phenotype"):
                take = rng.choice(len(sub),min(3,len(sub)),replace=False)
                pts = sub.iloc[take][["y_um","x_um"]].to_numpy()/pitch
                for y,x in pts:
                    y=int(np.clip((y//PATCH)*PATCH,0,(h//PATCH-1)*PATCH))
                    x=int(np.clip((x//PATCH)*PATCH,0,(w//PATCH-1)*PATCH))
                    if (y,x) not in coords:
                        coords.append((y,x))
            contrast=read_patches(new,staged,names_new.index("HLADR"),coords)
            for marker in markers:
                lhs=read_patches(old,original,names_raw["channels"].index(marker),coords)
                rhs=read_patches(new,staged,names_new.index(marker),coords)
                records.append(dict(case_id=case,image=tag,marker=marker,patches=len(coords),pixels=rhs.size,
                                    original_zero_based_plane=names_raw["channels"].index(marker),
                                    review_zero_based_plane=names_new.index(marker),named_plane_mismatches=int((lhs!=rhs).sum()),
                                    nonzero_pixels=int(np.count_nonzero(rhs)),distinct_values=int(np.unique(rhs).size),
                                    differs_from_review_HLADR_pixels=int((lhs!=contrast).sum()) if marker=="PDPN" else None))
    data=pd.DataFrame(records)
    data.to_csv(HERE/"quantitative_to_review_plane_checks.csv",index=False)
    # This is a historical-file to reviewed-file comparison. The source-project
    # and staged OME names have previously documented discrepancies for PDPN.
    # Native acquisition evidence, independently recorded in the PDPN audit,
    # establishes which quantitative plane is used by the corrected embedding.
    discrepant = {112,6479,6521,6533,6534,6538,6548,6549,6550,6551}
    pdpn = data.marker.eq("PDPN")
    known = pdpn & data.case_id.isin(discrepant)
    if (set(data.loc[data.named_plane_mismatches.gt(0),"case_id"]) != discrepant
            or data.loc[~known,"named_plane_mismatches"].ne(0).any()
            or data.loc[known,"differs_from_review_HLADR_pixels"].ne(0).any()
            or data.loc[pdpn & ~known,"differs_from_review_HLADR_pixels"].eq(0).any()
            or data.nonzero_pixels.eq(0).any()):
        raise ValueError("Unexpected historical-file versus staged-file plane discrepancy")
    print(data.groupby("marker").agg(donors=("case_id","nunique"),pixels=("pixels","sum"),mismatches=("named_plane_mismatches","sum")).to_string())


if __name__=="__main__":
    main()
