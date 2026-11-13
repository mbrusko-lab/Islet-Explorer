"""Historical image-mask companion using current TIFFs and live Capillary annotations."""
import argparse,gzip,json,xml.etree.ElementTree as ET
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
import shapely
import tifffile
from shapely.geometry import shape
from skimage.filters import threshold_otsu
from app_h6_h8_current_20261104 import APP,BY,PX,tags,donor_ids
from h7_nerve_features_20261026 import extract,pixel_mask

def measure(case):
    target=BY/f'{case}_historical_image.parquet'
    if target.exists():return len(pd.read_parquet(target))
    tag=tags()[case];status={'Aab':'Aab+','ND':'ND','T1D':'T1D'}[tag.split('_')[0]]
    src=APP/'gson'/f'{case:04d}.geojson.gz'
    with gzip.open(src,'rt') as handle:features=json.load(handle)['features']
    geometry=[];properties=[]
    for f in features:
        p=f['properties'];cl=p['classification']['name']
        if cl not in ('Tissue','Capillary','Islet','EndocrineSingle'):continue
        geometry.append(shape(f['geometry']));properties.append((cl,p.get('name')))
    geometry=shapely.transform(np.asarray(geometry,dtype=object),lambda xy:xy*PX)
    invalid=~shapely.is_valid(geometry);geometry[invalid]=shapely.make_valid(geometry[invalid])
    classes=np.asarray([r[0] for r in properties]);tissue=shapely.union_all(geometry[classes=='Tissue']);vessels=geometry[classes=='Capillary'];cores=geometry[np.isin(classes,['Islet','EndocrineSingle'])]
    vtree=shapely.STRtree(vessels);etree=shapely.STRtree(cores);img=APP/'images'/f'{tag}.ome.tiff'
    with tifffile.TiffFile(img) as reader:
        metadata=ET.fromstring(reader.ome_metadata);channels=[x.get('Name') for x in metadata.findall('.//{*}Pixels/{*}Channel')];b3=reader.pages[channels.index('B3TUBB')].asarray();gap=reader.pages[channels.index('GAP43')].asarray()
    tm=pixel_mask(tissue,b3[::8,::8].shape,step=8)
    bt=float(threshold_otsu(b3[::8,::8][tm]));gt=float(threshold_otsu(gap[::8,::8][tm]))
    rows=[];names=[name for cls,name in properties if cls=='Islet'];frame=pd.DataFrame({'islet_id':[f'{case}_{v}' for v in names],'case_id':case,'donor_status':status})
    for row,core in zip(frame.itertuples(),geometry[classes=='Islet']):
        rec,_=extract(row,core,tissue,cores,etree,vessels,vtree,b3,gap,bt,gt);rows.append(rec)
    pd.DataFrame(rows).to_parquet(target,index=False)
    target.with_suffix('.json').write_text(json.dumps({'case_id':case,'image':str(img),'geometry':str(src),'B3TUBB_threshold':bt,'GAP43_threshold':gt,'pixels_sampled':int(tm.sum()),'minimum_component_um2':2,'objects':len(rows),'algorithm':'h7_nerve_features_20261026.extract'},indent=2)+'\n')
    return len(rows)

if __name__=='__main__':
    args=argparse.ArgumentParser();args.add_argument('--cases',type=int,nargs='*');args.add_argument('--workers',type=int,default=2);opt=args.parse_args();cases=opt.cases or donor_ids()
    with ProcessPoolExecutor(max_workers=opt.workers) as pool:
        for case,n in zip(cases,pool.map(measure,cases)):print(case,n,flush=True)
