"""Produce channel sheets and transparent, toggleable native outlines, keyed only by opaque IDs."""
import json
import xml.etree.ElementTree as ET
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from PIL import Image, ImageDraw, ImageFont
import shapely
import tifffile
from margins import source
from native import OUT,PROJECT

SIDE=84
MOD=112
COLS=6
BASE=['DAPI','NaKATPase','panCK','CD45','INS','CHGA','CD3e','CD8a','CD4','CD20','CD68','CD163','GCG','SST','ECAD','CK19','HLADR','PDPN','CD31','CD34','SMA','B3TUBB','VIM','LGALS3']
def run(entry):
    tag=entry['imageName']
    key=pd.read_parquet(OUT/'review_key.parquet').query('donor==@tag').set_index('object_id')
    features={}
    for g in pd.read_csv(OUT/'v33'/(tag+'.tsv.gz'),sep='\t',chunksize=10000,keep_default_na=False):
        for r in g[g.object_id.isin(key.index)].itertuples():
            features[r.object_id]=(shapely.from_wkb(r.cell_wkb),shapely.from_wkb(r.nucleus_wkb) if r.nucleus_wkb else None)
    assert len(features)==len(key)
    font=ImageFont.truetype('/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf',12)
    dims=(COLS*MOD,4*(MOD+19))
    sheets={i:Image.new('RGB',dims,'#121820') for i in features}
    outlines={i:Image.new('RGBA',(MOD,MOD)) for i in features}
    boxes={}
    for i,(cell,nuc) in features.items():
        left,top,right,bottom=cell.bounds
        side=max(SIDE,int(np.ceil(max(right-left,bottom-top)))+16)
        x,y=int((left+right-side)/2),int((top+bottom-side)/2)
        boxes[i]=x,y,side
        draw=ImageDraw.Draw(outlines[i])
        for geom,color in [(cell,'#ff9952'),(nuc,'#3adbea')]:
            if geom is None: continue
            for part in shapely.get_parts(geom):
                for ring in [part.exterior,*part.interiors]:
                    points=[((a-x)*MOD/side,(b-y)*MOD/side) for a,b in ring.coords]
                    draw.line(points,fill=color,width=1)
    with tifffile.TiffFile(source(entry)) as tf:
        s=tf.series[0]
        meta=entry['serverBuilder']['metadata']
        names=[c['name'] for c in meta['channels']]
        ome=tf.ome_metadata
        # The physically corrected files carry an updated OME channel order.
        if 'physical-marker-measurements' in str(source(entry)):
            names=[c.attrib['Name'] for c in ET.fromstring(ome).findall('.//{*}Pixels/{*}Channel')]
        import zarr
        store=s.aszarr(level=0)
        z=zarr.open(store,mode='r')
        h,w=s.shape[-2:]
        levels={}
        for k,m in enumerate(BASE):
            ox,oy=(k%COLS)*MOD,(k//COLS)*(MOD+19)
            if m in names:
                ci=names.index(m)
                low=s.levels[-2].pages[ci].asarray()
                high=max(1,float(np.percentile(low,99.7)))
                levels[m]=high
            for i,(x,y,side) in boxes.items():
                im=sheets[i]
                if m in names:
                    xx,yy=max(0,x),max(0,y)
                    data=z[ci,yy:min(h,y+side),xx:min(w,x+side)]
                    crop=np.zeros((side,side),np.uint8)
                    crop[yy-y:yy-y+data.shape[0],xx-x:xx-x+data.shape[1]]=np.uint8(255*np.sqrt(np.clip(data/high,0,1)))
                    im.paste(Image.fromarray(crop).resize((MOD,MOD),Image.Resampling.NEAREST),(ox,oy+19))
                ImageDraw.Draw(im).text((ox+2,oy+1),m if m in names else m+' (n/a)',fill='white',font=font)
        store.close()
    lookup={}
    for i,im in sheets.items():
        rid=key.loc[i,'review_id']
        im.save(OUT/'review/images'/(rid+'.jpg'),quality=93,subsampling=0)
        outlines[i].save(OUT/'review/images'/(rid+'.png'))
        lookup[rid]=round(boxes[i][2]*meta['pixelCalibration']['pixelWidth']['value'],2)
    print(tag,len(lookup),flush=True)
    return lookup,tag,levels

if __name__=='__main__':
    (OUT/'review/images').mkdir(parents=True,exist_ok=True)
    with ProcessPoolExecutor(5) as pool:
        rows=list(pool.map(run,json.loads(PROJECT.read_text())['images']))
    lookup={i:v for row,_,_ in rows for i,v in row.items()}
    (OUT/'review/panels.js').write_text('const widths = '+json.dumps(lookup)+';')
    (OUT/'display_levels.json').write_text(json.dumps({tag:level for _,tag,level in rows},indent=2))
