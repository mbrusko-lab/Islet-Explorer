"""Mask-blind DAPI watershed. Match candidates to target geometry only after segmentation."""
import json
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
import cv2
from scipy import ndimage
from skimage.segmentation import watershed
import shapely
import tifffile
from PIL import Image,ImageDraw
from native import OUT,PROJECT
from margins import source

def detector(signal,scale):
    # Edge-preserving local background subtraction on a variance-stabilized DAPI plane.
    smooth=cv2.GaussianBlur(np.sqrt(signal.astype('float32')),(0,0),1.3)
    bg=cv2.morphologyEx(smooth,cv2.MORPH_OPEN,cv2.getStructuringElement(cv2.MORPH_ELLIPSE,(35,35)))
    residual=np.maximum(smooth-bg,0)
    hi=max(float(np.percentile(residual,99.7)),1)
    normalized=np.uint8(np.clip(residual/hi,0,1)*255)
    otsu,_=cv2.threshold(normalized,0,255,cv2.THRESH_BINARY+cv2.THRESH_OTSU)
    foreground=normalized>max(8,otsu*scale)
    distance=ndimage.distance_transform_edt(foreground)
    surface=cv2.GaussianBlur(distance.astype('float32'),(0,0),1.1)
    peaks=(surface==cv2.dilate(surface,np.ones((9,9),'uint8')))&(surface>=2)
    seeds,n=ndimage.label(peaks)
    if not n:return seeds
    return watershed(-surface,seeds,mask=foreground)

def mask(geometry,x,y,size):
    yy,xx=np.mgrid[y:y+size,x:x+size]
    return shapely.intersects_xy(geometry,xx,yy)

def match(labels,cell,pitch):
    n=np.bincount(labels.ravel())
    inside=np.bincount(labels[cell],minlength=len(n))
    cellsize=cell.sum()
    area=n*pitch**2
    overlap=inside/np.maximum(n,1)
    suitable=(area>=3)&(area<=120)&(overlap>=0.65)&(inside>=0.12*cellsize)
    suitable[0]=False
    hits=np.flatnonzero(suitable)
    if not len(hits):return 0,0,0.
    best=hits[np.argmax(inside[hits])]
    return len(hits),best,float((cellsize-inside[best])*pitch**2)

def render(signal,cell,nuc,candidate):
    image=np.uint8(235*np.sqrt(np.clip(signal/max(1,np.percentile(signal,99.7)),0,1)))
    rgb=np.repeat(image[:,:,None],3,axis=2)
    for m,col in [(cell,[255,146,52]),(nuc,[72,211,244]),(candidate,[117,255,101])]:
        rgb[m & ~ndimage.binary_erosion(m)]=col
    return Image.fromarray(np.concatenate((np.repeat(image[:,:,None],3,axis=2),rgb),axis=1))

def run(entry):
    keyfile='review_key.parquet'
    if isinstance(entry,tuple):entry,keyfile=entry
    tag=entry['imageName']
    key=pd.read_parquet(OUT/keyfile).query('donor==@tag').set_index('object_id')
    features={}
    for d in pd.read_csv(OUT/'v33'/(tag+'.tsv.gz'),sep='\t',chunksize=15000,keep_default_na=False):
        for r in d[d.object_id.isin(key.index)].itertuples():
            features[r.object_id]=(shapely.from_wkb(r.cell_wkb),shapely.from_wkb(r.nucleus_wkb) if r.nucleus_wkb else None)
    meta=entry['serverBuilder']['metadata']
    pitch=meta['pixelCalibration']['pixelWidth']['value']
    names=[c['name'] for c in meta['channels']]
    rows=[]
    with tifffile.TiffFile(source(entry)) as t:
        planes=[t.series[0].pages[names.index(m)].asarray(maxworkers=2) for m in ['DAPI','NaKATPase']]
        for uid,(geom,nucleus) in features.items():
            left,top,right,bottom=geom.bounds
            size=max(160,int(max(right-left,bottom-top))+100)
            x,y=round((left+right-size)/2),round((top+bottom-size)/2)
            h,w=planes[0].shape
            y0,y1=max(0,y),min(h,y+size)
            x0,x1=max(0,x),min(w,x+size)
            data=[]
            for plane in planes:
                patch=np.zeros((size,size),'uint16')
                patch[y0-y:y1-y,x0-x:x1-x]=plane[y0:y1,x0:x1]
                data.append(patch)
            cell=mask(geom,x,y,size)
            nc=mask(nucleus,x,y,size) if nucleus is not None else np.zeros_like(cell)
            rid=key.loc[uid,'review_id']
            rec=dict(review_id=rid,clipped=(x0!=x or y0!=y or x1!=x+size or y1!=y+size),cell_pixels=int(cell.sum()))
            for scale in [0.65,0.85,1.05]:
                labels=detector(data[0],scale)
                hits,best,residual=match(labels,cell,pitch)
                rec['matches_'+str(scale)]=hits
                if scale!=0.85:continue
                candidate=(labels==best) if best else np.zeros_like(cell)
                rec['cytoplasm_area_proxy_um2']=residual if hits==1 else np.nan
                rec['native_nucleus_iou']=((candidate&nc).sum()/max(1,(candidate|nc).sum())) if nc.any() else np.nan
                # Translations of the same mask estimate incidental alignment in this neighborhood.
                shifted=[np.roll(cell,(dy,dx),axis=(0,1)) for dy,dx in [(32,0),(-32,0),(0,32),(0,-32)]]
                rec['shift_match_fraction']=np.mean([match(labels,s,pitch)[0]==1 for s in shifted])
                ring=cell & ~ndimage.binary_erosion(cell,iterations=2)
                adjacent=ndimage.binary_dilation(cell,iterations=3)&~cell
                rec['membrane_rim_ratio']=(np.median(data[1][ring])+1)/(np.median(data[1][adjacent])+1) if ring.any() and adjacent.any() else np.nan
                render(data[0],cell,nc,candidate).save(OUT/'detector_views'/(rid+'.png'))
            rows.append(rec)
    print(tag,len(rows),flush=True)
    return pd.DataFrame(rows)
if __name__=='__main__':
    (OUT/'detector_views').mkdir(exist_ok=True)
    cv2.setNumThreads(1)
    with ProcessPoolExecutor(5) as pool:
        rows=pd.concat(pool.map(run,json.loads(PROJECT.read_text())['images']))
    rows.to_csv(OUT/'image_test.csv',index=False)
