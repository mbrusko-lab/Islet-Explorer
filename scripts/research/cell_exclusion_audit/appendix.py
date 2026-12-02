"""Show overlapping triggers and registered slide margins for every donor."""
import json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import tifffile
import shapely
from shapely.geometry import shape
from native import OUT,DEV,PROJECT
from margins import source

def add(pdf,page,save,footer):
    f=page('How the exclusion rules overlap','Mutually exclusive combinations reconcile to all 842,437 detections outside the frozen analysis.')
    g=pd.read_csv(OUT/'intersections.csv').groupby('reason_set').n.sum().drop('analyzed').sort_values(ascending=False)
    g.to_csv(OUT/'exclusive_combinations.csv')
    ks=['missing_nucleus_geometry','nucleus_fills_cell','cell_area_below_min','marker conflict','nucleus_raster_empty','raster_empty','duplicate_detection']
    gs=f.add_gridspec(1,2,left=.1,right=.91,top=.75,bottom=.25,wspace=.06,width_ratios=[1,1.4])
    a=f.add_subplot(gs[0]);b=f.add_subplot(gs[1]);ys=np.arange(len(g));a.set_xlim(-.6,len(ks)-.4)
    for j,label in enumerate(g.index):
        cols=[i for i,k in enumerate(ks) if k in label.split(';')]
        a.scatter(range(len(ks)),np.full(len(ks),j),s=32,color='#d4dde1');a.plot(cols,[j]*len(cols),'-o',color='#097877',ms=6)
    a.set_xticks(range(len(ks)),['Missing nucleus','Filled nucleus','Area floor','Marker conflict','Empty nucleus','Empty cell','Duplicate'],rotation=33,ha='right',fontsize=9)
    a.set_yticks([]);a.set_ylim(len(g)-.5,-.5)
    b.barh(ys,g/1000,color='#597b90',height=.68);b.set_ylim(a.get_ylim());b.set_yticks([]);b.set_xlim(0,350);b.set_xlabel('Thousands of detections')
    for j,v in enumerate(g):b.text(v/1000+3,j,f'{v:,}',va='center',fontsize=10)
    footer(f,'Each line describes one exact combination. The 409,602 added by waiving both the area and filled-nucleus rules still require a usable segmentation.');save(f,'08_rule_intersections',pdf)
    f=page('Image margins differ from the TIFF rectangle','Registered DAPI overview with the reviewed Tissue outline in cyan and border-connected black pixel blocks in orange.')
    gs=f.add_gridspec(4,5,left=.055,right=.95,top=.80,bottom=.115,wspace=.20,hspace=.32)
    font={'fontsize':9,'pad':1,'loc':'center'}
    for k,entry in enumerate(sorted(json.loads(PROJECT.read_text())['images'],key=lambda r:r['imageName'])):
        tag=entry['imageName']; ax=f.add_subplot(gs[k//5,k%5])
        with tifffile.TiffFile(source(entry)) as t:
            lv=t.series[0].levels[-1];dapi=lv.pages[0].asarray();h,w=t.series[0].shape[-2:]
        ax.imshow(dapi,cmap='gray',vmin=0,vmax=max(1,np.percentile(dapi,99.5)),extent=[0,w,h,0],interpolation='nearest')
        p=np.load(OUT/'margins'/(tag+'.npz'))['padding']
        if p.any():ax.contour(np.arange(p.shape[1])*8+4,np.arange(p.shape[0])*8+4,p,levels=[.5],colors=['#ff9400'],linewidths=.7)
        geo=json.loads((DEV/'qupath-review-v33-native/review/inputs'/tag/'tissue.geojson').read_text())
        features=geo['features'] if isinstance(geo,dict) and 'features' in geo else geo if isinstance(geo,list) else [geo]
        for ft in features:
            for poly in shapely.get_parts(shape(ft['geometry'] if 'geometry' in ft else ft).simplify(8)):
                if poly.geom_type=='Polygon':
                    x,y=poly.exterior.xy;ax.plot(x,y,color='cyan',lw=.3,alpha=.85)
        ax.set_xlim(0,w);ax.set_ylim(h,0);ax.set_title(tag,**font);ax.axis('off')
    footer(f,'8 × 8 native-pixel blocks had zero signal in DAPI, NaKATPase and panCK. This screen localizes suspect padding. Actual acquisition coverage can extend into dark regions.');save(f,'09_registered_margins',pdf)
