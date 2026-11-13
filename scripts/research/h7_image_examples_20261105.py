"""Legible current-data microscopy examples; no model or measurement changes."""
from pathlib import Path
import hashlib
import json
import shutil

import cv2
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle
from matplotlib.lines import Line2D
import matplotlib.patheffects as pe
from scipy.ndimage import distance_transform_edt

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'output/remaining_hypotheses_20261105/h6_h8'
CACHE = BASE / 'data/h7_illustration_rois'
FIG = BASE / 'figures'
SELECTED = ['6539_Islet_4', '6534_Islet_84']
COLORS = {'near': '#27b849', 'far': '#ed790b', 'vessel': '#2988c8', 'peri': '#dedede', 'core': '#f0cf53'}


def sha(path):
    with Path(path).open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def prepare_cache():
    CACHE.mkdir(exist_ok=True, parents=True)
    path = CACHE / 'selected_examples.json'
    if path.exists():
        return json.loads(path.read_text())
    source = ROOT / 'tmp/h7_example_review/agent'
    rows = json.loads((source/'candidate_metadata.json').read_text()) + json.loads((source/'extra_candidate_metadata.json').read_text())
    records = []
    for key in SELECTED:
        r = dict(next(x for x in rows if x['islet_id']==key))
        dest = CACHE / (key + '.npz'); shutil.copy2(r['path'], dest)
        r['path'] = str(dest); r['cache_sha256'] = sha(dest)
        r['geometry_sha256'] = sha(r['geometry'])
        st = Path(r['source_image']).stat()
        r['image_bytes'] = st.st_size; r['image_mtime_ns'] = st.st_mtime_ns
        records.append(r)
    path.write_text(json.dumps(records, indent=2) + '\n')
    return records


def components(mask):
    n, labels, stats, centres = cv2.connectedComponentsWithStats(mask.astype('uint8'), connectivity=8)
    return [(labels==i, stats[i, cv2.CC_STAT_AREA], centres[i]) for i in range(1,n)]


def zoom_bounds(near, far, px):
    fars=components(far); nears=components(near)
    f=max(fars,key=lambda x:x[1])
    # Select a nearby substantial near-vessel component to show both classes.
    eligible=[n for n in nears if n[1]>=min(10,max(x[1] for x in nears))]
    n=min(eligible,key=lambda x:np.linalg.norm(x[2]-f[2]))
    yy,xx=np.where(f[0]|n[0]); x0,x1=xx.min()*px,xx.max()*px; y0,y1=yy.min()*px,yy.max()*px
    side=max(x1-x0,y1-y0)+22
    side=max(side,65)
    height,width=near.shape; cx=(x0+x1)/2;cy=(y0+y1)/2
    left=max(0,min(cx-side/2,width*px-side));top=max(0,min(cy-side/2,height*px-side))
    return [left,top,min(width*px,left+side),min(height*px,top+side)]


def scale_channel(raw):
    lo=float(np.quantile(raw,.01));hi=float(np.quantile(raw,.997))
    return np.clip((raw.astype(float)-lo)/max(hi-lo,1),0,1),[lo,hi]


def scale_bar(ax, limits, length, color):
    x0,y0,x1,y1=limits; x=x0+.07*(x1-x0);y=y1-.08*(y1-y0)
    line,=ax.plot([x,x+length],[y,y],color=color,lw=3,solid_capstyle='butt')
    text=ax.text(x+length/2,y-.025*(y1-y0),f'{length} µm',color=color,ha='center',va='bottom',fontsize=10)
    if color=='white':
        line.set_path_effects([pe.Stroke(linewidth=4.5,foreground='black'),pe.Normal()])
        text.set_path_effects([pe.withStroke(linewidth=2,foreground='black')])


def build_figures():
    records=prepare_cache();manifest=[];checks=[]
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'svg.fonttype':'none'})
    for r in records:
        assert sha(r['path'])==r['cache_sha256']
        assert sha(r['geometry'])==r['geometry_sha256']
        a=np.load(r['path']);px=float(a['pixel_um']);near=a['near'];far=a['far'];peri=a['peri'];vessel=a['vessel'];core=a['coremask']
        nerve=a['nerve']; raw=a['raw_b3tubb'];cd31=a['raw_cd31']
        distance=distance_transform_edt(~vessel,sampling=px)
        assert np.array_equal(near,nerve&peri&(distance<=20))
        assert np.array_equal(far,nerve&peri&(distance>20))
        assert not np.any(near&far)
        neararea=float(near.sum()*px**2);fararea=float(far.sum()*px**2)
        assert neararea>0 and fararea>0
        fraction=near.sum()/(near.sum()+far.sum())
        assert np.isclose(fraction,r['source_proximity'],atol=1e-12)
        assert np.isclose(neararea+fararea,r['source_nerve_area_um2'],atol=1e-8)
        h,w=raw.shape;extent=[0,w*px,h*px,0];full=[0,0,w*px,h*px];zoom=zoom_bounds(near,far,px)
        b,b_range=scale_channel(raw);c,c_range=scale_channel(cd31)
        merged=np.stack([c,b,c],axis=-1)
        mask=np.ones((h,w,3))
        from matplotlib.colors import to_rgb
        for selector,name in [(peri,'peri'),(vessel,'vessel'),(near,'near'),(far,'far')]:mask[selector]=to_rgb(COLORS[name])
        fig,axes=plt.subplots(2,3,figsize=(14.4,10.1),layout='constrained')
        titles=['Full field: merged channels','B3TUBB: enlarged','CD31: enlarged',
                'Full field: measured regions','Merged channels: enlarged','Measured regions: enlarged']
        images=[merged,b,c,mask,merged,mask]
        for i,(ax,im,title) in enumerate(zip(axes.flat,images,titles)):
            ax.imshow(im,cmap='gray' if im.ndim==2 else None,vmin=0,vmax=1,extent=extent,origin='upper',interpolation='nearest')
            limits=full if i in [0,3] else zoom
            ax.set_xlim(limits[0],limits[2]);ax.set_ylim(limits[3],limits[1]);ax.set_aspect('equal')
            ax.set_xticks([]);ax.set_yticks([])
            for spine in ax.spines.values():spine.set_visible(False)
            if i in [0,3,4,5]:
                ax.contour(core,levels=[.5],colors=[COLORS['core']],linewidths=.65,extent=extent,origin='upper')
                ax.contour(peri,levels=[.5],colors=['#8b8b8b' if i in [3,5] else '#b0b0b0'],linewidths=.5,extent=extent,origin='upper')
            if i in [0,3]:
                ax.add_patch(Rectangle((zoom[0],zoom[1]),zoom[2]-zoom[0],zoom[3]-zoom[1],fill=False,edgecolor='white' if i==0 else '#222',lw=1.1,linestyle='--'))
            scale_bar(ax,limits,50 if i in [0,3] else 20,'#222' if i in [3,5] else 'white')
            ax.set_title(title,fontsize=12,pad=9)
            ax.text(-.03,1.04,chr(65+i),transform=ax.transAxes,fontweight='bold',fontsize=15)
        handles=[Line2D([],[],color='#24d64d',lw=4,label='Image: B3TUBB'),Line2D([],[],color='#df27bd',lw=4,label='Image: CD31'),
                 Patch(color=COLORS['peri'],label='Measured peri tissue'),Patch(color=COLORS['vessel'],label='Accepted capillary area'),
                 Patch(color=COLORS['near'],label='Peri B3TUBB area ≤20 µm from vessel'),Patch(color=COLORS['far'],label='Peri B3TUBB area >20 µm from vessel')]
        fig.legend(handles=handles,loc='outside lower center',ncols=3,frameon=False,fontsize=10)
        title=f'Nerve–vessel proximity · {r["donor_status"]} donor {r["case_id"]}, {r["islet_id"].split("_",1)[1].replace("_"," ")}'
        fig.suptitle(title,fontsize=16)
        stem='h7_current_image_examples_'+r['islet_id']
        for ext in ['png','svg']:fig.savefig(FIG/f'{stem}.{ext}',dpi=240,bbox_inches='tight',facecolor='white')
        plt.close(fig)
        legend=(f'A and D show the full identical field; dashed boxes mark the area enlarged in B, C, E and F. '
                'B shows the original B3TUBB channel, C the original CD31 channel, and E their registered merge (B3TUBB green; CD31 magenta). '
                'D and F show the unchanged measurement masks: blue is accepted capillary geometry, gray is tissue-supported 0–20 µm peri tissue, green is measured peri B3TUBB area within 20 µm of a vessel, and orange is measured peri B3TUBB area farther than 20 µm. Yellow outlines the islet core. '
                'The cached per-image B3TUBB threshold, minimum component area of 2 µm² and endocrine exclusions are unchanged. '
                f'For this object, green area is {neararea:.2f} µm² and orange area is {fararea:.2f} µm²; the measured proximity is {100*fraction:.2f}% = green/(green + orange) ×100. '
                'The same source pixels and display range are used in each full-field/enlarged channel pair. Linear display limits are the crop’s 1st and 99.7th percentiles and are recorded; intensity is used here for visualization only. '
                'Examples were selected from the current analysis cohort for visible elongated B3TUBB structures and nonzero areas in both distance categories. These technique illustrations do not represent disease-group averages. '
                'Scale bars: 50 µm in A/D and 20 µm in B/C/E/F. Source areas and proportions reproduce the existing analysis exactly; no model or statistical result is changed.')
        lp=FIG/f'{stem}_legend.txt';lp.write_text(legend+'\n')
        manifest.append(dict(hypothesis='H7',title=title,path=str(FIG/f'{stem}.png'),svg=str(FIG/f'{stem}.svg'),legend=legend,legend_path=str(lp),object_class='Islet'))
        checks.append(dict(**r,display_range_B3TUBB=b_range,display_range_CD31=c_range,zoom_bounds_relative_um=zoom,
                           full_bounds_relative_um=full,near_area_reproduced=neararea,far_area_reproduced=fararea,
                           measurements_unchanged=True,statistics_refitted=False,both_categories_visible=True))
    (BASE/'audit/current_image_example_validation.json').write_text(json.dumps(checks,indent=2)+'\n')
    (BASE/'audit/h7_image_replacement_manifest.json').write_text(json.dumps(manifest,indent=2,ensure_ascii=False)+'\n')
    return manifest


if __name__=='__main__':
    print(json.dumps(build_figures(),indent=2,ensure_ascii=False))
