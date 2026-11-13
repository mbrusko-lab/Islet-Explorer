"""Readable full-tissue and matched tile details from unchanged H8 inputs."""
from pathlib import Path
import hashlib
import json
import shutil
import numpy as np
import pandas as pd
import shapely
from shapely.geometry import Polygon, MultiPolygon
from shapely.geometry.polygon import orient
import tifffile
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.path import Path as MPath
from matplotlib.patches import PathPatch, Rectangle, Patch
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.cm import ScalarMappable

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / 'output/app_hypotheses_20261104/h6_h8/data'
OUT = ROOT / 'output/remaining_hypotheses_20261105/h6_h8'
APP = ROOT / 'data/development/uniform-20donor-20261102-component-app-v2'
FIG = OUT / 'figures'
AUD = OUT / 'audit/h8_grid_figure_revision'
PX = .3774
GRID = 200
DONORS = [('ND',112),('Aab+',6090),('T1D',6520)]
BACKGROUND = '#d4d7db'
FIELDS = [
    dict(count='small_beta_cluster_observed', density='small_beta_cluster_observed_density_mm2',
         title='Small β-bearing endocrine clusters', unit='Clusters/mm² valid tissue',
         cutoffs=[0,25,50,100,200], labels=['0','>0–25','>25–50','>50–100','>100–200','>200'],
         colors=['#ffffff','#bfdcf0','#7ab6d9','#3b8fc1','#17649c','#083b6b']),
    dict(count='immune_cells', density='immune_cells_density_mm2', title='Immune cells',
         unit='Cells/mm² valid tissue', cutoffs=[0,500,1000,1500,2500,4000],
         labels=['0','>0–500','>500–1,000','>1,000–1,500','>1,500–2,500','>2,500–4,000','>4,000'],
         colors=['#ffffff','#ffedb5','#ffce77','#ff9f4e','#ef6335','#c83027','#7f171d']),
]


def sha(p):
    with Path(p).open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


def polygon_path(p):
    p=orient(p,sign=1)
    verts=[];codes=[]
    for ring in [p.exterior,*p.interiors]:
        xy=np.asarray(ring.coords);verts.extend(xy)
        codes.extend([MPath.MOVETO]+[MPath.LINETO]*(len(xy)-2)+[MPath.CLOSEPOLY])
    return MPath(np.asarray(verts),codes)


def parts(g):
    if isinstance(g,Polygon):return [g]
    if hasattr(g,'geoms'):
        return [p for part in g.geoms for p in parts(part)]
    return []


def valid_geometry(case):
    geo=pd.read_parquet(SRC/f'by_donor/{case}_geometry.parquet')
    edge=ROOT/f'output/app_hypotheses_20261104/shared/edge/objects/{case}.parquet'
    flags=pd.read_parquet(edge)[['object_name','core_complete']]
    geo=geo.merge(flags,on='object_name',validate='1:1')
    tissue=shapely.from_wkb((SRC/f'by_donor/{case}_tissue.wkb').read_bytes())
    shapes=shapely.from_wkb(geo.geometry_wkb.to_numpy())
    status=dict((c,g)for g,c in DONORS)[case]
    image=json.loads((SRC/f'by_donor/{case}_historical_image.json').read_text())['image']
    with tifffile.TiffFile(image)as f:
        h,w=f.pages[0].imagelength*PX,f.pages[0].imagewidth*PX
    valid=tissue.intersection(shapely.box(0,0,w,h).buffer(-5)).difference(shapely.union_all(shapes[~geo.core_complete]))
    return valid,dict(geometry=str(SRC/f'by_donor/{case}_geometry.parquet'),
                      geometry_sha256=sha(SRC/f'by_donor/{case}_geometry.parquet'),
                      edge_flags_sha256=sha(edge),tissue_sha256=sha(SRC/f'by_donor/{case}_tissue.wkb'))


def choose_zoom(q,valid):
    center=valid.centroid
    candidates=[]
    for x in range(int(q.tile_x.min()),int(q.tile_x.max())-2):
        for y in range(int(q.tile_y.min()),int(q.tile_y.max())-2):
            z=q[q.tile_x.between(x,x+3)&q.tile_y.between(y,y+3)]
            coverage=z.valid_area_um2.sum()/(800*800)
            if coverage>=.70 and z.small_beta_cluster_observed.sum()>0:
                distance=(x*200+400-center.x)**2+(y*200+400-center.y)**2
                candidates.append((distance,-coverage,x,y))
    assert candidates
    _,_,x,y=min(candidates)
    return (x*200,y*200,(x+4)*200,(y+4)*200)


def scale_bar(ax,bounds,length,text):
    x0,y0,x1,y1=bounds;pad=(x1-x0)*.04
    x=x0+pad;y=y1-(y1-y0)*.045
    ax.plot([x,x+length],[y,y],color='#111111',lw=3,solid_capstyle='butt',zorder=10)
    ax.text(x+length/2,y-(y1-y0)*.02,text,ha='center',va='bottom',fontsize=10,
            bbox=dict(facecolor='white',edgecolor='none',alpha=.9,pad=1.4),zorder=11)


def draw_map(ax,q,paths,field,bounds,detail=False):
    ax.set_facecolor(BACKGROUND)
    for row in q.itertuples():
        value=getattr(row,field['density'])
        cat=int(np.searchsorted(field['cutoffs'],value,side='left'))
        color=field['colors'][cat]
        for path in paths[row.tile_id]:
            ax.add_patch(PathPatch(path,facecolor=color,edgecolor='#66717d',lw=.2 if not detail else .55))
        if detail:
            # Numbers refer to the whole retained tile, including its true area denominator.
            density=f'{value:,.0f}' if value>=100 else f'{value:.1f}' if value>0 else '0'
            count=int(getattr(row,field['count']))
            area=row.valid_area_um2/1e6
            label=f'n={count}\n{density}/mm²\n{area:.3f} mm²'
            txtcolor='white' if cat>=len(field['colors'])-2 else '#111111'
            ax.text(row.x_min_um+100,row.y_min_um+100,label,ha='center',va='center',
                    fontsize=8.5,color=txtcolor,linespacing=1.35,zorder=5,
                    bbox=dict(facecolor=color,edgecolor='none',alpha=.88,pad=1))
    x0,y0,x1,y1=bounds
    ax.set_xlim(x0,x1);ax.set_ylim(y1,y0);ax.set_aspect('equal')
    ax.set_xticks([]);ax.set_yticks([])
    for spine in ax.spines.values():spine.set_visible(False)


def build_figures():
    FIG.mkdir(exist_ok=True);AUD.mkdir(parents=True,exist_ok=True)
    source=SRC/'h8_all_tissue_tiles.parquet'
    original_sha=sha(source)
    data=pd.read_parquet(source);data=data[data.grid_um.eq(GRID)].copy()
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'svg.fonttype':'none'})
    manifest=[];validation=[]
    for state,case in DONORS:
        q=data[data.case_id.eq(case)].copy().sort_values(['tile_y','tile_x'])
        valid,binding=valid_geometry(case)
        rectangles=shapely.box(q.x_min_um,q.y_min_um,q.x_min_um+GRID,q.y_min_um+GRID)
        clipped=shapely.intersection(rectangles,valid)
        areas=shapely.area(clipped)
        assert np.allclose(areas,q.valid_area_um2,rtol=1e-8,atol=1e-7)
        assert np.isclose(areas.sum(),valid.area,rtol=1e-8)
        for f in FIELDS:
            assert np.allclose(q[f['density']],q[f['count']]*1e6/q.valid_area_um2,rtol=1e-12,atol=1e-8)
        paths={tid:[polygon_path(p)for p in parts(g)]for tid,g in zip(q.tile_id,clipped)}
        zoom=choose_zoom(q,valid)
        z=q[q.x_min_um.ge(zoom[0])&q.x_min_um.lt(zoom[2])&q.y_min_um.ge(zoom[1])&q.y_min_um.lt(zoom[3])]
        full=(q.x_min_um.min()-80,q.y_min_um.min()-80,q.x_min_um.max()+GRID+80,q.y_min_um.max()+GRID+80)
        fig=plt.figure(figsize=(13.2,12.4),layout='constrained')
        fig.set_layout_engine('constrained',rect=(0,.045,1,.955))
        gs=fig.add_gridspec(4,2,height_ratios=[1,.085,1,.085],width_ratios=[1.1,1])
        for i,field in enumerate(FIELDS):
            ax=fig.add_subplot(gs[i*2,0]);detail=fig.add_subplot(gs[i*2,1])
            draw_map(ax,q,paths,field,full)
            # One identical region is enlarged for both measurements.
            rect=Rectangle((zoom[0],zoom[1]),800,800,fill=False,edgecolor='black',lw=1.6,ls=(0,(4,2)),zorder=10)
            ax.add_patch(rect)
            ax.text(zoom[0]+12,zoom[1]-25,'Enlarged at right',fontsize=10,ha='left',va='bottom',
                    bbox=dict(facecolor='white',edgecolor='none',alpha=.9,pad=2),zorder=11)
            draw_map(detail,z,paths,field,zoom,detail=True)
            # Grid crosses are explicit in the zoom even where retained tissue has holes.
            for x in np.arange(zoom[0],zoom[2]+1,200):detail.axvline(x,color='#737c87',lw=.6,zorder=4)
            for y in np.arange(zoom[1],zoom[3]+1,200):detail.axhline(y,color='#737c87',lw=.6,zorder=4)
            ax.set_title(f'{chr(65+i*2)}  {field["title"]}: full tissue',loc='left',fontsize=12,pad=12)
            detail.set_title(f'{chr(66+i*2)}  Same region: 200 × 200 µm tiles',loc='left',fontsize=12,pad=12)
            scale_bar(ax,full,1000,'1 mm')
            # Detail scale is placed below the tile field to avoid obscuring numbers.
            detail.annotate('',xy=(.02,-.045),xytext=(.27,-.045),xycoords='axes fraction',
                            arrowprops=dict(arrowstyle='|-|',lw=1.5,color='black'),annotation_clip=False)
            detail.text(.145,-.065,'200 µm',transform=detail.transAxes,ha='center',va='top',fontsize=10)
            cbax=fig.add_subplot(gs[i*2+1,:]);cbax.axis('off')
            handles=[Patch(facecolor=c,edgecolor='#666666',label=l)for c,l in zip(field['colors'],field['labels'])]
            cbax.legend(handles=handles,title=field['unit'],ncols=len(handles),frameon=False,
                        loc='center',fontsize=10,title_fontsize=11,handlelength=1.7,columnspacing=1.6)
        title=f'Tissue fields and small β-bearing clusters · {state}, donor {case}'
        fig.suptitle(title,fontsize=16,fontweight='bold')
        fig.text(.5,.012,'White: measured zero   |   Gray: outside retained analysis tissue   |   Detail labels: count, density, valid tissue area',
                 ha='center',fontsize=10)
        stem=f'h8_tissue_grid_examples_{case}'
        for ext in ['png','svg']:
            fig.savefig(FIG/f'{stem}.{ext}',dpi=320,bbox_inches='tight',facecolor='white')
        plt.close(fig)
        legend=(f'Current accepted donor {case} ({state}); {len(q):,} retained 200-µm tiles, '
                f'{q.valid_area_um2.sum()/1e6:.4f} mm² valid tissue, '
                f'{int(q.small_beta_cluster_observed.sum())} counted small β-bearing endocrine clusters and '
                f'{int(q.immune_cells.sum()):,} accepted immune cells. '
                'A and C show the complete retained tissue with the same 800 × 800 µm region outlined; B and D enlarge that region. '
                'Colors encode density in the original units using identical discrete ranges in all donor sheets. '
                'White is an observed zero, while gray is outside retained analysis tissue; gray is not a zero measurement. '
                'Every tile is clipped to the actual valid-tissue geometry used for its existing denominator. '
                'Detail labels show the unchanged count n, density per mm², and valid tissue area in mm² (rounded for display). '
                'Density is count divided by that valid area, including partially retained tiles. '
                'The target is an accepted EndocrineCluster with 2–9 typed endocrine core cells and at least one accepted β cell. '
                'Immune cells use the accepted source immune identities and existing edge eligibility. '
                'The same original example donors are retained: the lowest donor identifier in each disease group. '
                'For legibility, the displayed detail is the eligible 4 × 4 tile window nearest the valid-tissue centroid that contains at least one target cluster and at least 70% retained tissue. '
                'This is an illustration rule only, not an analysis filter or a claim that the examples represent disease-group averages. '
                'All full-map tiles, including zero-object tiles, remain visible. No measurements, thresholds, tests, or statistical results are changed.')
        legend_path=FIG/f'{stem}_legend.txt';legend_path.write_text(legend+'\n')
        manifest.append(dict(hypothesis='H8',title=title,path=str(FIG/f'{stem}.png'),svg=str(FIG/f'{stem}.svg'),
                             legend=legend,legend_path=str(legend_path),object_class='Tissue'))
        q.assign(in_detail=q.tile_id.isin(z.tile_id)).to_csv(AUD/f'{case}_plotted_tiles.csv',index=False)
        validation.append(dict(case_id=case,donor_status=state,tiles=len(q),small_beta_clusters=int(q.small_beta_cluster_observed.sum()),
                               immune_cells=int(q.immune_cells.sum()),zero_target_tiles=int(q.small_beta_cluster_observed.eq(0).sum()),
                               valid_area_um2=float(valid.area),maximum_tile_area_difference_um2=float(np.max(np.abs(areas-q.valid_area_um2))),
                               zoom_bounds_um=list(zoom),zoom_tiles=len(z),zoom_target_count=int(z.small_beta_cluster_observed.sum()),
                               original_units=True,all_source_tiles_shown=True,**binding))
    assert sha(source)==original_sha
    (AUD/'figure_manifest.json').write_text(json.dumps(manifest,indent=2,ensure_ascii=False)+'\n')
    (AUD/'validation.json').write_text(json.dumps(dict(status='passed',source=str(source),source_sha256=original_sha,
        source_unchanged=True,models_refitted=False,Prism_exports=0,interpretation_added=False,donors=validation),indent=2,ensure_ascii=False)+'\n')
    return manifest


if __name__=='__main__':
    print(json.dumps(build_figures(),indent=2,ensure_ascii=False))
