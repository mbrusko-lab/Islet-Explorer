"""Current TIFF views of the exact H8 enlarged grid regions and counted records."""
from pathlib import Path
import hashlib
import json
import math
import sys
import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
import shapely
import tifffile
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.lines import Line2D
from matplotlib.patches import PathPatch, Patch

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'external/Phenocycler_Analysis'))
from phenocycler.spatial import read_ome_region
from h8_grid_examples_20261105 import valid_geometry, polygon_path, parts

APP = ROOT/'data/development/uniform-20donor-20261102-component-app-v2'
SOURCE = ROOT/'output/app_hypotheses_20261104/h6_h8/data'
EDGE = ROOT/'output/app_hypotheses_20261104/shared/edge/cells'
OUT = ROOT/'output/remaining_hypotheses_20261105/h6_h8'
DATA = OUT/'data/h8_counted_tissue_images'
AUD = OUT/'audit/h8_counted_tissue_images'
FIG = OUT/'figures'
PX = .3774
MARKERS = ['DAPI','INS','CD45','CD68','CD163']
CLUSTER_COLOR = '#00e5ff'
BETA_COLOR = '#ffd447'
IMMUNE_COLOR = '#ffffff'


def sha(path):
    with Path(path).open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


def polygon_lines(ax, geom, color, lw=1, alpha=1, zorder=4):
    for p in parts(geom):
        ax.add_patch(PathPatch(polygon_path(p),facecolor='none',edgecolor=color,
                               lw=lw,alpha=alpha,zorder=zorder))


def prepare(case, bounds):
    image_meta=json.loads((SOURCE/f'by_donor/{case}_historical_image.json').read_text())
    image=Path(image_meta['image'])
    src=next(s for s in json.loads((APP/'image_sources.json').read_text()) if s['image']==image.name)
    assert image.resolve()==Path(src['source']) and image.stat().st_size==src['bytes']
    cache=DATA/f'{case}_source_roi.npz'
    provenance_path=DATA/f'{case}_image_provenance.json'
    if cache.exists():
        provenance=json.loads(provenance_path.read_text())
        assert provenance['requested_bounds_um']==list(bounds)
        assert provenance['image_bytes']==image.stat().st_size
        assert provenance['image_mtime_ns']==image.stat().st_mtime_ns
        assert provenance['cache_sha256']==sha(cache)
        return np.load(cache),provenance
    bx=[math.floor(bounds[0]/PX),math.floor(bounds[1]/PX),math.ceil(bounds[2]/PX),math.ceil(bounds[3]/PX)]
    x0,y0,x1,y1=bx
    with tifffile.TiffFile(image) as tf:
        names=[x.get('Name') for x in ET.fromstring(tf.ome_metadata).findall('.//{*}Pixels/{*}Channel')]
        assert x0>=0 and y0>=0 and x1<=tf.pages[0].shape[1] and y1<=tf.pages[0].shape[0]
        arrays={m:read_ome_region(tf,0,names.index(m),y0,y1,x0,x1) for m in MARKERS}
        ranges={}
        for m,a in arrays.items():
            lo,hi=np.quantile(a,[.01,.997])
            ranges[m]=[float(lo),float(max(lo+1,hi))]
        provenance=dict(case_id=case,requested_bounds_um=list(bounds),image=str(image),resolved_image=str(image.resolve()),
            image_bytes=image.stat().st_size,image_mtime_ns=image.stat().st_mtime_ns,
            source_image_manifest_sha256=sha(APP/'image_sources.json'),pixel_um=PX,pixel_bounds_xyxy=bx,
            channel_indices={m:names.index(m) for m in MARKERS},display_ranges=ranges,
            display_method='Linear clipping at each channel crop 1st and 99.7th percentiles, no gamma or spatial modification. CD68/CD163 display is the maximum of the individually scaled channels. Display only; no marker calls are recomputed.',
            source_pixel_sha256={m:hashlib.sha256(a.tobytes()).hexdigest() for m,a in arrays.items()})
        np.savez_compressed(cache,**arrays,extent_um=np.array([x0*PX,x1*PX,y1*PX,y0*PX]))
        provenance['cache_sha256']=sha(cache)
        provenance_path.write_text(json.dumps(provenance,indent=2)+'\n')
    return np.load(cache),provenance


def scale_bar(ax,bounds):
    x0,y0,x1,y1=bounds;x=x0+30;y=y1-30
    stroke=[pe.Stroke(linewidth=4,foreground='black'),pe.Normal()]
    ax.plot([x,x+100],[y,y],lw=3,color='white',solid_capstyle='butt',zorder=9,path_effects=stroke)
    ax.text(x+50,y-10,'100 µm',color='white',ha='center',va='bottom',fontsize=11,zorder=9,
            path_effects=[pe.withStroke(linewidth=2.5,foreground='black')])


def tile_assignment(d,x,y,case):
    d=d.copy();d['tile_x']=np.floor_divide(d[x],200).astype(int);d['tile_y']=np.floor_divide(d[y],200).astype(int)
    d['tile_id']=str(case)+'_200_'+d.tile_x.astype(str)+'_'+d.tile_y.astype(str)
    return d


def build_figures():
    for p in [DATA,AUD,FIG]:p.mkdir(parents=True,exist_ok=True)
    selection=json.loads((OUT/'audit/h8_grid_figure_revision/validation.json').read_text())['donors']
    immune_labels=json.loads((APP/'uniform_release.json').read_text())['label_groups']['immune']
    all_tiles=pd.read_parquet(SOURCE/'h8_all_tissue_tiles.parquet')
    all_tiles=all_tiles[all_tiles.grid_um.eq(200)].copy()
    source_sha=sha(SOURCE/'h8_all_tissue_tiles.parquet')
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'svg.fonttype':'none'})
    manifest=[];validation=[]
    for chosen in selection:
        case=chosen['case_id'];state=chosen['donor_status'];bounds=chosen['zoom_bounds_um'];x0,y0,x1,y1=bounds
        tiles=all_tiles[all_tiles.case_id.eq(case)&all_tiles.x_min_um.ge(x0)&all_tiles.x_min_um.lt(x1)&all_tiles.y_min_um.ge(y0)&all_tiles.y_min_um.lt(y1)].copy()
        assert len(tiles)==16
        valid,_=valid_geometry(case)
        cells=pd.read_parquet(APP/f'cell_types/{case}.parquet')
        edge=pd.read_parquet(EDGE/f'{case}.parquet')[['object_id','edge_analysis_eligible','endocrine_object_id']]
        cells=cells.merge(edge,on='object_id',validate='1:1')
        measured=cells[cells.edge_analysis_eligible].copy()
        eligible=measured[shapely.covers(valid,shapely.points(measured.x_um,measured.y_um))].copy()
        immune=eligible[eligible.phenotype.isin(immune_labels)].copy()
        immune=tile_assignment(immune,'x_um','y_um',case)
        immune=immune[immune.tile_id.isin(tiles.tile_id)].copy()
        census=pd.read_parquet(SOURCE/f'by_donor/{case}_census.parquet')
        geo=pd.read_parquet(SOURCE/f'by_donor/{case}_geometry.parquet')[['object_name','geometry_wkb']]
        objects=census.merge(geo,on='object_name',validate='1:1')
        assert np.array_equal(objects.small_beta_cluster_observed,
            objects.object_class.eq('EndocrineCluster')&objects.n_endocrine.between(2,9)&objects.n_beta.gt(0))
        objects=objects[objects.density_eligible&objects.small_beta_cluster_observed].copy()
        objects=tile_assignment(objects,'centroid_x_um','centroid_y_um',case)
        objects=objects[objects.tile_id.isin(tiles.tile_id)].copy().sort_values(['tile_y','tile_x','object_name'])
        objects['display_id']=['C'+str(i+1) for i in range(len(objects))]
        beta=measured[measured.phenotype.eq('Beta cell')&measured.endocrine_object_id.isin(objects.object_id)].copy()
        beta['display_id']=beta.endocrine_object_id.map(objects.set_index('object_id').display_id)
        for r in objects.itertuples():
            assert int(beta.endocrine_object_id.eq(r.object_id).sum())==r.n_beta
        comparisons=tiles[['tile_id','tile_x','tile_y','x_min_um','y_min_um','valid_area_um2','small_beta_cluster_observed','immune_cells']].copy()
        comparisons['overlay_clusters']=comparisons.tile_id.map(objects.groupby('tile_id').size()).fillna(0).astype(int)
        comparisons['overlay_immune_cells']=comparisons.tile_id.map(immune.groupby('tile_id').size()).fillna(0).astype(int)
        assert np.array_equal(comparisons.small_beta_cluster_observed,comparisons.overlay_clusters)
        assert np.array_equal(comparisons.immune_cells,comparisons.overlay_immune_cells)
        comparisons.to_csv(AUD/f'{case}_tile_count_reconciliation.csv',index=False)
        immune.to_csv(DATA/f'{case}_counted_immune_cells.csv',index=False)
        beta.to_csv(DATA/f'{case}_cluster_beta_cells.csv',index=False)
        objects.drop(columns='geometry_wkb').to_csv(DATA/f'{case}_counted_clusters.csv',index=False)
        objects.to_parquet(DATA/f'{case}_counted_cluster_geometries.parquet',index=False)
        arrays,provenance=prepare(case,bounds)
        scaled={m:np.clip((arrays[m].astype(np.float32)-provenance['display_ranges'][m][0])/
                          (provenance['display_ranges'][m][1]-provenance['display_ranges'][m][0]),0,1) for m in MARKERS}
        dapi=scaled['DAPI']*.55
        ins=scaled['INS'];myeloid=np.maximum(scaled['CD68'],scaled['CD163'])
        beta_rgb=np.clip(np.stack([dapi*.5,ins+dapi*.5,dapi],-1),0,1)
        immune_rgb=np.clip(np.stack([scaled['CD45']+dapi*.45,myeloid+dapi*.45,myeloid+dapi],-1),0,1)
        fig,axes=plt.subplots(1,2,figsize=(17,10.3))
        fig.subplots_adjust(left=.035,right=.995,bottom=.17,top=.87,wspace=.075)
        for ax,rgb,label,field in zip(axes,[beta_rgb,immune_rgb],['A  Counted β-bearing clusters','B  Counted immune cells'],['overlay_clusters','overlay_immune_cells']):
            ax.imshow(rgb,extent=arrays['extent_um'],interpolation='nearest',origin='upper')
            ax.set_xlim(x0,x1);ax.set_ylim(y1,y0);ax.set_aspect('equal')
            for x in np.arange(x0,x1+1,200):ax.axvline(x,color='white',lw=.6,alpha=.65,zorder=3)
            for y in np.arange(y0,y1+1,200):ax.axhline(y,color='white',lw=.6,alpha=.65,zorder=3)
            polygon_lines(ax,valid.intersection(shapely.box(*bounds)),'#ff50d1',lw=.65,alpha=.85)
            for r in comparisons.itertuples():
                ax.text(r.x_min_um+8,r.y_min_um+10,f'n={getattr(r,field)}',fontsize=9,va='top',ha='left',color='white',zorder=7,
                        bbox=dict(boxstyle='round,pad=.12',fc='black',ec='none',alpha=.75))
            ax.set_xticks(np.arange(x0+100,x1,200));ax.set_xticklabels(['1','2','3','4'])
            ax.set_yticks(np.arange(y0+100,y1,200));ax.set_yticklabels(['A','B','C','D'])
            ax.tick_params(length=0,pad=6,labelsize=11)
            for spine in ax.spines.values():spine.set_visible(False)
            ax.set_title(label,loc='left',fontsize=14,pad=13)
            scale_bar(ax,bounds)
        for r in objects.itertuples():
            geom=shapely.from_wkb(r.geometry_wkb)
            polygon_lines(axes[0],geom,CLUSTER_COLOR,lw=1.1,zorder=5)
            label_x=min(x1-24,max(x0+24,r.centroid_x_um+20))
            label_y=min(y1-50,max(y0+35,r.centroid_y_um-20))
            axes[0].annotate(r.display_id,xy=(r.centroid_x_um,r.centroid_y_um),xytext=(label_x,label_y),
                fontsize=10,color=CLUSTER_COLOR,fontweight='bold',ha='center',va='center',zorder=8,
                arrowprops=dict(arrowstyle='-',lw=.7,color=CLUSTER_COLOR),
                bbox=dict(fc='black',ec='none',alpha=.7,pad=1.2))
        axes[0].scatter(beta.x_um,beta.y_um,s=13,facecolors='none',edgecolors=BETA_COLOR,linewidths=.65,zorder=6)
        axes[1].scatter(immune.x_um,immune.y_um,s=12,facecolors='none',edgecolors=IMMUNE_COLOR,linewidths=.65,zorder=6)
        handles=[Line2D([],[],color=CLUSTER_COLOR,lw=1.5,label='Counted cluster outline'),
                 Line2D([],[],marker='o',markerfacecolor='none',markeredgecolor=BETA_COLOR,ls='',label='Accepted β cell in counted cluster'),
                 Line2D([],[],marker='o',markerfacecolor='none',markeredgecolor='black',ls='',label='Counted immune cell (white ring)'),
                 Line2D([],[],color='#ff50d1',lw=1,label='Valid tissue boundary')]
        fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.5,.052),ncols=4,fontsize=10,frameon=False)
        title=f'Counted cells in the tissue-grid region · {state}, donor {case}'
        fig.suptitle(title,fontsize=18,fontweight='bold',y=.985)
        cluster_word = 'cluster' if len(objects)==1 else 'clusters'
        summary=f'Same 800 × 800 µm region as the grid enlargement   |   200 µm tiles   |   {len(objects)} counted {cluster_word}   |   {len(immune):,} counted immune cells'
        fig.text(.5,.94,summary,ha='center',fontsize=12)
        fig.text(.5,.105,'A: INS green; DAPI blue-gray     B: CD45 red; CD68/CD163 cyan; DAPI blue-gray',ha='center',fontsize=11)
        fig.text(.5,.015,'Tile labels give the counted objects or cells (n). Rings identify accepted cells; raw stain intensity is shown only to locate them.',ha='center',fontsize=10)
        stem=f'h8_counted_tissue_images_{case}'
        for ext in ['png','svg']:fig.savefig(FIG/f'{stem}.{ext}',dpi=320,bbox_inches='tight',facecolor='white')
        plt.close(fig)
        ids='; '.join(f'{r.display_id} = {r.object_name} ({r.n_beta} β '+('cell' if r.n_beta==1 else 'cells')+f' / {r.n_endocrine} endocrine cells)' for r in objects.itertuples())
        legend=(f'Current donor {case} ({state}), exactly the 800 × 800 µm region shown in the companion tissue-grid enlargement: '
            f'x={x0}–{x1} µm, y={y0}–{y1} µm. A shows INS in green and DAPI in blue-gray; cyan outlines mark all {len(objects)} counted '
            'small β-bearing EndocrineClusters and yellow rings their accepted β-cell centroids. The endpoint is a complete, density-eligible '
            'EndocrineCluster containing 2–9 accepted endocrine core cells and at least one accepted β cell. Other INS-positive objects are '
            'visible but do not meet this endpoint definition and are not added to these counts. Cluster assignment to a 200-µm tile uses its '
            'centroid, even if its outline crosses a tile line. '+ids+'. '
            f'B shows CD45 in red, the maximum of individually scaled CD68/CD163 channels in cyan, and DAPI in blue-gray. White rings mark '
            f'the centroids of all {len(immune):,} edge-eligible cells with an accepted immune phenotype inside the valid tissue in this region. '
            'Immune identity includes the app’s accepted T-cell, B-cell, macrophage and Hematopoietic CD45+ classes; it is not recomputed '
            'from the displayed channels. Magenta shows the same valid-tissue boundary used by the grid denominators. Rows A–D and columns '
            '1–4 orient the same 16 tiles in both views. Tile labels show the counted n; all 16 cluster counts and all 16 immune counts '
            'exactly reproduce the existing grid data, including zeros. Scale bars: 100 µm. Actual TIFF pixels are displayed with per-channel '
            'linear 1st–99.7th percentile crop limits recorded in the source audit. Image intensity is only for visualization; accepted identities, '
            'geometry, thresholds, measurements and statistical results are unchanged.')
        lp=FIG/f'{stem}_legend.txt';lp.write_text(legend+'\n')
        manifest.append(dict(hypothesis='H8',title=title,path=str(FIG/f'{stem}.png'),svg=str(FIG/f'{stem}.svg'),legend=legend,legend_path=str(lp),object_class='Tissue'))
        validation.append(dict(case_id=case,donor_status=state,bounds_um=bounds,tiles=16,counted_clusters=len(objects),cluster_beta_cells=len(beta),
            counted_immune_cells=len(immune),all_tile_counts_exact=True,cluster_criterion_exact=True,source_pixels=str(DATA/f'{case}_source_roi.npz'),
            image_provenance=str(DATA/f'{case}_image_provenance.json'),cell_source_sha256=sha(APP/f'cell_types/{case}.parquet'),
            cell_edge_source_sha256=sha(EDGE/f'{case}.parquet'),object_census_sha256=sha(SOURCE/f'by_donor/{case}_census.parquet'),
            object_geometry_sha256=sha(SOURCE/f'by_donor/{case}_geometry.parquet')))
        print(case,'clusters',len(objects),'beta cells',len(beta),'immune cells',len(immune),flush=True)
    assert sha(SOURCE/'h8_all_tissue_tiles.parquet')==source_sha
    (AUD/'figure_manifest.json').write_text(json.dumps(manifest,indent=2,ensure_ascii=False)+'\n')
    (AUD/'validation.json').write_text(json.dumps(dict(status='passed',source_tile_sha256=source_sha,source_measurements_changed=False,
        statistics_refitted=False,Prism_exports=0,examples=validation),indent=2,ensure_ascii=False)+'\n')
    return manifest


if __name__=='__main__':build_figures()
