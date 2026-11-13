#!/usr/bin/env python3
"""Authentic CODEX crops with the exact H1 region and accepted-cell overlays."""
from pathlib import Path
import hashlib,json,math,sys,xml.etree.ElementTree as ET
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.patches import PathPatch
from matplotlib.path import Path as MplPath
from PIL import Image
import numpy as np
import pandas as pd
import shapely
from shapely.geometry import mapping
from shapely.geometry.polygon import orient
import tifffile

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'external/Phenocycler_Analysis'))
from phenocycler.spatial import read_ome_region
from h1_features_20261022 import geometry,union_local,PIXEL_UM
APP=ROOT/'data/development/uniform-20donor-20261102-component-app-v2'
INPUT=ROOT/'output/h1_separated_20261105/data/h1_islet_objects.csv'
OUT=ROOT/'output/h1_multipanel_20261105/examples'
CASE=6533
MARKERS=['DAPI','CHGA','INS','CD45']
COLORS={'core':'#ffdb59','peri':'#00d8ff','surrounding':'#ec9dff'}

def sha(p):
    with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def polygons(g):
    if g.geom_type=='Polygon':yield g
    elif hasattr(g,'geoms'):
        for x in g.geoms:yield from polygons(x)

def draw(ax,g,color,lw=1.1):
    for poly in polygons(g):
        vertices=[];codes=[]
        for ring in [orient(poly,sign=1).exterior,*orient(poly,sign=1).interiors]:
            xy=np.asarray(ring.coords);vertices.extend(xy)
            codes.extend([MplPath.MOVETO]+[MplPath.LINETO]*(len(xy)-2)+[MplPath.CLOSEPOLY])
        ax.add_patch(PathPatch(MplPath(np.asarray(vertices),codes),facecolor='none',edgecolor=color,lw=lw,zorder=3))

def canvas(bounds):
    fig=plt.figure(figsize=(4.5,4.5));ax=fig.add_axes([0,0,1,1])
    ax.set_xlim(bounds[0],bounds[2]);ax.set_ylim(bounds[3],bounds[1]);ax.set_aspect('equal');ax.axis('off')
    return fig,ax

def bar(ax,bounds):
    x,y=bounds[0]+17,bounds[3]-17
    ax.plot([x,x+50],[y,y],color='white',lw=2.5,solid_capstyle='butt',zorder=10,
            path_effects=[pe.Stroke(linewidth=4,foreground='black'),pe.Normal()])
    ax.text(x+25,y-5,'50 µm',color='white',ha='center',va='bottom',fontsize=10,zorder=10,
            path_effects=[pe.Stroke(linewidth=2.2,foreground='black'),pe.Normal()])

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    frame=pd.read_csv(INPUT).query('case_id == @CASE').copy();chosen=[]
    for positive in [True,False]:
        q=frame.loc[frame.n_beta_core.gt(0).eq(positive)].copy();median=float(q.core_area_um2.median())
        q['selection_distance']=(q.core_area_um2-median).abs().round(8)
        q=q.sort_values(['selection_distance','islet_id'],kind='stable');r=q.iloc[0].copy()
        r['selection_median_area_um2']=median;r['selection_candidates']=len(q)
        r['beta_subset']='beta_positive' if positive else 'beta_absent';chosen.append(r)
    selected=pd.DataFrame(chosen);selected.to_csv(OUT/'selected_examples.csv',index=False)
    cores,expanded,tissue,repairs,geometry_path=geometry(APP,CASE)
    exp=np.asarray(list(expanded.values()),dtype=object);etree=shapely.STRtree(exp)
    cells=pd.read_parquet(APP/'cell_types'/f'{CASE}.parquet')
    flags=pd.read_parquet(ROOT/'output/app_hypotheses_20261104/shared/edge/cells'/f'{CASE}.parquet')
    keeps=flags.set_index('object_id').loc[cells.object_id,'edge_analysis_eligible'].to_numpy(bool)
    immune_labels=json.loads((APP/'uniform_release.json').read_text())['label_groups']['immune']
    immune=cells.phenotype.isin(immune_labels).to_numpy();beta=cells.phenotype.eq('Beta cell').to_numpy()
    cell_core=cells.cell_region.eq('core').to_numpy()
    tree=shapely.STRtree(shapely.points(cells[['x_um','y_um']].to_numpy()))
    packages=[];width=0
    for _,f in selected.iterrows():
        core=cores[f.object_name][1];peri=expanded[f.object_name].difference(core);outer=core.buffer(100)
        field=outer.difference(core.buffer(20)).intersection(tissue).difference(union_local(etree,exp,outer))
        ci=np.flatnonzero(cell_core&cells.islet_name.eq(f.object_name).to_numpy())
        pi=tree.query(peri,predicate='covers');pi=pi[~cell_core[pi]];fi=tree.query(field,predicate='covers')
        ci=ci[keeps[ci]];pi=pi[keeps[pi]];fi=fi[keeps[fi]]
        assert [int(immune[x].sum()) for x in [ci,pi,fi]]==[f.n_immune_core,f.n_immune_peri,f.n_immune_field20_100]
        assert int(beta[ci].sum())==f.n_beta_core
        assert np.allclose([core.area,peri.area,field.area],[f.core_area_um2,f.peri_area_um2,f.field20_100_area_um2],rtol=1e-10,atol=1e-5)
        b=outer.bounds;width=max(width,max(b[2]-b[0],b[3]-b[1])+35)
        packages.append(dict(f=f,regions={'core':core,'peri':peri,'surrounding':field},ci=ci,pi=pi,fi=fi,
                             center=((b[0]+b[2])/2,(b[1]+b[3])/2)))
    width=math.ceil(width/25)*25
    image_path=APP/'images'/f'T1D_{CASE}.ome.tiff'
    src=next(x for x in json.loads((APP/'image_sources.json').read_text()) if x['image']==image_path.name)
    assert image_path.resolve()==Path(src['source']) and image_path.stat().st_size==src['bytes']
    provenance=dict(case_id=CASE,donor_status='T1D',selection='Within donor6533, nearest median core area separately by beta-cell presence; distance rounded8decimals and ties by isletID. Immune measurements and association statistics are not selection criteria.',
        input=str(INPUT),input_sha256=sha(INPUT),image=str(image_path),resolved_image=str(image_path.resolve()),
        image_bytes=image_path.stat().st_size,geometry=str(geometry_path),geometry_sha256=sha(geometry_path),
        cells_sha256=sha(APP/'cell_types'/f'{CASE}.parquet'),analysis_pixel_size_um=PIXEL_UM,
        shared_nominal_width_um=width,geometry_repairs_on_load=repairs,region_colors=COLORS,examples=[])
    records=[]
    with tifffile.TiffFile(image_path) as tf:
        xml=tf.ome_metadata;doc=ET.fromstring(xml);names=[n.get('Name') for n in doc.findall('.//{*}Pixels/{*}Channel')]
        pixels=doc.find('.//{*}Pixels');provenance['embedded_ome_metadata_sha256']=hashlib.sha256(xml.encode()).hexdigest()
        provenance['ome_pixel_size_x_mm']=pixels.get('PhysicalSizeX');provenance['ome_pixel_size_y_mm']=pixels.get('PhysicalSizeY')
        provenance['channel_indices_zero_based']={m:names.index(m) for m in MARKERS};ranges={}
        for m in MARKERS:
            a=tf.series[0].levels[-1].pages[names.index(m)].asarray(maxworkers=1)
            lo,hi=np.quantile(a,[.001,.9995]);ranges[m]=[float(lo),float(max(lo+1,hi))]
        provenance['display_ranges']=ranges
        provenance['display_method']='Linear clipping at full-image coarsest-pyramid0.1 and99.95percentiles, fixed per channel across both crops. No gamma, local contrast, denoising, or pixel synthesis.'
        for obj in packages:
            f=obj['f'];stem=f.beta_subset;cx,cy=obj['center'];half=width/2
            bx=[math.floor((cx-half)/PIXEL_UM),math.floor((cy-half)/PIXEL_UM),math.ceil((cx+half)/PIXEL_UM),math.ceil((cy+half)/PIXEL_UM)]
            x0,y0,x1,y1=bx;assert x0>=0 and y0>=0 and x1<=tf.pages[0].shape[1] and y1<=tf.pages[0].shape[0]
            bounds=[v*PIXEL_UM for v in bx];extent=[bounds[0],bounds[2],bounds[3],bounds[1]]
            channels={m:read_ome_region(tf,0,names.index(m),y0,y1,x0,x1) for m in MARKERS}
            scaled={m:np.clip((a.astype(float)-ranges[m][0])/(ranges[m][1]-ranges[m][0]),0,1) for m,a in channels.items()}
            rgb_chga=np.stack([scaled['CD45'],scaled['CHGA'],scaled['DAPI']],axis=-1)
            rgb_ins=np.stack([scaled['CD45'],scaled['INS'],scaled['DAPI']],axis=-1)
            np.savez_compressed(OUT/f'{stem}_source_arrays.npz',**channels,rgb_chga=rgb_chga.astype(np.float32),rgb_ins=rgb_ins.astype(np.float32),extent_um=extent)
            visible=np.flatnonzero((cells.x_um>=bounds[0])&(cells.x_um<=bounds[2])&(cells.y_um>=bounds[1])&(cells.y_um<=bounds[3]))
            focal=np.unique(np.r_[obj['ci'],obj['pi'],obj['fi']]);immune_ids=focal[immune[focal]];beta_ids=obj['ci'][beta[obj['ci']]]
            subset=cells.iloc[visible].copy();subset['focal_region']='outside'
            for name,key in [('core','ci'),('peri','pi'),('surrounding','fi')]:subset.loc[subset.index.isin(obj[key]),'focal_region']=name
            subset['accepted_immune']=immune[visible];subset['accepted_beta']=beta[visible]
            subset.to_csv(OUT/f'{stem}_visible_cells.csv',index=False)
            for variant,rgb in [('chga',rgb_chga),('ins',rgb_ins)]:
                Image.fromarray(np.uint8(np.rint(rgb*255))).save(OUT/f'{stem}_{variant}_clean.png')
                for with_cells in [False,True]:
                    fig,ax=canvas(bounds);ax.imshow(rgb,extent=extent,interpolation='nearest')
                    for region in ['surrounding','peri','core']:draw(ax,obj['regions'][region],COLORS[region],lw=1 if region=='surrounding' else 1.4)
                    if with_cells:
                        ax.scatter(cells.iloc[immune_ids].x_um,cells.iloc[immune_ids].y_um,s=19,facecolors='none',edgecolors='white',linewidths=.65,zorder=5)
                        ax.scatter(cells.iloc[beta_ids].x_um,cells.iloc[beta_ids].y_um,s=16,facecolors='none',edgecolors='#00ff87',linewidths=.65,zorder=4)
                    bar(ax,bounds);suffix='regions_cells' if with_cells else 'regions'
                    fig.savefig(OUT/f'{stem}_{variant}_{suffix}.png',dpi=240);plt.close(fig)
            geo=dict(type='FeatureCollection',features=[dict(type='Feature',properties={'region':r},geometry=mapping(g)) for r,g in obj['regions'].items()])
            (OUT/f'{stem}_regions_um.geojson').write_text(json.dumps(geo))
            for name,key in [('core','ci'),('peri','pi'),('surrounding','fi')]:
                count=int(immune[obj[key]].sum());area=float(obj['regions'][name].area)
                records.append(dict(beta_subset=stem,islet_id=f.islet_id,region=name,immune_cells=count,area_um2=area,area_mm2=area/1e6,immune_cells_per_mm2=count*1e6/area,beta_cells_core=int(f.n_beta_core)))
            provenance['examples'].append(dict(beta_subset=stem,islet_id=f.islet_id,object_name=f.object_name,
                selection_median_area_um2=f.selection_median_area_um2,selection_candidates=int(f.selection_candidates),
                pixel_bounds_xyxy=bx,bounds_um_xyxy=bounds,extent_um=extent,beta_cells_core=int(f.n_beta_core),
                immune_core=int(f.n_immune_core),immune_peri=int(f.n_immune_peri),immune_surrounding=int(f.n_immune_field20_100),
                immune_fraction_core=float(f.immune_localization_fraction),
                channel_pixel_sha256={m:hashlib.sha256(a.tobytes()).hexdigest() for m,a in channels.items()},exact_analysis_counts_and_areas_match=True))
            print(f.islet_id,stem,channels['DAPI'].shape,flush=True)
    pd.DataFrame(records).to_csv(OUT/'example_region_measurements.csv',index=False)
    (OUT/'provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
    manifest=[dict(subset=x['beta_subset'],donor_status='T1D',case_id=CASE,
        panel_png=str(OUT/f"{x['beta_subset']}_chga_regions_cells.png"),
        raw_png=str(OUT/f"{x['beta_subset']}_chga_clean.png"),
        regions_png=str(OUT/f"{x['beta_subset']}_chga_regions.png"),
        ins_panel_png=str(OUT/f"{x['beta_subset']}_ins_regions_cells.png"),
        source_arrays=str(OUT/f"{x['beta_subset']}_source_arrays.npz"),
        regions_geojson=str(OUT/f"{x['beta_subset']}_regions_um.geojson"),
        visible_cells_csv=str(OUT/f"{x['beta_subset']}_visible_cells.csv"),**x) for x in provenance['examples']]
    (OUT/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    legend=('Two illustrative islets from donor 6533 (T1D), selected nearest the median core area '
            'separately among beta-cell-present and beta-cell-absent eligible islets. The examples '
            'illustrate the measurement technique. CHGA composites show CD45 in red, CHGA in green, '
            'and DAPI in blue. INS alternatives show CD45 in red, INS in green, and DAPI in blue. '
            'Fixed per-channel linear display scaling across both crops is recorded in provenance. '
            'Image intensities are used only for display. White hollow rings mark accepted immune-cell '
            'centroids within the three measured regions. Green hollow rings mark accepted beta-cell '
            'centroids in the focal core. The core boundary is yellow, the exact 0–20 µm peri boundary '
            'is cyan, and the exact 20–100 µm surrounding-field boundary is lilac. The surrounding '
            'field is clipped to tissue and excludes islet/cluster cores and their 20 µm neighborhoods. '
            f'Distances are measured from the core boundary. Both fields are approximately {width} µm '
            'wide and have 50 µm scale bars. All immune counts, core beta-cell counts, and region areas '
            'reproduce the H1 analysis input. The analysis calibration is 0.3774 µm/pixel; embedded OME '
            'calibration is recorded separately.\n')
    (OUT/'figure_legend.txt').write_text(legend)

if __name__=='__main__':main()
