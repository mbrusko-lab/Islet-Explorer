#!/usr/bin/env python3
"""Current image crops illustrating existing H2–H4 measurements."""
from pathlib import Path
import gzip, hashlib, json, math, sys, xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
import shapely
from shapely.geometry import shape
import tifffile
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'external/Phenocycler_Analysis'))
from phenocycler.spatial import read_ome_region
from h1_features_20261022 import geometry,union_local,PIXEL_UM
from h1_multipanel_images_20261105 import draw,bar,canvas
def crossing_geometry(core,vessels,tree):
 crossings=[]
 for i in tree.query(core,predicate='intersects'):
  v=vessels[i]
  if v.intersection(core).area>1e-9 and v.difference(core).area>1e-9:
   x=v.intersection(core.boundary)
   if not x.is_empty:crossings.append(x)
 return shapely.union_all(crossings),len(crossings)
APP=ROOT/'data/development/uniform-20donor-20261102-component-app-v2'
BASE=ROOT/'output/remaining_hypotheses_20261105/h2_h4';OUT=BASE/'examples'
CASE=6533; MARKERS=['DAPI','ColIV','CD31','CHGA','LGALS3','panCK']
def sha(p):
 with open(p,'rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
def main():
 OUT.mkdir(exist_ok=True)
 tables={h:pd.read_parquet(BASE/'data'/f'{h}_objects.parquet')for h in ['h2','h3','h4']}
 h3=tables['h3'].query('case_id==@CASE and width_um==10');h4=tables['h4'].query('case_id==@CASE and variant=="primary"')
 common=set(h3.islet_id)&set(h4.islet_id)&set(tables['h2'].islet_id)
 selections=[]
 for cl in ['Islet','EndocrineCluster']:
  q=h3[h3.object_class.eq(cl)&h3.islet_id.isin(common)].copy();median=q.core_area_um2.median()
  q['selection_distance']=(q.core_area_um2-median).abs();r=q.sort_values(['selection_distance','islet_id']).iloc[0].copy();r['selection_median_area_um2']=median;selections.append(r)
 selected=pd.DataFrame(selections);selected.to_csv(OUT/'selected_examples.csv',index=False)
 cores,expanded,tissue,repairs,geometry_path=geometry(APP,CASE);exp=np.asarray(list(expanded.values()),dtype=object);etree=shapely.STRtree(exp)
 features=json.loads(gzip.decompress(geometry_path.read_bytes()))['features'];vessels=[]
 for f in features:
  if f['properties'].get('classification',{}).get('name')=='Capillary':
   g=shapely.transform(shapely.make_valid(shape(f['geometry'])),lambda p:p*PIXEL_UM)
   vessels.extend([p for p in shapely.get_parts(g)if p.geom_type=='Polygon'])
 vtree=shapely.STRtree(vessels)
 cells=pd.read_parquet(APP/'cell_types'/f'{CASE}.parquet').set_index('object_id',drop=False)
 flags=pd.read_parquet(ROOT/'output/app_hypotheses_20261104/shared/edge/cells'/f'{CASE}.parquet').set_index('object_id')
 members=pd.read_parquet(ROOT/'output/app_hypotheses_20261104/h1_h4/data/binary_source_memberships.parquet')
 near_members=pd.read_parquet(ROOT/'output/app_hypotheses_20261104/h1_h4/geometry'/f'{CASE}_memberships.parquet')
 ipath=APP/'images'/f'T1D_{CASE}.ome.tiff';source=next(x for x in json.loads((APP/'image_sources.json').read_text())if x['image']==ipath.name)
 assert ipath.resolve()==Path(source['source'])and ipath.stat().st_size==source['bytes']
 audit={'case_id':CASE,'image':str(ipath),'resolved_image':str(ipath.resolve()),'image_bytes':ipath.stat().st_size,'geometry':str(geometry_path),'geometry_sha256':sha(geometry_path),'cell_types_sha256':sha(APP/'cell_types'/f'{CASE}.parquet'),'selection':'Nearest class-specific median core area among donor6533 objects eligible for all three primary measurements; no measured association or statistical result used.','pixel_size_um':PIXEL_UM,'examples':[]}
 with tifffile.TiffFile(ipath)as tf:
  xml=tf.ome_metadata;names=[n.get('Name')for n in ET.fromstring(xml).findall('.//{*}Pixels/{*}Channel')];audit['ome_metadata_sha256']=hashlib.sha256(xml.encode()).hexdigest();ranges={}
  for m in MARKERS:
   a=tf.series[0].levels[-1].pages[names.index(m)].asarray(maxworkers=1);lo,hi=np.quantile(a,[.001,.9995]);ranges[m]=[float(lo),float(max(lo+1,hi))]
  audit['display_ranges']=ranges;audit['display_method']='Linear clipping at full-image coarsest-pyramid 0.1 and 99.95 percentiles, fixed per channel across crops. Display only.'
  for r in selections:
   cl=r.object_class;core=cores[r.object_name][1];peri=expanded[r.object_name].difference(core);outer=core.buffer(100);field=outer.difference(core.buffer(20)).intersection(tissue).difference(union_local(etree,exp,outer))
   crossing,ncross=crossing_geometry(core,vessels,vtree);band=core.intersection(core.boundary.buffer(10));near=core.intersection(crossing.buffer(10)).intersection(band);reference=band.difference(near)
   assert np.allclose([near.area,reference.area],[r.near_area_um2,r.reference_area_um2],atol=1e-6,rtol=1e-9)
   nm=near_members[near_members.islet_id.eq(r.islet_id)&near_members.width_um.eq(10)];nm=nm[nm.object_id.map(flags.edge_analysis_eligible).fillna(False)];assert (nm.compartment.eq('near').sum(),nm.compartment.eq('reference').sum())==(r.n_near,r.n_reference)
   b=outer.bounds;w=math.ceil((max(b[2]-b[0],b[3]-b[1])+30)/25)*25;cx,cy=(b[0]+b[2])/2,(b[1]+b[3])/2
   px=[math.floor((cx-w/2)/PIXEL_UM),math.floor((cy-w/2)/PIXEL_UM),math.ceil((cx+w/2)/PIXEL_UM),math.ceil((cy+w/2)/PIXEL_UM)];x0,y0,x1,y1=px;bounds=np.asarray(px)*PIXEL_UM;extent=[bounds[0],bounds[2],bounds[3],bounds[1]]
   arrays={m:read_ome_region(tf,0,names.index(m),y0,y1,x0,x1)for m in MARKERS};sc={m:np.clip((a.astype(float)-ranges[m][0])/(ranges[m][1]-ranges[m][0]),0,1)for m,a in arrays.items()}
   np.savez_compressed(OUT/f'{cl}_source_arrays.npz',**arrays,extent_um=extent)
   mem=members[members.islet_id.eq(r.islet_id)&members.LGALS3_pos.eq(1)].copy();mem=mem[mem.object_id.map(flags.edge_analysis_eligible).fillna(False)]
   macrophage=mem[mem.phenotype.str.contains('Macrophage',case=False)];epithelial=mem[mem.phenotype.eq('Exocrine')&(mem.ECAD_pos.eq(1)|mem.panCK_pos.eq(1))]
   h4row=h4[h4.islet_id.eq(r.islet_id)].iloc[0];assert (len(macrophage),len(epithelial))==(h4row.n_macrophage_positive,h4row.n_epithelial_positive)
   for h,red,green in [('h2','CD31','ColIV'),('h3','CD31','CHGA'),('h4','panCK','LGALS3')]:
    rgb=np.stack([sc[red],sc[green],sc['DAPI']],axis=-1);fig,ax=canvas(bounds);ax.imshow(rgb,extent=extent,interpolation='nearest')
    if h=='h2':
     draw(ax,field,'#ec9dff',.8);draw(ax,peri,'#00d8ff',1);draw(ax,core.boundary.buffer(2),'white',.6);draw(ax,core,'#ffdb59',1.2)
    elif h=='h3':
     draw(ax,core,'#ffdb59',1);draw(ax,near,'#ffdb59',1.5);draw(ax,reference,'#00d8ff',1.5)
     p=cells.loc[nm.object_id];ax.scatter(p.x_um,p.y_um,s=20,facecolors='none',edgecolors='white',lw=.8)
    else:
     draw(ax,peri,'#00d8ff',1);draw(ax,core,'#ffdb59',1.2)
     for subset,color in [(macrophage,'white'),(epithelial,'#ff8618')]:
      p=cells.loc[subset.object_id];ax.scatter(p.x_um,p.y_um,s=30,facecolors='none',edgecolors=color,lw=1)
    plotbounds=bounds
    if h!='h2':
     cb=core.bounds;cw=max(120,max(cb[2]-cb[0],cb[3]-cb[1])+70);ccx,ccy=(cb[0]+cb[2])/2,(cb[1]+cb[3])/2
     plotbounds=[ccx-cw/2,ccy-cw/2,ccx+cw/2,ccy+cw/2];ax.set_xlim(plotbounds[0],plotbounds[2]);ax.set_ylim(plotbounds[3],plotbounds[1])
    bar(ax,plotbounds);fig.savefig(OUT/f'{h}_{cl}.png',dpi=200);plt.close(fig)
   audit['examples'].append({'object_class':cl,'islet_id':r.islet_id,'object_name':r.object_name,'pixel_bounds':px,'near_area_um2':near.area,'reference_area_um2':reference.area,'n_near':int(r.n_near),'n_reference':int(r.n_reference),'n_LGALS3_macrophage':len(macrophage),'n_LGALS3_epithelial':len(epithelial),'existing_measurement_match':True,'channel_pixel_sha256':{m:hashlib.sha256(a.tobytes()).hexdigest()for m,a in arrays.items()}})
   print(cl,r.islet_id,flush=True)
 (OUT/'provenance.json').write_text(json.dumps(audit,indent=2)+'\n')
 legends={
 'H2':'DAPI blue, ColIV green, CD31 red. Yellow: endocrine core; cyan: 0–20 µm peri; lilac: surrounding tissue 20–100 µm from the core, clipped to tissue and excluding other endocrine neighborhoods. White outlines: symmetric ±2 µm boundary band. Coverage is calculated from accepted ColIV structure pixels in this band after removing capillary pixels.',
 'H3':'DAPI blue, CHGA green, CD31 red. Yellow outlines mark the core and vessel-near parts of its inner 10 µm boundary band; cyan marks the complementary reference compartment. White rings: accepted immune-cell centroids in the measured compartments. Existing compartment areas and immune counts are reproduced exactly.',
 'H4':'DAPI blue, LGALS3 green, panCK red. Yellow: endocrine core; cyan: 0–20 µm peri. White rings: accepted LGALS3-positive macrophages; orange rings: accepted LGALS3-positive Exocrine cells positive for ECAD or panCK. Counts reproduce the existing source-allocation input. Fluorescence is displayed only; the analysis uses existing binary positivity calls.'}
 manifest=[]
 for h in ['H2','H3','H4']:
  fig,axs=plt.subplots(1,2,figsize=(10,5.5))
  for ax,cl in zip(axs,['Islet','EndocrineCluster']):ax.imshow(plt.imread(OUT/f'{h.lower()}_{cl}.png'));ax.axis('off');ax.set_title('Islet'if cl=='Islet'else'Endocrine cluster',fontsize=14)
  title={'H2':'Boundary coverage and surrounding tissue','H3':'Vessel-near and reference boundary compartments','H4':'LGALS3-positive source assignments'}[h];fig.suptitle(title,fontsize=16);fig.tight_layout()
  stem=OUT/f'{h.lower()}_technique_examples'
  for ext in ['png','svg']:fig.savefig(stem.with_suffix('.'+ext),dpi=180,bbox_inches='tight',facecolor='white')
  plt.close(fig)
  legend=legends[h]+' Authentic current CODEX images from T1D donor6533. One object per physical class selected nearest the median core area among those with all three existing primary measurements. This selection does not use an association estimate or test result. Scale bars 50 µm. Channel ranges are fixed across the two crops and recorded in provenance.'
  stem.with_name(stem.name+'_legend.txt').write_text(legend+'\n');manifest.append(dict(hypothesis=h,title=title,path=str(stem.with_suffix('.png')),legend=legend,object_class='Separate Islet and EndocrineCluster examples'))
 (OUT/'figure_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
if __name__=='__main__':main()
