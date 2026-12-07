"""Build the 20-donor science successor from audited object removals. Never write source paths."""
import os
for var in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','NUMBA_NUM_THREADS','GDAL_NUM_THREADS'):
    os.environ[var]='1'
os.environ.setdefault('MPLCONFIGDIR','/tmp/pancv33-20261204-mpl')
import argparse,hashlib,json,multiprocessing,sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
sys.dont_write_bytecode=True
import numpy as np
import pandas as pd
import pyarrow as pa
import shapely
from rasterio import open as open_mask
from rasterio.features import shapes
from rasterio.windows import Window
from shapely.geometry import shape
from affine import Affine
import roots
RUN=roots.RUN
REPO=roots.DATA_CHECKOUT
BASE=REPO/'output/v33_registered_ki67_20261203'
DEP=BASE/'deployment'
OLD=DEP/'scientific'
NEW=RUN/'scientific'
TYP=RUN/'typing'
DELTA=RUN/'spatial_delta'
sys.path.insert(0,str(roots.CODE/'ki67_deployment'))
from build_scientific_inputs import type_counts,broad_counts,exclude_undetermined_from_named_counts
from native_object_features import nearest_islets,native_calibration
from verify_final_distances import calculate,source_hash
sys.path.insert(0,str(roots.CODE/'halo_review'))
from publish_halo_views import uniform_signed_distance
PARENT=['assigned_core_uuid','native_parent_kind','display_parent','display_name','display_region']
ID=['donor','endocrine_object_uuid','cell_uuid','region']
LAYERS=['pdpn','cd31','cd34','nerve','collagen']
REGIONS=['core','peri','core_plus_peri']
LIMIT=None

def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def jd(p):return json.loads(p.read_text())
def writej(p,obj):
    p.parent.mkdir(parents=True,exist_ok=True);tmp=p.with_suffix('.new.json')
    tmp.write_text(json.dumps(obj,indent=2,ensure_ascii=False)+'\n');tmp.replace(p)
def read(p,cols=None):
    return pd.read_parquet(p,columns=cols,use_threads=False)
def save(df,p,index=True):
    p.parent.mkdir(parents=True,exist_ok=True);s=p.with_suffix('.new.parquet')
    df.to_parquet(s,compression='zstd',index=index);s.replace(p)
def link(src,p):
    p.parent.mkdir(parents=True,exist_ok=True)
    if p.exists():
        if not p.samefile(src):raise FileExistsError(p)
    else:os.link(src,p)
def share_dir(src,p):
    p.parent.mkdir(parents=True,exist_ok=True)
    if not p.exists():p.symlink_to(src.resolve(),target_is_directory=True)
    assert p.samefile(src)
def maybe_save(df,p,src,changed,index=True):
    if changed:save(df,p,index)
    else:link(src,p)
def bytag(path,tag):
    d=read(path);return d.loc[d.donor.eq(tag)].copy()
def update_parent(df,parents):
    for col in PARENT:
        v=df.loc[parents.index,col].astype('string')
        pd.testing.assert_series_equal(v,parents['previous_'+col].astype('string'),check_names=False,check_index_type=False)
        df.loc[parents.index,col]=parents['final_'+col].array
    return df
def apply_members(base,delta):
    d=delta.drop(columns='region').rename(columns={'source_region_key':'region'})
    minus=d.loc[d.action.eq('remove'),base.columns];plus=d.loc[d.action.eq('add'),base.columns]
    keys=pd.MultiIndex.from_frame(base[ID]);remove=pd.MultiIndex.from_frame(minus[ID])
    assert keys.is_unique and remove.isin(keys).all()
    pd.testing.assert_frame_equal(base.set_index(ID).loc[remove].sort_index(),minus.set_index(ID).sort_index(),check_dtype=False,check_index_type=False)
    out=pd.concat([base.loc[~keys.isin(remove)],plus],ignore_index=True)
    assert not out.duplicated(ID).any()
    return out
def crop_area(dataset,roi):
    """Exact pixel-square overlap. Independently reconstruct foreground from horizontal pixel runs."""
    x,y,X,Y=roi.bounds
    x=max(0,int(np.floor(x)));y=max(0,int(np.floor(y)))
    X=min(dataset.width,int(np.ceil(X)));Y=min(dataset.height,int(np.ceil(Y)))
    if x>=X or y>=Y:return 0.
    fg=dataset.read(1,window=Window(x,y,X-x,Y-y))!=0
    if not fg.any():return 0.
    polys=np.array([shape(g) for g,_ in shapes(fg.astype('uint8'),mask=fg,transform=Affine.translation(x,y))],dtype=object)
    polys=shapely.make_valid(polys)
    val=shapely.area(shapely.intersection(polys,roi)).sum()
    starts_y,starts_x=np.nonzero(fg & ~np.pad(fg[:,:-1],((0,0),(1,0))))
    ends_y,ends_x=np.nonzero(fg & ~np.pad(fg[:,1:],((0,0),(0,1))))
    assert np.array_equal(starts_y,ends_y)
    bars=shapely.box(starts_x+x,starts_y+y,ends_x+x+1,ends_y+y+1)
    independent=shapely.area(shapely.intersection(bars,roi)).sum()
    np.testing.assert_allclose(val,independent,rtol=2e-10,atol=1e-7)
    return float(val)
def anatomy(tag):
    f=tag+'.parquet'; dead=ROSTER.loc[ROSTER.donor.eq(tag),'object_uuid'].tolist()
    changes=bytag(DELTA/'surviving_peri_contours.parquet',tag)
    pairs=bytag(DELTA/'membership_delta.parquet',tag)
    parents=bytag(DELTA/'cell_parent_delta.parquet',tag).set_index('cell_uuid',verify_integrity=True)
    g=read(OLD/'geometry'/f).drop(index=dead)
    for c in changes.itertuples():
        assert hashlib.sha256(g.at[c.object_uuid,'core_plus_peri_wkb']).hexdigest()==c.previous_intra_plus_peri_sha256
        g.at[c.object_uuid,'core_plus_peri_wkb']=c.intra_plus_peri_wkb
    maybe_save(g,NEW/'geometry'/f,OLD/'geometry'/f,bool(dead))
    m=read(OLD/'memberships'/f)
    if dead:m=apply_members(m,pairs)
    assert m.endocrine_object_uuid.isin(g.index).all()
    maybe_save(m,NEW/'memberships'/f,OLD/'memberships'/f,bool(dead),False)
    with LIMIT:
        for src,dest in [(BASE/'typing/inventory',TYP/'inventory'),(OLD/'inventory',NEW/'inventory')]:
            if src==BASE/'typing/inventory':assert sha(src/f)==TBASE['inventory_sha256'][tag]
            if len(parents):save(update_parent(read(src/f),parents),dest/f)
            else:link(src/f,dest/f)
    active=read(NEW/'inventory'/f,['assigned_core_uuid'])
    observed=m.loc[m.region.eq('core')].set_index('cell_uuid',verify_integrity=True).endocrine_object_uuid.sort_index()
    pd.testing.assert_series_equal(observed.astype('string'),active.assigned_core_uuid.dropna().sort_index().astype('string'),check_names=False)
    for folder,ext in [('figure_calls','.parquet'),('native_updates','.tsv.gz')]:
        source=BASE/'typing'/folder/(tag+ext)
        assert sha(source)==TBASE['donors'][tag][folder+'_sha256']
        link(source,TYP/folder/source.name)
    # The final context is a cell-keyed physical inventory, independent of the typed assay columns.
    ctx=read(NEW/'inventory'/f,PARENT);save(ctx,TYP/'cell_context'/f)
    structure=STRUCT[tag]
    assert sha(OLD/'structure_coverage'/f)==structure['coverage_sha256']
    cov=read(OLD/'structure_coverage'/f)
    cov=cov.loc[~cov.object_id.isin(dead)].copy()
    source_masks=DEP/'endocrine-retirements/final-rims/scientific/native_masks'/tag
    mask_record={x['layer']:x['corrected_sha256'] for x in structure['masks']}
    for layer in LAYERS:
        path=source_masks/(layer+'.tif')
        with LIMIT:assert sha(path)==mask_record[layer]
        if not len(changes):continue
        with LIMIT,open_mask(path) as src:
            for c in changes.itertuples():
                core=shapely.from_wkb(g.at[c.object_uuid,'core_wkb'])
                prior=shapely.from_wkb(read(OLD/'geometry'/f,['core_plus_peri_wkb']).at[c.object_uuid,'core_plus_peri_wkb'])
                final=shapely.from_wkb(c.intra_plus_peri_wkb)
                pitch=c.pixel_width_um*c.pixel_height_um
                for region,old_roi,roi in [('core',core,core),('peri',prior.difference(core),shapely.from_wkb(c.peri_wkb)),('core_plus_peri',prior.union(core),final.union(core))]:
                    key=cov.object_id.eq(c.object_uuid)&cov.region.eq(region)&cov.structure_mask.eq(layer)
                    assert key.sum()==1
                    oldv=crop_area(src,old_roi)*pitch
                    np.testing.assert_allclose([old_roi.area*pitch,oldv],cov.loc[key,['region_area_um2','structure_area_um2']].iloc[0].values.astype(float),rtol=1e-8,atol=2e-6)
                    raw=crop_area(src,roi)*pitch;area=roi.area*pitch
                    cov.loc[key,['region_area_um2','structure_area_um2','structure_area_pct']]=[area,raw,100*raw/area if area>0 else np.nan]
    maybe_save(cov,NEW/'structure_coverage'/f,OLD/'structure_coverage'/f,bool(dead),False)
    assert set(cov.object_id)==set(g.index)
    assert len(cov)==5*(len(g)+2*int(g.new_class.ne('EndocrineSingle').sum()))
    assert sha(OLD/'structure_context'/f)==structure['cell_context_sha256']
    link(OLD/'structure_context'/f,NEW/'structure_context'/f)
    row=dict(donor=tag,retired=dead,cells=len(active),objects=len(g),memberships=len(m),reconstructed_peri=len(changes),structure_masks_sha256=mask_record,coverage_sha256=sha(NEW/'structure_coverage'/f),geometry_sha256=sha(NEW/'geometry'/f),inventory_sha256=sha(TYP/'inventory'/f),final_context_sha256=sha(TYP/'cell_context'/f))
    writej(NEW/'anatomy_receipts'/(tag+'.json'),row);print('ANATOMY',tag,len(g),flush=True)
    return row

def init():
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
GATE=jd(RUN/'recompute_input.json');TBASE=jd(BASE/'typing/READY.json')
ROSTER=pd.read_csv(RUN/'retired_clusters.csv')
STRUCT={r['donor']:r for r in jd(DEP/'structural-correction/verification.json')['donors']}
if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('stage',choices=['anatomy']);args=parser.parse_args()
    assert sha(BASE/'typing/READY.json')==GATE['baseline_sha256']['typing'] and sha(OLD/'READY.json')==GATE['baseline_sha256']['science']
    for name,v in jd(DELTA/'verification.json')['outputs'].items():assert sha(DELTA/name)==v['sha256']
    tags=sorted(TBASE['donors'],key=lambda t:t not in set(ROSTER.donor))
    ctx=multiprocessing.get_context('fork');LIMIT=ctx.Semaphore(2)
    with ProcessPoolExecutor(8,mp_context=ctx,initializer=init) as pool:
        list(pool.map(anatomy,tags))
