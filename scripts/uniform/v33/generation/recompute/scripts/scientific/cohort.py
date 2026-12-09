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
import image_edges
import object_calls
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
    roots.stage_immutable_file(src,p)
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
def expected_cohort():
    """The cohort totals the run must reach: the input gate's under the served rule, else the spatial delta's replay."""
    return GATE['cohort_expected'] if object_calls.served() else jd(DELTA/'verification.json')['signed_cohort_after_in_memory_replay']
def anatomy(tag):
    f=tag+'.parquet'; retired=ROSTER.loc[ROSTER.donor.eq(tag),'object_uuid'].tolist()
    # The object call removes the objects it leaves without a class, and gives every other object its final class and name.
    no_endocrine=object_calls.unclassed(tag);dead=retired+no_endocrine;reclassed=object_calls.changed(tag)
    reshaped=object_calls.reshaped(tag);edge=object_calls.edge_changed(tag)
    # On an image whose field the run corrects, the cells outside the corrected 5 µm inset lose their edge-adjusted
    # eligibilities in the inventories, memberships and figure calls (image_edges.refresh).
    corrected=tag in image_edges.corrected()
    ring_changed=object_calls.geometry_changed(tag)
    edited=bool(dead) or bool(reclassed) or bool(reshaped) or bool(edge) or bool(ring_changed) or corrected
    changes=bytag(DELTA/'surviving_peri_contours.parquet',tag)
    pairs=bytag(DELTA/'membership_delta.parquet',tag)
    parents=bytag(DELTA/'cell_parent_delta.parquet',tag).set_index('cell_uuid',verify_integrity=True)
    source_geometry=read(OLD/'geometry'/f)
    g=source_geometry.drop(index=retired)
    g=object_calls.apply(tag,g)
    g=object_calls.apply_core_geometry(tag,g)
    # A reshaped Single's intra outline is its one qualifying cell's whole-cell outline (owner, 2026-12-07).
    cores=object_calls.single_cell_cores(tag);dx,dy=native_calibration(tag)
    assert list(cores.index)==reshaped and g.loc[reshaped,'new_class'].eq('EndocrineSingle').all()
    former_core=source_geometry.loc[reshaped,'core_wkb'].copy()
    g.loc[reshaped,'core_wkb']=cores.core_wkb.reindex(reshaped).to_numpy()
    g.loc[reshaped,'core_area_um2']=(cores.area_px.reindex(reshaped)*dx*dy).to_numpy()
    for c in changes.itertuples():
        if pd.isna(c.previous_intra_plus_peri_sha256):assert pd.isna(g.at[c.object_uuid,'core_plus_peri_wkb'])
        else:assert hashlib.sha256(g.at[c.object_uuid,'core_plus_peri_wkb']).hexdigest()==c.previous_intra_plus_peri_sha256
        g.at[c.object_uuid,'core_plus_peri_wkb']=c.intra_plus_peri_wkb
    # An object that is no longer an Islet or Cluster loses its peri layer.
    lost=g.index[g.new_class.eq('EndocrineSingle')&g.core_plus_peri_wkb.notna()]
    assert set(lost)<=set(reclassed)
    g.loc[lost,'core_plus_peri_wkb']=None
    assert g.core_plus_peri_wkb.notna().eq(g.new_class.ne('EndocrineSingle')).all()
    if not object_calls.served():
        object_calls.validate_physical_bands(g)
    maybe_save(g,NEW/'geometry'/f,OLD/'geometry'/f,edited)
    m=image_edges.refresh(read(OLD/'memberships'/f),tag,'cell_uuid')
    if edited:
        m=apply_members(m,pairs)
        # Every membership takes its object's final completeness: the image edge decides it, not the classifier
        # component the object came from (owner, 2026-12-08). The spatial delta kept the baseline value.
        final=object_calls.completeness(tag)
        assert set(final.index)==set(g.index) and m.endocrine_object_uuid.isin(final.index).all()
        kept=~m.endocrine_object_uuid.isin(edge)
        assert m.loc[kept,'core_complete'].eq(m.loc[kept,'endocrine_object_uuid'].map(final)).all()
        m['core_complete']=m.endocrine_object_uuid.map(final).astype(m.core_complete.dtype)
    assert m.endocrine_object_uuid.isin(g.index).all()
    maybe_save(m,NEW/'memberships'/f,OLD/'memberships'/f,edited,False)
    with LIMIT:
        for src,dest in [(BASE/'typing/inventory',TYP/'inventory'),(OLD/'inventory',NEW/'inventory')]:
            if src==BASE/'typing/inventory':assert sha(src/f)==TBASE['inventory_sha256'][tag]
            if len(parents) or corrected:
                table=read(src/f)
                if len(parents):table=update_parent(table,parents)
                save(image_edges.refresh(table,tag),dest/f)
            else:link(src/f,dest/f)
    active=read(NEW/'inventory'/f,['assigned_core_uuid'])
    observed=m.loc[m.region.eq('core')].set_index('cell_uuid',verify_integrity=True).endocrine_object_uuid.sort_index()
    pd.testing.assert_series_equal(observed.astype('string'),active.assigned_core_uuid.dropna().sort_index().astype('string'),check_names=False)
    for folder,ext in [('figure_calls','.parquet'),('native_updates','.tsv.gz')]:
        source=BASE/'typing'/folder/(tag+ext)
        assert sha(source)==TBASE['donors'][tag][folder+'_sha256']
        if folder=='figure_calls' and corrected:save(image_edges.refresh(read(source),tag),TYP/folder/source.name)
        else:link(source,TYP/folder/source.name)
    # The final context is a cell-keyed physical inventory, independent of the typed assay columns.
    ctx=read(NEW/'inventory'/f,PARENT);save(ctx,TYP/'cell_context'/f)
    structure=STRUCT[tag]
    assert sha(OLD/'structure_coverage'/f)==structure['coverage_sha256']
    cov=read(OLD/'structure_coverage'/f)
    blocks=list(dict.fromkeys(zip(cov.region,cov.structure_mask)))
    cov=cov.loc[~cov.object_id.isin(dead)].copy()
    old_geometry=source_geometry[['core_plus_peri_wkb']]
    gained=[c.object_uuid for c in changes.itertuples() if pd.isna(c.previous_intra_plus_peri_sha256)]
    if edited:
        # Final names and classes; the peri rows of a lost layer go, and a gained layer gets rows to measure below.
        named=cov.object_id.isin(reclassed)
        cov.loc[named,'object_name']=cov.loc[named,'object_id'].map(g.new_name).to_numpy()
        cov.loc[named,'object_class']=cov.loc[named,'object_id'].map(g.new_class).to_numpy()
        cov=cov.loc[~(cov.object_id.isin(lost)&cov.region.ne('core'))]
        template=cov.iloc[:0]
        rows=[dict(image=cov.image.iloc[0],object_id=uid,object_name=g.at[uid,'new_name'],object_class=g.at[uid,'new_class'],region=region,structure_mask=layer,
                   region_area_um2=np.nan,structure_area_um2=np.nan,structure_area_pct=np.nan) for uid in gained for region in ['peri','core_plus_peri'] for layer in LAYERS]
        if rows:cov=pd.concat([cov,pd.DataFrame(rows,columns=template.columns).astype(template.dtypes.to_dict())],ignore_index=True)
        order=pd.Series(range(len(g)),index=g.index)
        rank={b:i for i,b in enumerate(blocks)}
        assert set(zip(cov.region,cov.structure_mask))<=set(rank)
        cov=cov.assign(_block=[rank[b] for b in zip(cov.region,cov.structure_mask)],_object=cov.object_id.map(order).to_numpy()).sort_values(['_block','_object'],kind='stable').drop(columns=['_block','_object']).reset_index(drop=True)
    source_masks=DEP/'endocrine-retirements/final-rims/scientific/native_masks'/tag
    mask_record={x['layer']:x['corrected_sha256'] for x in structure['masks']}
    for layer in LAYERS:
        path=source_masks/(layer+'.tif')
        with LIMIT:assert sha(path)==mask_record[layer]
        if not len(changes) and not len(reshaped) and not len(ring_changed):continue
        with LIMIT,open_mask(path) as src:
            for uid in set(ring_changed).intersection(g.index).difference(reshaped).difference(changes.object_uuid):
                roi=shapely.from_wkb(g.at[uid,'core_wkb'])
                old_roi=shapely.from_wkb(source_geometry.at[uid,'core_wkb'])
                key=cov.object_id.eq(uid)&cov.region.eq('core')&cov.structure_mask.eq(layer)
                assert key.sum()==1
                np.testing.assert_allclose([old_roi.area*dx*dy,crop_area(src,old_roi)*dx*dy],
                                           cov.loc[key,['region_area_um2','structure_area_um2']].iloc[0].values.astype(float),
                                           rtol=1e-8,atol=2e-6)
                raw=crop_area(src,roi)*dx*dy;area=roi.area*dx*dy
                cov.loc[key,['region_area_um2','structure_area_um2','structure_area_pct']]=[area,raw,100*raw/area]
            for uid in reshaped:
                # The intra rows of a reshaped Single are measured on its cell outline; the former values are checked first.
                old_roi,roi=shapely.from_wkb(former_core[uid]),shapely.from_wkb(g.at[uid,'core_wkb'])
                key=cov.object_id.eq(uid)&cov.region.eq('core')&cov.structure_mask.eq(layer)
                assert key.sum()==1
                np.testing.assert_allclose([old_roi.area*dx*dy,crop_area(src,old_roi)*dx*dy],cov.loc[key,['region_area_um2','structure_area_um2']].iloc[0].values.astype(float),rtol=1e-8,atol=2e-6)
                raw=crop_area(src,roi)*dx*dy;area=roi.area*dx*dy
                cov.loc[key,['region_area_um2','structure_area_um2','structure_area_pct']]=[area,raw,100*raw/area]
            for c in changes.itertuples():
                core=shapely.from_wkb(g.at[c.object_uuid,'core_wkb'])
                new=c.object_uuid in gained
                old_core=shapely.from_wkb(source_geometry.at[c.object_uuid,'core_wkb'])
                prior=None if new else shapely.from_wkb(old_geometry.at[c.object_uuid,'core_plus_peri_wkb'])
                final=shapely.from_wkb(c.intra_plus_peri_wkb)
                pitch=c.pixel_width_um*c.pixel_height_um
                for region,old_roi,roi in [
                    ('core',old_core,core),
                    ('peri',None if new else prior.difference(old_core),shapely.from_wkb(c.peri_wkb)),
                    ('core_plus_peri',None if new else prior,final.union(core))
                ]:
                    key=cov.object_id.eq(c.object_uuid)&cov.region.eq(region)&cov.structure_mask.eq(layer)
                    assert key.sum()==1
                    if old_roi is not None:
                        oldv=crop_area(src,old_roi)*pitch
                        np.testing.assert_allclose([old_roi.area*pitch,oldv],cov.loc[key,['region_area_um2','structure_area_um2']].iloc[0].values.astype(float),rtol=1e-8,atol=2e-6)
                    else:assert cov.loc[key,'region_area_um2'].isna().all()
                    raw=crop_area(src,roi)*pitch;area=roi.area*pitch
                    cov.loc[key,['region_area_um2','structure_area_um2','structure_area_pct']]=[area,raw,100*raw/area if area>0 else np.nan]
    maybe_save(cov,NEW/'structure_coverage'/f,OLD/'structure_coverage'/f,edited,False)
    assert set(cov.object_id)==set(g.index) and cov.region_area_um2.notna().all()
    assert len(cov)==5*(len(g)+2*int(g.new_class.ne('EndocrineSingle').sum()))
    assert sha(OLD/'structure_context'/f)==structure['cell_context_sha256']
    link(OLD/'structure_context'/f,NEW/'structure_context'/f)
    row=dict(donor=tag,retired=retired,cells=len(active),objects=len(g),memberships=len(m),reconstructed_peri=len(changes),structure_masks_sha256=mask_record,coverage_sha256=sha(NEW/'structure_coverage'/f),geometry_sha256=sha(NEW/'geometry'/f),inventory_sha256=sha(TYP/'inventory'/f),final_context_sha256=sha(TYP/'cell_context'/f))
    if not object_calls.served():row.update(unclassed=no_endocrine,class_changes=reclassed,singles_given_their_cell_outline=reshaped,core_completeness_changes=edge)
    if corrected:
        before=read(BASE/'typing/inventory'/f,list(image_edges.FLAGS))
        row.update(figure_calls_sha256=sha(TYP/'figure_calls'/f),image_edge=dict(record_sha256=image_edges.record_sha256(),
                   cells_newly_ineligible=len(image_edges.newly_ineligible(before,read(TYP/'inventory'/f,list(image_edges.FLAGS)))),
                   bands_rebuilt=sorted(set(changes.object_uuid)&set(jd(DELTA/'verification.json')['image_edge']['bands_rebuilt_within_the_corrected_tissue'].get(tag,[])))))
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
