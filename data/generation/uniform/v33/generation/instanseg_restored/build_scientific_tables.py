"""Apply restored native whole-cell parents to the final v33 typing and region inventories.

Historical regions keep their exact memberships and geometries unless a new non-Single
core affects the 20-µm band or changes which cells are excluded from that band.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import shapely
from shapely.geometry import shape

import roots
DEST=roots.OUTPUT/'v33_instanseg_restored_20261203'
SCI=DEST/'scientific'
ARCHIVE=roots.DATA_CHECKOUT
REPO=roots.WORK_CHECKOUT
V33=REPO/'output/full_dataset_v33_consolidation_20261202'
ANATOMY=V33/'owner-anatomy-review'
TYPING=V33/'restored-typing/typing-audit'
sys.path.insert(0,str(roots.CODE/'work_checkout_v33'))
from anatomy_memberships import load_bands
ENDO=['Alpha cell','Beta cell','Delta cell','CHGA+ hormone-negative']
IMMUNE=['CD4 Tcell','CD8a Tcell','B cell','Macrophage_LGALS3+','Macrophage_LGALS3-']
NATIVE_FIELDS=['display_parent','native_parent_kind','display_region','display_name']
SINGLE='EndocrineSingle'

def digest(p):
    with p.open('rb') as fh:return hashlib.file_digest(fh,'sha256').hexdigest()

def read_geometry(tag,old,add):
    previous=pd.read_csv(V33/'reviewed-cores/outlines'/f'{tag}.tsv.gz',sep='\t').set_index('object_id')
    updates=pd.read_csv(ANATOMY/'endocrine'/tag/'native_cores.tsv.gz',sep='\t').set_index('object_id')
    hexes=updates.wkb.reindex(old.index).fillna(previous.wkb.reindex(old.index))
    assert hexes.notna().all()
    cores=pd.Series(shapely.from_wkb(hexes.to_numpy()),index=old.index)
    new=pd.Series(shapely.from_wkb(add.wkb.to_numpy()),index=add.index)
    cores=pd.concat([cores,new]); assert cores.index.is_unique and shapely.is_valid(cores.to_numpy()).all()
    old_bands=load_bands(REPO/'data/development/uniform-20donor-v29-frozen/gson'/f"{tag.split('_')[1]}.geojson.gz")
    update=pd.read_csv(ANATOMY/'endocrine'/tag/'updated_bands.tsv.gz',sep='\t').set_index('object_id')
    bands={}
    for uid,row in old[old.new_class.ne(SINGLE)].iterrows():
        bands[uid]=shapely.from_wkb(update.at[uid,'wkb']) if uid in update.index else old_bands[row.old_name]
    return cores,bands

def add_features(tag,old,add,cores,edge,cal,field,inset):
    ancestor=pd.read_parquet(SCI/'lineage/restored_classifier_components.parquet').query('image == @tag').set_index('object_id')
    assert set(ancestor.index)==set(add.index)
    dx,dy=cal['x_um_per_pixel'],cal['y_um_per_pixel']
    data=[]
    for uid,q in add.iterrows():
        g=cores[uid];cells=q.assigned_cell_uuids.split(';');a=ancestor.loc[uid]
        complete_flags={'corrected_edge_member_cell':bool(edge.loc[cells,'outside_visible_inset'].any()),
                        'corrected_outline_crosses_inset':not inset.covers(g),
                        'corrected_preclip_edge_component':bool(a.corrected_preclip_edge_component),
                        'preclip_ancestry_unresolved':bool(a.preclip_ancestry_unresolved)}
        d={'image':tag,'donor':tag,'old_class':'Islet','new_class':q.object_class,'new_name':q.object_name,
           'core_area_um2':g.area*dx*dy,'prior_audit_match':False,
           'prior_match_method':'Original Script 1 UUID recovered by nucleus-independent native whole-cell fit',
           'corrected_core_complete':not any(complete_flags.values()),**complete_flags}
        assert np.isclose(d['core_area_um2'],q.area_um2,rtol=2e-6,atol=1e-6),(tag,q.object_name,d['core_area_um2'],q.area_um2)
        for radius in (20,100,250):
            # The latest v33 anatomy reconciliation buffers geometry in calibrated native pixels.
            buf=g.buffer(radius/dx,quad_segs=16)
            wanted=buf.area*dx*dy;observed=buf.intersection(field).area*dx*dy
            d[f'neighborhood_requested_area_{radius}_um2']=wanted
            d[f'neighborhood_observed_area_{radius}_um2']=observed
            d[f'neighborhood_complete_{radius}']=(wanted-observed)<=max(1e-7,wanted*1e-12)
        d['object_id']=uid;data.append(d)
    if not data:return old.copy()
    extra=pd.DataFrame(data).set_index('object_id').reindex(columns=old.columns)
    return pd.concat([old,extra])

def reconcile_bands(tag,objects,add,cores,bands,dx,tissue):
    owners=objects.index[objects.new_class.ne(SINGLE)]
    array=cores.loc[owners].to_numpy();tree=shapely.STRtree(array)
    impacts=set()
    for uid in add.index[add.object_class.ne(SINGLE)]:
        impacts.update(owners[tree.query(cores[uid],predicate='dwithin',distance=20/dx)])
    actual={};updates=[]
    for uid in sorted(impacts):
        outer=cores[uid].buffer(20/dx)
        cut=shapely.union_all(array[tree.query(outer,predicate='intersects')])
        band=outer.difference(cut).intersection(tissue)
        saved=shapely.union_all([cores[uid],band]);actual[uid]=band;bands[uid]=saved
        name=objects.at[uid,'new_name']
        updates.append({'object_id':uid,'old_name':'' if uid in add.index else name,'name':name,'wkb':saved.wkb_hex,'is_new':uid in add.index})
    assert set(bands)==set(owners)
    return actual,pd.DataFrame(updates,columns=['object_id','old_name','name','wkb','is_new'])

def memberships(tag,old,cell,objects,coords,cores,add,actual):
    ids=cell.index
    index_lookup=pd.Series(np.arange(len(ids)),index=ids)
    parent=cell.assigned_core_uuid.copy()
    for uid,row in add.iterrows():
        members=row.assigned_cell_uuids.split(';');assert len(members)==row.whole_cells==len(set(members))
        assert parent.loc[members].isna().all(),(tag,uid,parent.loc[members])
        parent.loc[members]=uid
    new_core=parent[parent.notna() & cell.assigned_core_uuid.isna()]
    cell['assigned_core_uuid']=parent
    non_single=objects.index[objects.new_class.ne(SINGLE)]
    # Singles can still be peri members of neighboring larger objects.
    forbidden=new_core.index[new_core.isin(non_single)]
    old_peri=old.region.eq('peri')
    drop=old_peri & (old.endocrine_object_uuid.isin(actual) | old.cell_uuid.isin(forbidden))
    remaining=old.loc[~drop].copy()
    impacted_cells=set(new_core.index)|set(old.loc[drop,'cell_uuid'])
    pieces=[new_core.rename('endocrine_object_uuid').rename_axis('cell_uuid').reset_index().assign(region='core')]
    points=shapely.points(coords.loc[ids,['x_um','y_um']].to_numpy()/0.3774)
    if actual:
        bandids=np.array(list(actual))
        o,c=shapely.STRtree(points).query(list(actual.values()),predicate='covers')
        keep=~parent.isin(non_single).to_numpy()[c];o,c=o[keep],c[keep]
        pieces.append(pd.DataFrame({'cell_uuid':ids.to_numpy()[c],'endocrine_object_uuid':bandids[o],'region':'peri'}))
        impacted_cells.update(ids[c])
    fresh=pd.concat(pieces,ignore_index=True)
    fresh['donor']=tag
    fresh['core_complete']=fresh.endocrine_object_uuid.map(objects.corrected_core_complete)
    for col in ['edge_adjusted_physical_eligible','edge_adjusted_nucleus_eligible']:
        fresh[col]=fresh.cell_uuid.map(cell[col])
    member=pd.concat([remaining,fresh.reindex(columns=old.columns)],ignore_index=True)
    assert not member.duplicated(['cell_uuid','endocrine_object_uuid']).any()
    assert member.endocrine_object_uuid.isin(objects.index).all() and member.cell_uuid.isin(ids).all()
    for col in ('core_complete','edge_adjusted_physical_eligible','edge_adjusted_nucleus_eligible'):
        assert member[col].notna().all();member[col]=member[col].astype(bool)
    # Preserve prior exclusive display ownership when no membership changed. For
    # changed cells replay the exact v33 distance / UUID tie-break.
    changed=pd.Index(sorted(impacted_cells));prior=cell.loc[changed,NATIVE_FIELDS].copy()
    peri=member.loc[member.region.eq('peri')&member.cell_uuid.isin(changed),['cell_uuid','endocrine_object_uuid']].copy()
    peri['distance']=shapely.distance(points[index_lookup.loc[peri.cell_uuid].to_numpy()],cores.loc[peri.endocrine_object_uuid].to_numpy())
    first=peri.sort_values(['distance','endocrine_object_uuid']).drop_duplicates('cell_uuid').set_index('cell_uuid')
    nearest=first.endocrine_object_uuid.reindex(changed)
    cp=parent.loc[changed];display=cp.fillna(nearest)
    cell.loc[changed,'display_parent']=display
    cell.loc[changed,'native_parent_kind']=np.select([cp.notna(),nearest.notna()],['core','peri'],default='tissue')
    single=cp.isin(objects.index[objects.new_class.eq(SINGLE)])
    spatial_core=cp.mask(single);cell.loc[changed,'display_region']=np.select([spatial_core.notna(),nearest.notna()],['core','peri'],default='tissue')
    cell.loc[changed,'display_name']=spatial_core.fillna(nearest).map(objects.new_name)
    now=cell.loc[changed,NATIVE_FIELDS];different=prior.fillna('').ne(now.fillna('')).any(axis=1)
    delta=now.loc[different].copy();delta.index.name='object_id'
    return member,delta

def type_counts(objects,member,cell):
    # Match typing-audit/inventory.py, including the unchanged four-/five-type definitions and Single peri nulls.
    phy=member.loc[member.edge_adjusted_physical_eligible].join(cell[['phenotype','Ki67_pos']],on='cell_uuid',validate='many_to_one')
    objects['reviewed_core_cells_all']=member[member.region.eq('core')].endocrine_object_uuid.value_counts().reindex(objects.index,fill_value=0)
    for reg in ['core','peri']:
        physical=phy[phy.region.eq(reg)]
        labels=[c.removeprefix(reg+'_count__') for c in objects if c.startswith(reg+'_count__')]
        tab=pd.crosstab(physical.endocrine_object_uuid,physical.phenotype).reindex(index=objects.index,columns=labels,fill_value=0)
        assert tab.to_numpy().sum()==len(physical)
        den=tab.sum(axis=1)
        objects['physical_'+reg]=den
        pre=member[member.region.eq(reg) & member.cell_uuid.map(cell.qc_typing_eligible)]
        objects['pre_edge_physical_'+reg]=pre.endocrine_object_uuid.value_counts().reindex(objects.index,fill_value=0)
        for label in labels:objects[reg+'_count__'+label]=tab[label]
        objects[reg+'_known_immune']=tab[IMMUNE].sum(axis=1)
        objects[reg+'_known_endocrine']=tab[ENDO].sum(axis=1)
        objects[reg+'_immune_prevalence']=objects[reg+'_known_immune'].div(den.replace(0,np.nan))
        nuc=physical[physical.edge_adjusted_nucleus_eligible].groupby('endocrine_object_uuid').Ki67_pos
        objects[reg+'_callable_ki67']=nuc.count().reindex(objects.index,fill_value=0)
        objects[reg+'_positive_ki67']=nuc.sum().reindex(objects.index,fill_value=0)
        objects[reg+'_fraction_ki67']=objects[reg+'_positive_ki67'].div(objects[reg+'_callable_ki67'].replace(0,np.nan))
    peri=[c for c in objects if c.startswith('peri_') or c in ['physical_peri','pre_edge_physical_peri']]
    objects.loc[objects.new_class.eq(SINGLE),peri]=np.nan
    objects['currently_named_endocrine_core']=objects.core_known_endocrine
    objects['unresolved_core_cells']=objects['core_count__Unresolved identity']
    pairs=objects.new_class.ne(SINGLE)&objects.corrected_core_complete.astype(bool)&objects.physical_peri.gt(0)
    objects['eligible_pair_current']=pairs&objects.core_known_endocrine.gt(0)
    objects['eligible_pair_possible_after_review']=pairs&(objects.core_known_endocrine+objects.unresolved_core_cells).gt(0)
    objects['eligible_pair_complete_peri20']=objects.eligible_pair_current&objects.neighborhood_complete_20.astype(bool)
    return objects

def one(tag):
    name=f'{tag}.parquet'
    added=pd.read_parquet(DEST/'restored_cores.parquet');add=added[added.image.eq(tag)].set_index('object_id')
    old=pd.read_parquet(TYPING/'objects'/name)
    cell=pd.read_parquet(TYPING/'inventory'/name)
    prior=pd.read_parquet(ANATOMY/'memberships'/name)
    coords=pd.read_parquet(V33/'eligibility-and-margins/approved-input-join'/name,columns=['x_um','y_um'])
    edge=pd.read_parquet(V33/'image-edge/cells'/name,columns=['outside_visible_inset'])
    cal=json.loads((V33/'image-edge/fields'/f'{tag}.json').read_text())
    field,inset=[shape(f['geometry']) for f in json.loads((V33/'image-edge/fields'/f'{tag}.geojson').read_text())['features']]
    tissue=shape(next(f['geometry'] for f in json.loads((V33/'image-edge/qupath-layers'/f'{tag}.geojson').read_text())['features'] if f['properties']['name']=='Tissue'))
    cores,bands=read_geometry(tag,old,add)
    obj=add_features(tag,old,add,cores,edge,cal,field,inset)
    actual,bandupdates=reconcile_bands(tag,obj,add,cores,bands,cal['x_um_per_pixel'],tissue)
    member,update=memberships(tag,prior,cell,obj,coords,cores,add,actual)
    prevlinks=set(map(tuple,prior[['cell_uuid','endocrine_object_uuid','region']].itertuples(index=False,name=None)))
    links=set(map(tuple,member[['cell_uuid','endocrine_object_uuid','region']].itertuples(index=False,name=None)))
    changed={k[1] for k in prevlinks.symmetric_difference(links)}
    type_counts(obj,member,cell)
    # Preserve all existing values exactly, including historical nulls versus zero.
    fixed=old.index[~old.index.isin(changed)]
    pd.testing.assert_frame_equal(obj.loc[fixed],old.loc[fixed],check_dtype=False,check_exact=True)
    for c in old.columns:
        if pd.api.types.is_integer_dtype(old[c].dtype) and not obj[c].isna().any():obj[c]=obj[c].astype(old[c].dtype)
        elif pd.api.types.is_bool_dtype(old[c].dtype):obj[c]=obj[c].astype('boolean' if obj[c].isna().any() else bool)
    assert set(add.index).isdisjoint(old.index) and obj.index.is_unique and obj.new_name.is_unique
    assert np.array_equal(obj.loc[add.index,'reviewed_core_cells_all'],add.whole_cells)
    assert len(links)==len(member)
    obj.to_parquet(SCI/'objects'/name,compression='zstd');member.to_parquet(SCI/'memberships'/name,index=False,compression='zstd')
    cell.to_parquet(SCI/'inventory'/name,compression='zstd')
    geometry=obj[['image','new_name','new_class','core_area_um2']].copy()
    geometry['core_wkb']=shapely.to_wkb(cores.loc[obj.index].to_numpy())
    geometry['core_plus_peri_wkb']=pd.Series({k:g.wkb for k,g in bands.items()})
    geometry.to_parquet(SCI/'geometry'/name,compression='zstd')
    bandupdates.to_csv(DEST/'native_bands'/f'{tag}.tsv.gz',sep='\t',index=False)
    update.to_csv(DEST/'native_cells'/f'{tag}.tsv.gz',sep='\t',index_label='object_id',na_rep='')
    obj.loc[add.index,['corrected_core_complete']].to_csv(DEST/'native_core_status'/f'{tag}.tsv.gz',sep='\t',index_label='object_id')
    ec=cell[cell.edge_adjusted_physical_eligible]
    totals={'donor':tag,'detected':len(cell),'physical_cells':len(ec),'nuclear_cells':int(cell.edge_adjusted_nucleus_eligible.sum()),
            'objects':len(obj),'eligible_pairs':int(obj.eligible_pair_current.sum()),**{k:int(v) for k,v in ec.phenotype.value_counts().items()}}
    audit={'donor':tag,'restored_objects':len(add),'restored_core_cells':int(add.whole_cells.sum()),'original_objects':len(old),
           'original_objects_with_unchanged_membership_and_features':len(fixed),'changed_existing_memberships_objects':sorted(changed&set(old.index)),
           'updated_or_new_bands':len(bandupdates),'native_parent_or_display_deltas':len(update),'membership_rows':len(member),
           'cells_with_multiple_peri_objects':int(member.loc[member.region.eq('peri')].cell_uuid.value_counts().gt(1).sum()),'census':totals}
    (SCI/'donor_receipts'/f'{tag}.json').write_text(json.dumps(audit,indent=2)+'\n')
    print(tag,len(old),len(add),len(bandupdates),len(update),len(fixed),flush=True)

def finish(donors):
    receipts=[json.loads((SCI/'donor_receipts'/f'{t}.json').read_text()) for t in donors]
    objects=pd.concat([pd.read_parquet(SCI/'objects'/f'{t}.parquet').reset_index() for t in donors],ignore_index=True)
    assert len(objects)==10152 and not objects.duplicated(['image','object_id']).any()
    ref=pd.read_parquet(TYPING/'features/core_peri_by_object.parquet')
    assert set(ref.columns)==set(objects.columns)
    objects[ref.columns].to_parquet(SCI/'features/core_peri_by_object.parquet',index=False,compression='zstd')
    d=pd.DataFrame([r['census'] for r in receipts]).fillna(0)
    old=pd.read_csv(TYPING/'features/donor_counts.csv')
    pd.testing.assert_frame_equal(d.set_index('donor')[old.columns.difference(['donor','objects','eligible_pairs'])].sort_index(),
                                  old.set_index('donor')[old.columns.difference(['donor','objects','eligible_pairs'])].sort_index(),check_dtype=False)
    d[old.columns].to_csv(SCI/'features/donor_counts.csv',index=False)
    new=pd.read_parquet(DEST/'restored_cores.parquet')
    n=objects[objects.object_id.isin(new.object_id)]
    keyed=n.set_index(['image','object_id']).loc[pd.MultiIndex.from_frame(new[['image','object_id']])]
    assert np.array_equal(keyed.new_name,new.object_name) and np.array_equal(keyed.new_class,new.object_class)
    assert np.array_equal(keyed.reviewed_core_cells_all,new.whole_cells)
    totals={'objects':len(objects),'old_objects':len(ref),'restored_objects':len(n),'restored_whole_cells':int(n.reviewed_core_cells_all.sum()),
            'restored_physical_cells':int(n.physical_core.sum()),'restored_callable_nuclear_ki67':int(n.core_callable_ki67.sum()),
            'restored_named_endocrine':int(n.core_known_endocrine.sum()),'objects_with_unchanged_memberships_and_features':sum(r['original_objects_with_unchanged_membership_and_features'] for r in receipts),
            **{k:int(d[k].sum()) for k in ['detected','physical_cells','nuclear_cells','eligible_pairs']}}
    core_checks=[]
    for tag,group in ref.groupby('image'):
        ids=group.object_id
        prior_geoms=pd.read_csv(V33/'reviewed-cores/outlines'/f'{tag}.tsv.gz',sep='\t').set_index('object_id')
        approved=pd.read_csv(ANATOMY/'endocrine'/tag/'native_cores.tsv.gz',sep='\t').set_index('object_id')
        expected=approved.wkb.reindex(ids).fillna(prior_geoms.wkb.reindex(ids))
        saved=pd.read_parquet(SCI/'geometry'/f'{tag}.parquet',columns=['core_wkb']).loc[ids,'core_wkb']
        comparison=shapely.equals_exact(shapely.from_wkb(expected.to_numpy()),shapely.from_wkb(saved.to_numpy()),tolerance=0)
        assert comparison.all(),tag
        core_checks.append({'image':tag,'original_objects':int(comparison.sum()),'ordered_native_coordinates_identical':True})
    core_verification={'existing_cores_exact_at_zero_native_pixel_tolerance':len(ref),
        'predicate':'shapely.equals_exact without normalization, comparing full ordered coordinates to current native WKB override or reviewed-cores outline','donors':core_checks}
    (SCI/'geometry/existing_core_coordinate_verification.json').write_text(json.dumps(core_verification,indent=2)+'\n')
    source=[DEST/'restored_cores.parquet',TYPING/'features/core_peri_by_object.parquet',TYPING/'features/donor_counts.csv',
            REPO/'data/generation/uniform/v33/anatomy_memberships.py',TYPING/'inventory.py',V33/'image-edge/apply_edges.py',
            SCI/'lineage/restored_classifier_components.parquet',Path(__file__),Path(__file__).with_name('restoration_classifier_ancestry.py')]
    outputs=list((SCI/'features').glob('*'))+[p for directory in ['geometry','inventory','objects','memberships','donor_receipts'] for p in (SCI/directory).glob('*')]
    receipt={'totals':totals,'sources':{str(p):digest(p) for p in source},'outputs':{str(p.relative_to(DEST)):digest(p) for p in outputs},
             'method':['Final v33 adjudicated cell phenotype, physical/nuclear QC, and Ki67 are unchanged. Whole-cell owner UUIDs and neighboring peri memberships are updated for recovered native objects.',
              'As in the current anatomy pipeline, Singles have no measured peri and may themselves be spatial peri members of other objects. Non-Single cores exclude their cells from all peri memberships. Peri membership may overlap across different objects.',
              'Canonical 20 µm bands are clipped to Tissue and neighboring non-Single cores. Only bands within 20 µm of a restored non-Single and their actual memberships are rebuilt. Prior bands and memberships are retained otherwise. Each changed cell native/display parent is reconciled by nearest core geometry and lexical UUID tie-break.',
              'New core completeness uses archived Script 1 component ancestry, the v33 visible acquisition inset, and edge flags for every native member. Previous historical audit and name fields are missing where a restored object had no post-fit ancestor in that audit.',
              'Phenotype summaries, edge-adjusted physical and nuclear counts, and current named-endocrine pair eligibility follow the current v33 definitions. Every existing object with unchanged memberships was compared column by column to its pre-restoration feature row.']}
    (SCI/'scientific_receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');print(totals,flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--donor');parser.add_argument('--workers',type=int,default=3);parser.add_argument('--finish-only',action='store_true');opts=parser.parse_args()
    tags=sorted(p.stem for p in (TYPING/'inventory').glob('*.parquet'))
    if opts.donor:one(opts.donor)
    else:
        if not opts.finish_only:
            with ProcessPoolExecutor(opts.workers) as pool:list(pool.map(one,tags))
        finish(tags)
