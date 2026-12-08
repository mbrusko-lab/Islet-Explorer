"""Rebuild active scientific rows from frozen object and cell exclusion manifests.

Usage: python build_halo_science.py --decisions DECISIONS --stage NEW_DIRECTORY [--workers 6]
This produces a new candidate staging tree. Source data are read-only.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import gzip
import hashlib
import json
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import shapely
from shapely.geometry import shape

import roots
HERE = roots.OUTPUT / 'v33_halo_review_20261203/scripts'
BASE = HERE.parents[1] / 'v33_instanseg_restored_20261203'
PRIOR = BASE / 'scientific'
V33 = (roots.WORK_CHECKOUT / 'output/full_dataset_v33_consolidation_20261202')
sys.path.insert(0, str(roots.CODE / 'instanseg_restored'))
from build_scientific_tables import type_counts
SINGLE = 'EndocrineSingle'
DISPLAY = ['display_parent', 'native_parent_kind', 'display_region', 'display_name']
CLASSES = ['Islet', 'EndocrineCluster', SINGLE]


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def decisions(path, donor):
    cells = pd.read_csv(path / 'excluded_cells.csv', dtype=str)
    objects = pd.read_csv(path / 'excluded_objects.csv', dtype=str)
    for table, key in [(cells, 'cell_uuid'), (objects, 'object_uuid')]:
        if table[['donor', key]].isna().any().any() or table.duplicated(['donor', key]).any():
            raise ValueError(f'Invalid {key} exclusion manifest')
    return set(cells.loc[cells.donor.eq(donor), 'cell_uuid']), set(objects.loc[objects.donor.eq(donor), 'object_uuid'])


def replacement_geometry(path, tag):
    path = path / 'retained_core_geometry.parquet'
    if not path.is_file():
        return pd.DataFrame(columns=['object_uuid','wkb']).set_index('object_uuid')
    df = pd.read_parquet(path).query('donor == @tag')
    if df.object_uuid.duplicated().any():
        raise ValueError('Retained core geometry has duplicate IDs')
    return df.set_index('object_uuid')


def new_bands(objects, cores, former, updated, lost_non_single, geom, pitch, tissue, formerly_large, extra=()):
    """Rebuild the peri bands of the Islets and Clusters near a changed or removed core, and of those in extra (bands
    the analysis Tissue no longer holds whole): 20 µm around the core, outside every core, within the Tissue."""
    owners = objects.index[objects.new_class.ne(SINGLE)]
    shape_list = cores.loc[owners].to_numpy()
    tree = shapely.STRtree(shape_list)
    affected = set(updated).intersection(owners) | set(extra).intersection(owners)
    for uid in set(updated) | lost_non_single:
        check = [former[uid], updated[uid]] if uid in updated else [former[uid]]
        for g in check:
            affected.update(owners[tree.query(g, predicate='dwithin', distance=20 / pitch)])
    true_bands, native = {}, []
    for uid in sorted(affected):
        outer = cores[uid].buffer(20 / pitch)
        local = tree.query(outer, predicate='intersects')
        band = outer.difference(shapely.union_all(shape_list[local])).intersection(tissue)
        combined = cores[uid].union(band)
        true_bands[uid] = band
        geom.at[uid, 'core_plus_peri_wkb'] = combined.wkb
        native.append({'object_id': uid, 'name': objects.at[uid, 'new_name'], 'wkb': combined.wkb_hex,
                       'action':'replace' if uid in formerly_large else 'add'})
    for uid in set(updated).intersection(formerly_large).difference(owners):
        geom.at[uid,'core_plus_peri_wkb']=None
        native.append({'object_id':uid,'name':objects.at[uid,'new_name'],'wkb':'','action':'remove'})
    return true_bands, pd.DataFrame(native, columns=['object_id', 'name', 'wkb','action'])


def current_members(donor, prior, cells, objs, geoms, geom, bands, coords, gone_obj, gone_cell, detached, reviewed_cores):
    current = cells.assigned_core_uuid.copy()
    ids = cells.index
    owners = objs.index[objs.new_class.ne(SINGLE)]
    changed = set(detached) | set(ids[current.isin(reviewed_cores) | cells.display_parent.isin(reviewed_cores)])
    # Explicitly changed class (Single versus band-owning object) changes core precedence.
    changed_class_cells=ids[current.isin(reviewed_cores)]
    non_single_core_cells=set(ids[current.isin(owners)])
    drop = prior.endocrine_object_uuid.isin(gone_obj) | prior.cell_uuid.isin(gone_cell)
    drop |= prior.region.eq('peri') & (~prior.endocrine_object_uuid.isin(owners) | prior.endocrine_object_uuid.isin(bands) |
                                       prior.cell_uuid.isin(changed_class_cells))
    changed.update(set(prior.loc[drop, 'cell_uuid']).difference(gone_cell))
    members = prior.loc[~drop].copy()
    previous_core = prior.loc[prior.region.eq('core')].set_index('cell_uuid').endocrine_object_uuid
    if not previous_core.index.is_unique:
        raise ValueError(f'{donor}: a cell has multiple core memberships')
    expected_core = current.dropna().astype('string')
    previous_owner = previous_core.astype('string').to_dict()
    changed_core = [cell for cell, owner in expected_core.items() if previous_owner.get(cell) != owner]
    if len(changed_core):
        required = {'donor', 'cell_uuid', 'endocrine_object_uuid', 'region', 'core_complete',
                    'edge_adjusted_physical_eligible', 'edge_adjusted_nucleus_eligible'}
        if set(prior.columns) != required:
            raise ValueError(f'{donor}: unexpected core-membership schema for ring-fill reassociation')
        members = members.loc[~(members.region.eq('core') & members.cell_uuid.isin(changed_core))]
        rows = []
        for cell in changed_core:
            owner = current.at[cell]
            row = {column: pd.NA for column in prior.columns}
            row.update(donor=donor, cell_uuid=cell, endocrine_object_uuid=owner, region='core',
                       core_complete=objs.at[owner, 'corrected_core_complete'],
                       edge_adjusted_physical_eligible=cells.at[cell, 'edge_adjusted_physical_eligible'],
                       edge_adjusted_nucleus_eligible=cells.at[cell, 'edge_adjusted_nucleus_eligible'])
            rows.append(row)
        additions = pd.DataFrame(rows, columns=prior.columns)
        for column in prior.columns:
            additions[column] = additions[column].astype(prior[column].dtype)
        members = pd.concat([members, additions], ignore_index=True)
    points = shapely.points(coords.loc[ids, ['x_um', 'y_um']].to_numpy() / 0.3774)
    non_single_member = current.isin(owners).to_numpy()
    frames = [members]
    if bands:
        bandids = np.array(list(bands))
        o, c = shapely.STRtree(points).query(list(bands.values()), predicate='covers')
        keep = ~non_single_member[c]
        o, c = o[keep], c[keep]
        frames.append(pd.DataFrame({'donor': donor, 'cell_uuid': ids.to_numpy()[c],
                                    'endocrine_object_uuid': bandids[o], 'region': 'peri'}))
        changed.update(ids[c])
    # A true cell whose core was removed may now lie in any neighboring peri band.
    # Include original bands beyond the changed-core geometry's 20 µm search radius.
    intact = owners[~owners.isin(bands)]
    spatially_released=pd.Index(sorted(set(detached) | set(changed_class_cells).difference(non_single_core_cells)))
    if len(spatially_released) and len(intact):
        union = shapely.from_wkb(geom.loc[intact, 'core_plus_peri_wkb'].to_numpy())
        band_geoms = shapely.difference(union, geoms.loc[intact].to_numpy())
        detached_pts = points[ids.get_indexer(spatially_released)]
        i, j = shapely.STRtree(band_geoms).query(detached_pts, predicate='covered_by')
        frames.append(pd.DataFrame({'donor': donor, 'cell_uuid': spatially_released.to_numpy()[i],
                                    'endocrine_object_uuid': intact.to_numpy()[j], 'region': 'peri'}))
    m = pd.concat(frames, ignore_index=True)
    if m.duplicated(['cell_uuid', 'endocrine_object_uuid']).any():
        raise ValueError(f'{donor}: cell assigned twice within a surviving footprint')
    assert m.endocrine_object_uuid.isin(objs.index).all() and m.cell_uuid.isin(ids).all()
    m['core_complete'] = m.endocrine_object_uuid.map(objs.corrected_core_complete).astype(bool)
    for c in ['edge_adjusted_physical_eligible', 'edge_adjusted_nucleus_eligible']:
        m[c] = m.cell_uuid.map(cells[c]).astype(bool)
    changed = pd.Index(sorted(changed))
    before = cells.loc[changed, DISPLAY].copy()
    peri = m.loc[m.region.eq('peri') & m.cell_uuid.isin(changed), ['cell_uuid', 'endocrine_object_uuid']].copy()
    peri['distance'] = shapely.distance(points[ids.get_indexer(peri.cell_uuid)], geoms.loc[peri.endocrine_object_uuid].to_numpy())
    nearest = peri.sort_values(['distance', 'endocrine_object_uuid']).drop_duplicates('cell_uuid').set_index('cell_uuid').endocrine_object_uuid.reindex(changed)
    cp = current.loc[changed]
    native = cp.fillna(nearest)
    spatial = cp.mask(cp.isin(objs.index[objs.new_class.eq(SINGLE)]))
    cells.loc[changed, 'display_parent'] = native
    cells.loc[changed, 'native_parent_kind'] = np.select([cp.notna(), nearest.notna()], ['core', 'peri'], default='tissue')
    cells.loc[changed, 'display_region'] = np.select([spatial.notna(), nearest.notna()], ['core', 'peri'], default='tissue')
    cells.loc[changed, 'display_name'] = spatial.fillna(nearest).map(objs.new_name)
    after = cells.loc[changed, DISPLAY]; delta = after[after.fillna('').ne(before.fillna('')).any(axis=1)].copy()
    assert cells.display_parent.dropna().isin(objs.index).all()
    assert cells.display_name.dropna().isin(objs.new_name).all()
    return m[prior.columns], delta


def donor_task(args):
    tag, decision_path, stage = args; dest = stage / 'scientific'; name = tag + '.parquet'
    dead_cells, dead_objects = decisions(decision_path, tag)
    old = pd.read_parquet(PRIOR / 'objects' / name)
    oldgeo = pd.read_parquet(PRIOR / 'geometry' / name)
    before = pd.read_parquet(PRIOR / 'inventory' / name)
    previous_members = pd.read_parquet(PRIOR / 'memberships' / name)
    if dead_cells - set(before.index) or dead_objects - set(old.index):
        raise ValueError(f'{tag}: decision did not resolve to an active source UUID')
    cell = before.drop(index=list(dead_cells)).copy()
    obj = old.drop(index=list(dead_objects)).copy()
    geometry = oldgeo.loc[obj.index].copy()
    former = pd.Series(shapely.from_wkb(oldgeo.core_wkb.to_numpy()), index=oldgeo.index)
    cores = former.loc[obj.index].copy()
    reviewed=replacement_geometry(decision_path,tag)
    updates=dict(zip(reviewed.index,shapely.from_wkb(reviewed.wkb.to_numpy())))
    for uid,row in reviewed.iterrows():
        if uid not in obj.index:raise ValueError(f'{tag}: reviewed retained UUID absent {uid}')
        if 'object_class' in row and pd.notna(row.object_class) and row.object_class:
            if row.object_class not in CLASSES:raise ValueError(f'{tag}: invalid class for retained {uid}')
            obj.at[uid,'new_class']=geometry.at[uid,'new_class']=row.object_class
        if 'object_name' in row and pd.notna(row.object_name) and row.object_name:
            obj.at[uid,'new_name']=geometry.at[uid,'new_name']=row.object_name
    if not obj.new_name.is_unique:raise ValueError(f'{tag}: duplicate final names')
    if not set(updates).issubset(obj.index) or any(not g.is_valid or g.is_empty or g.area <= 0 for g in updates.values()):
        raise ValueError(f'{tag}: invalid reviewed survivor core replacement')
    for uid,g in updates.items():
        cores[uid] = g; geometry.at[uid, 'core_wkb'] = g.wkb
    detached = cell.index[cell.assigned_core_uuid.isin(dead_objects)]
    cell.loc[detached, 'assigned_core_uuid'] = None
    lost_members = before.loc[before.index.isin(dead_cells), 'assigned_core_uuid'].dropna()
    impacted_cores = set(lost_members).intersection(obj.index) | set(updates)
    coords = pd.read_parquet(V33 / 'eligibility-and-margins/approved-input-join' / name, columns=['x_um','y_um'])
    cal = json.loads((V33 / 'image-edge/fields' / (tag + '.json')).read_text())
    pitch = cal['x_um_per_pixel']
    field, inset = [shape(f['geometry']) for f in json.loads((V33 / 'image-edge/fields' / (tag + '.geojson')).read_text())['features']]
    tissue = shape(next(f['geometry'] for f in json.loads((V33 / 'image-edge/qupath-layers' / (tag + '.geojson')).read_text())['features'] if f['properties']['name']=='Tissue'))
    edge = pd.read_parquet(V33 / 'image-edge/cells' / name, columns=['outside_visible_inset'])
    native_status = []
    for uid in sorted(impacted_cores):
        owned = cell.index[cell.assigned_core_uuid.eq(uid)]
        if not len(owned):
            raise ValueError(f'{tag}: artifact excision empties retained {uid}; require object decision')
        obj.at[uid, 'corrected_edge_member_cell'] = bool(edge.loc[owned,'outside_visible_inset'].any())
        if uid in updates:
            g=cores[uid];area=g.area*pitch*cal['y_um_per_pixel'];obj.at[uid,'core_area_um2']=area;geometry.at[uid,'core_area_um2']=area
            obj.at[uid,'corrected_outline_crosses_inset']=not inset.covers(g)
            for radius in (20,100,250):
                buf=g.buffer(radius/pitch,quad_segs=16);desired=buf.area*pitch**2;seen=buf.intersection(field).area*pitch**2
                obj.at[uid,f'neighborhood_requested_area_{radius}_um2']=desired
                obj.at[uid,f'neighborhood_observed_area_{radius}_um2']=seen
                obj.at[uid,f'neighborhood_complete_{radius}']=(desired-seen)<=max(1e-7,desired*1e-12)
        complete=not any(obj.at[uid,k] for k in ['corrected_preclip_edge_component','preclip_ancestry_unresolved','corrected_outline_crosses_inset','corrected_edge_member_cell'])
        obj.at[uid,'corrected_core_complete']=complete
        native_status.append({'object_id':uid,'corrected_core_complete':complete,'whole_cells':len(owned),'removed_members':int(lost_members.eq(uid).sum()),'object_name':obj.at[uid,'new_name'] if uid in updates else '', 'object_class':obj.at[uid,'new_class'] if uid in updates else '', 'wkb':cores[uid].wkb_hex if uid in updates else ''})
    lost_large=set(old.index[old.new_class.ne(SINGLE)]).intersection(dead_objects)
    bands, native_bands = new_bands(obj,cores,former,updates,lost_large,geometry,pitch,tissue,set(old.index[old.new_class.ne(SINGLE)]))
    m, delta = current_members(tag,previous_members,cell,obj,cores,geometry,bands,coords,dead_objects,dead_cells,detached,set(updates))
    type_counts(obj,m,cell)
    # Where no record/geometry or native membership changed, every original scientific value must match bit for bit.
    prior_keys=set(previous_members[['cell_uuid','endocrine_object_uuid','region']].itertuples(index=False,name=None))
    now_keys=set(m[['cell_uuid','endocrine_object_uuid','region']].itertuples(index=False,name=None))
    changed={value[1] for value in prior_keys.symmetric_difference(now_keys)} | impacted_cores
    unchanged=obj.index[~obj.index.isin(changed)]
    pd.testing.assert_frame_equal(obj.loc[unchanged],old.loc[unchanged],check_exact=True,check_dtype=False)
    pd.testing.assert_frame_equal(cell.drop(columns=['assigned_core_uuid',*DISPLAY]),before.loc[cell.index].drop(columns=['assigned_core_uuid',*DISPLAY]),check_exact=True)
    assert (m.loc[m.region.eq('core'),'cell_uuid'].map(cell.assigned_core_uuid).to_numpy()==m.loc[m.region.eq('core'),'endocrine_object_uuid'].to_numpy()).all()
    assert len(m[m.region.eq('core')])==cell.assigned_core_uuid.notna().sum()
    for folder,df in [('geometry',geometry),('inventory',cell),('objects',obj),('memberships',m)]:
        df.to_parquet(dest/folder/name,compression='zstd',index=folder!='memberships')
    native_bands.to_csv(stage/'native_inputs/bands'/f'{tag}.tsv.gz',sep='\t',index=False)
    delta.to_csv(stage/'native_inputs/display'/f'{tag}.tsv.gz',sep='\t',index_label='object_id')
    pd.DataFrame(native_status,columns=['object_id','corrected_core_complete','whole_cells','removed_members','object_name','object_class','wkb']).to_csv(stage/'native_inputs/core_status'/f'{tag}.tsv.gz',sep='\t',index=False)
    phy=cell[cell.edge_adjusted_physical_eligible]
    census={'donor':tag,'detected':len(cell),'physical_cells':len(phy),'nuclear_cells':int(cell.edge_adjusted_nucleus_eligible.sum()),
            'objects':len(obj),'eligible_pairs':int(obj.eligible_pair_current.sum()),**{k:int(v) for k,v in phy.phenotype.value_counts().items()}}
    receipt={'donor':tag,'input_objects':len(old),'input_cells':len(before),'excluded_objects':len(dead_objects),'excluded_cells':len(dead_cells),
             'detached_retained_cells':len(detached),'remaining_objects_with_changed_membership_or_geometry':len(set(obj.index)&changed),
             'unchanged_features_verified':len(unchanged),'remaining_mixed_cores':[r['object_id'] for r in native_status],
             'updated_bands':len(bands),'changed_native_parents_or_display':len(delta),'membership_rows':len(m),'census':census}
    (dest/'donor_receipts'/f'{tag}.json').write_text(json.dumps(receipt,indent=2)+'\n')
    return census


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--decisions',required=True,type=Path);p.add_argument('--stage',required=True,type=Path);p.add_argument('--workers',type=int,default=6);a=p.parse_args()
    dest=a.stage/'scientific'
    for folder in ['geometry','inventory','objects','memberships','donor_receipts','features','lineage']:
        (dest/folder).mkdir(parents=True,exist_ok=True)
    for folder in ['bands','display','core_status']:
        (a.stage/'native_inputs'/folder).mkdir(parents=True,exist_ok=True)
    tags=sorted(f.stem for f in (PRIOR/'objects').glob('*.parquet'))
    for file in ['excluded_objects.csv','excluded_cells.csv']:
        if not set(pd.read_csv(a.decisions/file).donor).issubset(tags): raise ValueError('Unrecognized donor in '+file)
    with ProcessPoolExecutor(a.workers) as pool:counts=list(pool.map(donor_task,[(t,a.decisions,a.stage) for t in tags]))
    old_counts=pd.read_csv(PRIOR/'features/donor_counts.csv')
    pd.DataFrame(counts).reindex(columns=old_counts.columns,fill_value=0).fillna(0).to_csv(dest/'features/donor_counts.csv',index=False)
    obj=pd.concat([pd.read_parquet(dest/'objects'/f'{tag}.parquet').reset_index() for tag in tags],ignore_index=True)
    ref=pd.read_parquet(PRIOR/'features/core_peri_by_object.parquet')
    assert not obj.duplicated(['image','object_id']).any()
    obj[ref.columns].to_parquet(dest/'features/core_peri_by_object.parquet',index=False,compression='zstd')
    cross=pd.read_csv(PRIOR/'source_to_candidate_crosswalk.csv',keep_default_na=False)
    rows=[]
    for r in cross.itertuples():
        for uid in filter(None,r.linked_current_v33_uuids.split(';')):
            rows.append({'image':r.image,'source_classifier_uuid':r.script1_uuid,'object_id':uid})
    active=pd.DataFrame(rows).merge(obj[['image','object_id','new_name','new_class']],on=['image','object_id'],how='inner',validate='many_to_one').drop_duplicates()
    assert set(active.object_id)==set(obj.object_id)
    active.to_parquet(dest/'lineage/active_source_to_object.parquet',compression='zstd',index=False)
    rec={'input_candidate':str(BASE),'input_decision_sha256':{p.name:sha(p) for p in sorted(a.decisions.glob('*')) if p.name in {'excluded_cells.csv','excluded_objects.csv','excluded_signal_regions.parquet','retained_core_geometry.parquet'}},
         'input_object_table_sha256':sha(PRIOR/'features/core_peri_by_object.parquet'),'objects':len(obj),'cells':sum(r['detected'] for r in counts),
         'physical_cells':sum(r['physical_cells'] for r in counts),'nuclear_cells':sum(r['nuclear_cells'] for r in counts),'eligible_pairs':sum(r['eligible_pairs'] for r in counts),
         'source_lineages':len(active),'script_sha256':sha(Path(__file__)),
         'method':'Remove the decision cell UUIDs globally from inventory and every region. Remove every selected physical object and its geometry, data, and children. Keep unaffected identities; reassign genuine surviving detached cells to neighboring 20 µm bands or tissue. Non-Single bands are rebuilt from surviving cores and actual Tissue. Singles have native cores only. Recompute exact latest v33 phenotype, physical/nuclear QC and model eligibility counts and all affected display assignments.'}
    (dest/'scientific_receipt.json').write_text(json.dumps(rec,indent=2)+'\n');print(rec['objects'],rec['cells'],flush=True)
if __name__=='__main__':main()
