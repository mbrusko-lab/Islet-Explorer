"""Publish keyed v33 object, drilldown and spatial tables from reviewed inventory and saved native geometry."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse
import hashlib
import json
import os
import sys

import numpy as np
import pandas as pd

import roots
OUT = roots.KI67 / 'deployment'
PROJECT = roots.DATA_CHECKOUT
CANDIDATE = PROJECT / 'output/v33_halo_review_20261203/scientific'
SCI = OUT / 'scientific'
FINAL = OUT.parent / 'typing/inventory'
JOIN_TAGS = {'Aab_6538', 'Aab_6558', 'T1D_6534', 'T1D_6551'}
ANATOMY = OUT/'anatomy/scientific'
RETIREMENTS=OUT/'endocrine-retirements/final-rims'

def retired_donors():
    manifest=RETIREMENTS/'manifest.json'
    if not manifest.is_file():return set()
    content=json.loads(manifest.read_text())
    return {r['donor'] for r in content['donors']}

def active_anatomy_tags():
    return JOIN_TAGS | retired_donors()


def anatomy_path(donor, directory):
    root = ANATOMY if donor in JOIN_TAGS and directory in {'objects','geometry','inventory','memberships','structure_coverage'} else CANDIDATE
    if donor in retired_donors() and directory in {'objects','geometry','inventory','memberships','structure_coverage'}:
        root=RETIREMENTS/'scientific'
    return root/directory/(donor+'.parquet')

SINGLES = json.loads((PROJECT / 'output/v33_deployment_status_20261203/single_membership_readback.json').read_text())['records']
sys.path.insert(0, str(roots.CODE / 'instanseg_restored'))
from build_scientific_tables import type_counts
from public_vocabulary import attach_public_classes,broad_counts,exclude_undetermined_from_named_counts,reviewed_public_evidence,CONTRACT


def digest(path):
    with path.open('rb') as data:
        return hashlib.file_digest(data, 'sha256').hexdigest()


def load(donor, directory):
    return pd.read_parquet(anatomy_path(donor,directory))


def save(data, destination, index):
    destination.parent.mkdir(parents=True, exist_ok=True)
    stage = destination.with_suffix('.partial.parquet')
    data.to_parquet(stage, compression='zstd', index=index)
    stage.replace(destination)


def repair_single_link(donor, inv, obj, member):
    entry = SINGLES[donor]['latest']
    cell, core = entry['cell_uuid'], entry['core_uuid']
    assert entry['same_geometry'] and entry['area_symmetric_difference_native_px2'] == 0
    assert inv.index.is_unique and obj.index.is_unique
    assert obj.at[core, 'new_class'] == 'EndocrineSingle'
    assert obj.at[core, 'new_name'] == entry['core_name']
    seen = member.loc[(member.cell_uuid == cell) & member.region.eq('core'), 'endocrine_object_uuid']
    if len(seen):
        assert list(seen) == [core]
        return member
    assert inv.at[cell, 'assigned_core_uuid'] in (core, None) or pd.isna(inv.at[cell, 'assigned_core_uuid'])
    inv.loc[cell, ['assigned_core_uuid','display_parent','native_parent_kind']] = [core,core,'core']
    # A Single is independently counted in nearby peri regions and outside the Islet/Cluster spatial display.
    row = dict(donor=donor, cell_uuid=cell, endocrine_object_uuid=core, region='core',
               core_complete=bool(obj.at[core, 'corrected_core_complete']),
               edge_adjusted_physical_eligible=bool(inv.at[cell, 'edge_adjusted_physical_eligible']),
               edge_adjusted_nucleus_eligible=bool(inv.at[cell, 'edge_adjusted_nucleus_eligible']))
    return pd.concat([member, pd.DataFrame([row])], ignore_index=True)


def prepare(donor):
    file = donor + '.parquet'
    source = FINAL / file
    ready_path=FINAL.parent/'READY.json'
    ready_hash=digest(ready_path)
    expected=json.loads(ready_path.read_text())['donors'][donor]['inventory_sha256']
    assert digest(source)==expected
    raw = load(donor, 'inventory')
    inv = pd.read_parquet(source)
    assert inv.index.is_unique and set(inv.index) == set(raw.index)
    inv = inv.loc[raw.index].copy()
    attach_public_classes(inv)
    reviewed=reviewed_public_evidence(ready_path,ready_hash).loc[donor]
    assert set(reviewed.index)<=set(inv.index)
    assert 'public_broad_class' in pd.read_parquet(source,columns=['public_broad_class'])
    pd.testing.assert_series_equal(inv.loc[reviewed.index,'public_broad_class'].astype('string'),reviewed.public_broad_class.astype('string'),check_names=False)
    pd.testing.assert_series_equal(inv.loc[reviewed.index,'public_subtype_status'].astype('string'),reviewed.subtype_status.astype('string'),check_names=False)
    inv['generic_epithelial_marker_evidence']=False
    inv.loc[reviewed.index,'generic_epithelial_marker_evidence']=reviewed.generic_epithelial_evidence.to_numpy(dtype=bool)
    # These fields capture physical anatomy/QC and are independent of typing.
    for field in ['qc_typing_eligible','qc_nucleus_eligible','edge_adjusted_physical_eligible',
                  'edge_adjusted_nucleus_eligible','assigned_core_uuid']:
        pd.testing.assert_series_equal(inv[field], raw[field], check_dtype=False)
    for field in ['native_parent_kind','display_region','display_name','display_parent']:
        inv[field]=raw[field]
    objects, members = load(donor, 'objects'), load(donor, 'memberships')
    from native_object_features import nearest_islets,native_calibration
    nearest=nearest_islets(load(donor,'geometry'),np.mean(native_calibration(donor)))
    for field in nearest:objects[field]=nearest.loc[objects.index,field]
    if donor in SINGLES and SINGLES[donor]['latest']['core_uuid'] in objects.index:
        members = repair_single_link(donor, inv, objects, members)
    assert not members.duplicated(['cell_uuid', 'endocrine_object_uuid', 'region']).any()
    assert members.cell_uuid.isin(inv.index).all() and members.endocrine_object_uuid.isin(objects.index).all()
    expected_core_parents = inv.assigned_core_uuid.dropna().sort_index()
    found = members.loc[members.region.eq('core')].set_index('cell_uuid').endocrine_object_uuid.sort_index()
    assert found.index.is_unique and found.index.equals(expected_core_parents.index) and np.array_equal(found, expected_core_parents)
    for flag in ['edge_adjusted_physical_eligible','edge_adjusted_nucleus_eligible']:
        np.testing.assert_array_equal(members[flag], members.cell_uuid.map(inv[flag]))
    np.testing.assert_array_equal(members.core_complete, members.endocrine_object_uuid.map(objects.corrected_core_complete))
    # Every eligible label must have a count column; a newly encountered label is a legitimate zero elsewhere.
    accepted = inv.loc[inv.edge_adjusted_physical_eligible,'phenotype'].dropna().unique()
    for region in ('core','peri'):
        for label in accepted:
            col = region+'_count__'+label
            if col not in objects:
                objects[col] = 0
    type_counts(objects, members, inv)
    exclude_undetermined_from_named_counts(objects,members,inv)
    broad_counts(objects,members,inv)
    assert objects.reviewed_core_cells_all.gt(0).all(), list(objects.index[objects.reviewed_core_cells_all.eq(0)])
    spatial = load(donor,'spatial_cells').loc[inv.index].copy()
    structural_context = pd.read_parquet(RETIREMENTS/'scientific/structure_context'/file).loc[inv.index]
    for column in structural_context.columns:
        if column in spatial: spatial[column]=structural_context[column]
    published_identity=['public_broad_class','public_subtype_status','public_display_label','generic_epithelial_marker_evidence',
                        'subtype_status','subtype','identity_resolution','evidence_ref','broad_evidence_ref','rule_version',
                        'assigned_core_uuid','native_parent_kind','display_parent','display_name','display_region']
    for col in published_identity:spatial[col]=inv[col]
    for field in spatial.columns.intersection(inv.columns):
        spatial[field] = inv[field]
    cache_file=SCI/'signed_distances'/file
    metadata_file=cache_file.with_suffix('.json')
    geometry_sha=digest(anatomy_path(donor,'geometry'))
    cached=False
    if metadata_file.is_file() and cache_file.is_file():
        description=json.loads(metadata_file.read_text())
        if description['geometry_sha256']==geometry_sha:
            assert digest(cache_file)==description['values_sha256']
            distances=pd.read_parquet(cache_file).loc[spatial.index]
            for column in ['x_um','y_um','assigned_core_uuid']:
                pd.testing.assert_series_equal(spatial[column],distances[column],check_dtype=False)
            for column in ['signed_dist','signed_dist_islet']:spatial[column]=distances[column]
            cached=True
    if donor in active_anatomy_tags() and not cached:
        import shapely
        sys.path.insert(0, str(roots.CODE/'halo_review'))
        from publish_halo_views import uniform_signed_distance
        points=shapely.points(spatial[['x_um','y_um']].to_numpy()/.3774)
        geometry=load(donor, 'geometry')
        spatial['signed_dist']=uniform_signed_distance(geometry,points,inv.assigned_core_uuid,['Islet','EndocrineCluster'])
        spatial['signed_dist_islet']=uniform_signed_distance(geometry,points,inv.assigned_core_uuid,['Islet'])
    prior_drill = load(donor, 'drilldown')
    drill = members.rename(columns={'endocrine_object_uuid':'object_id'}).copy()
    drill['object_name'] = drill.object_id.map(objects.new_name)
    drill['object_class'] = drill.object_id.map(objects.new_class)
    drill = drill.join(spatial[spatial.columns.intersection(prior_drill.columns).difference(drill.columns)], on='cell_uuid', validate='many_to_one')
    drill = drill.join(inv[inv.columns.intersection(prior_drill.columns).difference(drill.columns)],on='cell_uuid',validate='many_to_one')
    assert set(prior_drill.columns).issubset(drill.columns)
    drill = drill.loc[:, prior_drill.columns]
    for col in published_identity:drill[col]=drill.cell_uuid.map(inv[col])
    for folder, table, index in [('inventory',inv,True),('memberships',members,False),('objects',objects,True),
                                 ('spatial_cells',spatial,True),('drilldown',drill,False)]:
        save(table, SCI/folder/file, index)
    assert digest(ready_path)==ready_hash and digest(source)==expected
    result = dict(donor=donor, public_vocabulary_sha256=digest(CONTRACT), source_ready_sha256=ready_hash, source_geometry_sha256=geometry_sha,input_inventory=expected, physical=int(inv.edge_adjusted_physical_eligible.sum()),
                  nuclear=int(inv.edge_adjusted_nucleus_eligible.sum()), objects=len(objects), cells=len(inv),
                  eligible_pairs=int(objects.eligible_pair_current.sum()), memberships=len(members),
                  repaired_single=donor in SINGLES,changed_labels=int((inv.phenotype.fillna('')!=raw.phenotype.fillna('')).sum()),
                  all_cores_associated=True)
    (SCI/'receipts'/f'{donor}.json').write_text(json.dumps(result,indent=2)+'\n')
    print(donor, result['cells'], result['changed_labels'], flush=True)


def combine(tags):
    objects = pd.concat([pd.read_parquet(SCI/'objects'/f'{d}.parquet').reset_index() for d in tags], ignore_index=True)
    assert not objects.duplicated(['image','object_id']).any()
    save(objects,SCI/'features/core_peri_by_object.parquet',False)
    counts = pd.DataFrame([json.loads((SCI/'receipts'/f'{d}.json').read_text()) for d in tags])
    counts.to_csv(SCI/'features/donor_census.csv',index=False)
    exclusions = pd.read_csv(CANDIDATE.parent/'decisions/excluded_objects.csv')
    assert not set(exclusions.object_uuid) & set(objects.object_id)
    ledgers = [pd.read_csv(OUT/'anatomy/native'/(d+'.ledger.tsv'),sep='\t') for d in sorted(JOIN_TAGS)]
    retire = pd.concat(ledgers).query('retires')
    assert len(retire)==42 and not set(retire.previous_core) & set(objects.object_id)
    invalid=[]
    for d in retired_donors():
        invalid.extend(pd.read_csv(RETIREMENTS/'native'/(d+'.retired.tsv'),sep='\t').object_id)
    assert not set(invalid) & set(objects.object_id)
    assert len(objects)==10119-len(retire)-len(invalid) and int(counts.cells.sum())==sum(r['cells_after'] for r in json.loads((RETIREMENTS/'manifest.json').read_text())['donors'])
    expected_members = sum(len(load(d,'memberships')) for d in tags)
    assert int(counts.memberships.sum())==expected_members
    assert counts.repaired_single.sum()==2
    latest=digest(FINAL.parent/'READY.json')
    assert counts.source_ready_sha256.eq(latest).all()
    structure=OUT/'structural-correction/verification.json'
    fingerprints=json.loads(structure.read_text())
    assert fingerprints['anatomy_manifest_sha256']==digest(RETIREMENTS/'manifest.json')
    for record in fingerprints['donors']:
        tag=record['donor'];file=tag+'.parquet'
        assert record['cell_context_sha256']==digest(RETIREMENTS/'scientific/structure_context'/file)
        assert record['coverage_sha256']==digest(RETIREMENTS/'scientific/structure_coverage'/file)
        assert record['native_components_sha256']==digest(OUT/'native-structures'/(tag+'.tsv.gz'))
    receipt=dict(typing_ready_sha256=latest,registered_structure_replay_sha256=digest(structure),anatomy_manifest_sha256=digest(RETIREMENTS/'manifest.json'),object_table_sha256=digest(SCI/'features/core_peri_by_object.parquet'),
                 donor_census_sha256=digest(SCI/'features/donor_census.csv'),objects=len(objects),cells=int(counts.cells.sum()),
                 memberships=int(counts.memberships.sum()),donor_receipts={t:digest(SCI/'receipts'/(t+'.json')) for t in tags})
    (SCI/'READY.json').write_text(json.dumps(receipt,indent=2)+'\n')


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--donors',nargs='+')
    parser.add_argument('--workers',type=int,default=4)
    args=parser.parse_args()
    for name in ['inventory','memberships','objects','spatial_cells','drilldown','features','receipts']:
        (SCI/name).mkdir(parents=True,exist_ok=True)
    tags = sorted(path.stem for path in (CANDIDATE/'inventory').glob('*.parquet'))
    assert len(tags)==20
    with ThreadPoolExecutor(args.workers) as pool:
        list(pool.map(prepare, args.donors or tags))
    if not args.donors:
        combine(tags)

if __name__ == '__main__':
    main()
