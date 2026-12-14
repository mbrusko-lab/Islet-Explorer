"""Reopen each physical-cell export and carry the final native subtype and disposition by cell UUID."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import json,os
import pandas as pd
from build_scientific_inputs import OUT,SCI,FINAL,save,digest
from assemble_pubapp_sources import STAGE,SUMMARY,atomic_csv
from public_vocabulary import CONTRACT,canonical
COLS=['subtype_status','subtype','identity_resolution','broad_evidence_ref','assigned_core_uuid','display_parent','display_name','display_region','native_parent_kind','evidence_ref','rule_version']
def enrich(df,reference):
    ids=df.cell_uuid if 'cell_uuid' in df else df.index
    annot=reference.loc[ids]
    if 'phenotype' in df:
        assert pd.Series(df.phenotype.values).astype('string').equals(pd.Series(annot.phenotype.values).astype('string'))
    if 'public_broad_class' in df:
        left=pd.Series(df.public_broad_class.values).astype('string').fillna('');right=pd.Series(annot.public_broad_class.values).astype('string').fillna('')
        assert left.equals(right)
    for name in COLS:
        if name in df:
            actual=pd.Series(df[name].values).astype('string').fillna('')
            expected=pd.Series(annot[name].values).astype('string').fillna('')
            assert actual.equals(expected),name
        df[name]=annot[name].values
    return df
def one(tag):
    path=SCI/'inventory'/(tag+'.parquet')
    inv=pd.read_parquet(path,columns=['phenotype','public_broad_class','edge_adjusted_physical_eligible',*COLS])
    case=int(tag.split('_')[-1]);cohort=inv.loc[inv.edge_adjusted_physical_eligible]
    for kind,keep_index in [('spatial_cells',True),('drilldown',False)]:
        p=SCI/kind/(tag+'.parquet')
        f=enrich(pd.read_parquet(p),inv);save(f,p,keep_index)
    p=STAGE/'cell_types'/(str(case)+'.parquet');f=pd.read_parquet(p).set_index('object_id')
    save(enrich(f,cohort).rename_axis('object_id').reset_index(),p,False)
    p=STAGE/'donors'/(str(case)+'.csv')
    f=enrich(pd.read_csv(p,low_memory=False),cohort);atomic_csv(f,p)
    cells,all_members=0,0
    for p in sorted((STAGE/'cells').glob(str(case)+'_*.csv')):
        f=enrich(pd.read_csv(p,low_memory=False),cohort);atomic_csv(f,p);cells+=len(f);all_members+=1
    true_only=cohort.loc[cohort.identity_resolution.eq('broad_lineage_only')]
    assert true_only.subtype.isna().all() and true_only.subtype_status.eq('undetermined').all()
    return {'donor':tag,'eligible':len(cohort),'primary_cells':len(inv),'object_files':all_members,'physical_object_memberships':cells,
            'physical_broad_only':len(true_only),'total_broad_only':int(inv.identity_resolution.eq('broad_lineage_only').sum())}
if __name__=='__main__':
    signature=digest(FINAL.parent/'READY.json')
    tags=sorted(json.loads((FINAL.parent/'READY.json').read_text())['donors']);assert len(tags)==20
    assert json.loads((SUMMARY/'all_donors.json').read_text())['typing_ready_sha256']==signature
    evidence=json.loads((OUT/'native-focal-measurements/public_evidence_readback.json').read_text())
    assert evidence['typing_ready_sha256']==signature
    with ProcessPoolExecutor(6) as pool:rows=list(pool.map(one,tags))
    by_donor={r['donor']:r for r in evidence['donors']}
    for row in rows:
        expected=by_donor[row['donor']]
        assert row['total_broad_only']==expected['broad'] and row['physical_broad_only']==expected['physical_broad']
    assert digest(FINAL.parent/'READY.json')==signature
    (OUT/'cell_export_verification.json').write_text(json.dumps({'source_sha256':signature,'public_policy_sha256':digest(CONTRACT),'donors':rows},indent=2)+'\n')
    print('Verified final cell export annotations throughout the 20 donors',flush=True)
