"""Crosswalk the pre-augmentation October detection universe and the inclusion filter."""
import json
import pandas as pd
from native import OUT,RAW
def run():
    counts=[]
    (OUT/'upstream').mkdir(exist_ok=True)
    for f in sorted((OUT/'ledger').glob('*.parquet')):
        tag=f.stem
        original=pd.Index(pd.read_parquet(RAW.parent/'uniform-20donor-20261015/cells'/f.name,columns=['Object ID'])['Object ID'])
        augmented=pd.Index(pd.read_parquet(RAW.parent/'uniform-20donor-20261029-v19-work/cells'/f.name,columns=['Object ID'])['Object ID'])
        assert original.is_unique and augmented.is_unique
        d=pd.read_parquet(f,columns=['disposition'])
        base=RAW/'filter'/tag
        r=pd.DataFrame(index=original.union(augmented).union(d.index));r.index.name='object_id'
        r['in_oct15']=r.index.isin(original);r['in_augmented']=r.index.isin(augmented);r['in_v33']=r.index.isin(d.index)
        r['augmentation_decision']='original'
        for status in ['accepted','rejected','deferred']:
            ids=json.loads((base/(status+'_new_ids.json')).read_text())
            r.loc[ids,'augmentation_decision']=status
        r=r.join(d)
        r['disposition']=r.disposition.fillna('removed by augmentation review')
        r.loc[~r.in_augmented,'disposition']='earlier segmentation; no matching later UUID'
        assert ((r.in_augmented & ~r.in_v33)==r.augmentation_decision.isin(['rejected','deferred'])).all(),tag
        assert r.in_augmented[r.in_v33].all(),tag
        counts.append(r.groupby(['in_oct15','in_augmented','in_v33','augmentation_decision','disposition']).size().rename('n').reset_index().assign(donor=tag))
        r.to_parquet(OUT/'upstream'/f.name,compression='zstd')
    pd.concat(counts).to_csv(OUT/'upstream_census.csv',index=False)
if __name__=='__main__':run()
