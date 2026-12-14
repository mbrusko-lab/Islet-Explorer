"""Summarize unique, physically eligible tissue cells using the signed marker calls and their measured denominators."""
from pathlib import Path
from hashlib import sha256
import argparse,json
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

import roots
import image_edges
ROOT=roots.RUN
BASE=roots.KI67/'deployment'

def run(shards, label):
    result=ROOT/'analysis'/('cell-profile-'+label); result.mkdir(exist_ok=True,parents=True)
    profiles=[];endpoints=[];checks=[]
    files=sorted((shards/'distance').glob('*.parquet'));assert len(files)==20
    for f in files:
        marks=[c for c in pq.read_schema(f).names if c.endswith('_pos')];assert len(marks)==31 and 'Ki67_pos' in marks
        cols=['cell_uuid','case_id','donor_status','phenotype','edge_adjusted_physical_eligible','edge_adjusted_nucleus_eligible']+marks
        d=pd.read_parquet(f,columns=cols).sort_values('cell_uuid').reset_index(drop=True)
        if label=='baseline':
            # The sealed generation's cells under the run's image edge: on an image whose field the run corrects, the
            # cells outside the corrected inset are not analysis cells and leave the profile.
            gone=image_edges.outside(f.stem).reindex(d.cell_uuid);assert gone.notna().all(),f.stem;gone=gone.to_numpy(dtype=bool)
            assert f.stem in image_edges.corrected() or not gone.any(),f.stem
            d=d.loc[~gone].reset_index(drop=True)
        assert d.cell_uuid.is_unique and d.phenotype.notna().all() and d.edge_adjusted_physical_eligible.all()
        assert not d.loc[~d.edge_adjusted_nucleus_eligible,'Ki67_pos'].notna().any()
        tag=f.stem;cid=d.case_id.iloc[0];status=d.donor_status.iloc[0];assert d.case_id.nunique()==d.donor_status.nunique()==1
        group=d.groupby('phenotype',observed=True)[marks]; nn=group.count();positive=group.sum();sizes=d.phenotype.value_counts()
        assert (positive<=nn).all().all() and (positive>=0).all().all()
        for phen in nn.index:
            for m in marks:
                profiles.append(dict(case_id=cid,donor_status=status,source_phenotype=phen,phenotype='Unclassified' if phen=='Panel undetected' else phen,marker=m[:-4],positive=int(positive.at[phen,m]),callable=int(nn.at[phen,m]),total_physical=int(sizes[phen])))
        endp=int((d.phenotype=='Panel undetected').sum());endpoints.append(dict(case_id=cid,donor_status=status,endpoint='unclassified',numerator=endp,denominator=len(d),percent=100*endp/len(d)))
        uid_sha=sha256('\n'.join(d.cell_uuid).encode()).hexdigest(); scientific_sha=sha256(pd.util.hash_pandas_object(d[cols],index=False).values.tobytes()).hexdigest()
        checks.append(dict(donor=tag,n=len(d),cell_ids_sha256=uid_sha,phenotype_callable_state_sha256=scientific_sha,nuclear_callable=int(d.Ki67_pos.notna().sum())))
    detail=pd.DataFrame(profiles);detail.to_parquet(result/'donor_marker_profiles.parquet',index=False)
    counts=detail.groupby(['phenotype','source_phenotype','marker'],as_index=False).agg(positive=('positive','sum'),callable=('callable','sum'),total_physical=('total_physical','sum'),n_donors_callable=('callable',lambda n:int((n>0).sum())))
    counts['percent']=100*counts.positive/counts.callable.replace(0,np.nan);counts['missing']=counts.total_physical-counts.callable
    counts.to_csv(result/'workbook_marker_profiles.csv',index=False);pd.DataFrame(endpoints).to_csv(result/'unclassified_by_donor.csv',index=False)
    (result/'receipt.json').write_text(json.dumps(checks,indent=2)+'\n');print(label,len(detail),len(counts),sum(x['n'] for x in checks),flush=True)
    if label=='current':
        original=json.loads((ROOT/'analysis/cell-profile-baseline/receipt.json').read_text());assert original==checks,'Cell-level membership independent analysis changed: inspect UUID-calibrated evidence before publishing.'
        (ROOT/'analysis/workbook_marker_profiles.csv').write_bytes((result/'workbook_marker_profiles.csv').read_bytes())
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('generation',choices=['baseline','current']);a=ap.parse_args();run(BASE/'source-shards' if a.generation=='baseline' else ROOT/'source-shards',a.generation)
