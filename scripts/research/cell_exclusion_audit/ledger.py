"""Reconcile four UUID inventories and draw the fixed, blinded review sample."""
import hashlib
import json
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from native import RAW, REPO, OUT, DEV, PROJECT

RELEASE = DEV/'uniform-20donor-v29-frozen'
ARCHIVE = RAW.parents[2]
EDGE = ARCHIVE/'output/app_hypotheses_20261104/shared/edge'
REPLAY = REPO/'tmp/v24-replay'
SEED = 20261202


def frame(file, columns, key='object_id'):
    return pd.read_parquet(file,columns=[key,*columns]).set_index(key,verify_integrity=True).rename_axis('object_id')


def same_ids(left,right):
    if len(left.index.symmetric_difference(right.index)):
        raise ValueError('UUID inventories differ')


def donor(row):
    tag, cid = row.image, str(row.case_id)
    file = tag+'.parquet'
    qc_cols = ['qc_analysis_eligible','qc_estimation_eligible','qc_spillover_context_eligible','qc_reasons','qc_flags','cell_area_px','nucleus_area_px']
    d = frame(REPLAY/'redsea'/file,qc_cols)
    d[['qc_flags','qc_reasons']] = d[['qc_flags','qc_reasons']].fillna('')
    raw_cols = ['Centroid X µm','Centroid Y µm','Cell: Area µm^2','Cell: Solidity','Nucleus: DAPI: Mean','Cell: DAPI: Mean']
    raw = frame(RAW/'cells'/file,raw_cols,'Object ID')
    same_ids(d,raw)
    raw.columns=['x_um','y_um','area_um2','solidity','nuclear_dapi','cell_dapi']
    d=d.join(raw)
    re=frame(OUT/'replay'/file,[*qc_cols,'has_native_nucleus'])
    same_ids(d,re)
    re=re.loc[d.index]
    for col in qc_cols:
        assert d[col].equals(re[col]) or np.array_equal(d[col],re[col]), (tag,col)
    d['has_native_nucleus']=re.has_native_nucleus
    native=pd.read_csv(OUT/'v33'/(tag+'.tsv.gz'),sep='\t',usecols=['object_id','v33_class']).set_index('object_id',verify_integrity=True)
    same_ids(d,native)
    d=d.join(native)
    ctx=frame(REPLAY/'context'/file,['islet_num','endocrine_object_class'])
    same_ids(d,ctx)
    d=d.join(ctx)
    app=frame(RELEASE/'cell_types'/(cid+'.parquet'),['phenotype','islet_name','cell_region'])
    assert app.index.isin(d.index).all()
    d=d.join(app)
    iden=frame(REPO/'tmp/v27-terminal-replay/identity'/file,['label','excluded_reason','confirming_markers','tags'])
    same_ids(d.loc[d.qc_analysis_eligible],iden)
    d=d.join(iden.rename(columns={'label':'v27_identity','excluded_reason':'v27_exclusion_reason'}))
    hist=frame(ARCHIVE/'output/typing_revision_20261105/revised_labels'/file,['revised_label'])
    assert hist.index.isin(d.index).all()
    d=d.join(hist.rename(columns={'revised_label':'historical_label'}))
    edge=frame(EDGE/'cells'/(cid+'.parquet'),['exclusion_reason'])
    same_ids(d,edge)
    d=d.join(edge.rename(columns={'exclusion_reason':'historical_edge_reason'}))
    d['disposition']=np.select([~d.qc_analysis_eligible,d.phenotype.isna()],['geometry QC','marker conflict'],default='analyzed')
    assert ((d.disposition=='geometry QC')==(d.v33_class=='Excluded - cell QC')).all(),tag
    assert ((d.disposition=='marker conflict')==(d.v33_class=='Conflicting markers - excluded')).all(),tag
    assert (d.loc[d.disposition=='marker conflict','v27_exclusion_reason']=='conflicting_markers').all()
    assert (len(d),sum(~d.qc_analysis_eligible),sum(d.disposition=='marker conflict'),len(app))==(row.objects_detected,row.not_analysis_eligible,row.excluded,row.analysed)
    d['reason_set']=np.where(d.qc_reasons!='',d.qc_reasons,d.disposition)
    assert (d.qc_analysis_eligible==(d.qc_reasons=='')).all()
    d['first_recorded_reason']=d.reason_set.str.split(';').str[0]
    d['donor']=tag
    d['field_250um']=(d.x_um//250).astype(int).astype(str)+'_'+(d.y_um//250).astype(int).astype(str)
    d.to_parquet(OUT/'ledger'/file,compression='zstd')
    # Equal-probability systematic sample within each exclusive reason stratum, spatially ordered.
    rng=np.random.default_rng(SEED+int(cid))
    exc=d[d.disposition!='analyzed']
    groups=exc.groupby('reason_set').size()
    quota=np.minimum(groups,2)
    while quota.sum()<50:
        choice=(groups/(quota+1)).where(quota<groups).idxmax()
        quota.loc[choice]+=1
    quota['analyzed']=25
    samples=[]
    for group,n in quota.items():
        g=d[d.reason_set==group].sort_values(['field_250um','y_um','x_um'])
        ix=np.floor((np.arange(n)+rng.random())*len(g)/n).astype(int)
        pick=g.iloc[ix].copy()
        pick['inclusion_probability']=n/len(g)
        pick['sample']='probability'
        samples.append(pick)
    sample=pd.concat(samples)
    remain=d.drop(sample.index)
    picks=[]
    for lo,hi in [(19,20),(20,21)]:
        g=remain[remain.area_um2.between(lo,hi,inclusive='left') & remain.has_native_nucleus & (remain.nucleus_area_px<remain.cell_area_px)]
        if len(g):picks.append(g.sample(2 if len(g)>1 else 1,random_state=SEED))
    for name,mask in [('near-full',(remain.cell_area_px-remain.nucleus_area_px).between(1,3)),('multiple',remain.qc_reasons.str.contains(';')),('edge',remain.historical_edge_reason.str.contains('border',na=False))]:
        if mask.any(): picks.append(remain[mask].sample(min(2,mask.sum()),random_state=SEED))
    challenge=pd.concat(picks)
    challenge=challenge.loc[~challenge.index.duplicated()].copy()
    challenge['sample']='challenge'
    sample=pd.concat([sample,challenge])
    sample['review_id']=[hashlib.sha256(('blind-20261202-'+tag+i).encode()).hexdigest()[:14] for i in sample.index]
    return sample.reset_index()


if __name__=='__main__':
    (OUT/'ledger').mkdir(exist_ok=True)
    (OUT/'review').mkdir(exist_ok=True)
    rows=pd.read_csv(RELEASE/'census.csv').to_dict('records')
    from types import SimpleNamespace
    with ProcessPoolExecutor(4) as pool:
        samples=pd.concat(pool.map(donor,[SimpleNamespace(**r) for r in rows]),ignore_index=True)
    key=samples.sort_values('review_id')
    key.to_parquet(OUT/'review_key.parquet',index=False)
    for reviewer in ['A','B','adjudicated']:
        sheet=key[['review_id']].sample(frac=1,random_state=SEED+ord(reviewer[0])).assign(segmentation='',measurement='',identity='',notes='')
        result=OUT/'review'/f'scores_{reviewer}.csv'
        if result.exists():
            assert set(pd.read_csv(result).review_id)==set(sheet.review_id)
        else:
            sheet.to_csv(result,index=False)
    print(key.groupby('sample').size())
