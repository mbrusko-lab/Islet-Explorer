"""Survey estimates, local controls, size contrast, marker provenance, generation totals."""
import json
import numpy as np
import pandas as pd
from native import OUT,REPO,DEV,RAW
from ledger import RELEASE

SETS={'Analyzed controls':'analyzed','Marker conflict':'marker conflict','Area only':'cell_area_below_min','Filled nucleus only':'nucleus_fills_cell','Area + filled nucleus':'cell_area_below_min;nucleus_fills_cell','Missing nucleus only':'missing_nucleus_geometry'}
def estimates(d,by):
    rows=[]
    for name,g in d.groupby(by):
        rng=np.random.default_rng(20261202)
        g=g.copy()
        # Cluster multipliers retain sparse strata; treat these as empirical uncertainty intervals.
        donor=pd.factorize(g.donor)[0]
        field=pd.factorize(g.donor+':'+g.field_250um)[0]
        ws=1/g.inclusion_probability.to_numpy()
        metrics={'single_match':g['matches_0.85'].eq(1),'lower_threshold':g['matches_0.65'].eq(1),
                 'higher_threshold':g['matches_1.05'].eq(1),'stable':g[['matches_0.65','matches_0.85','matches_1.05']].eq(1).all(axis=1),
                 'shift_control':g.shift_match_fraction,'area_remaining':g['matches_0.85'].eq(1)&g.cytoplasm_area_proxy_um2.ge(3),
                 'mask_agreement':g.native_nucleus_iou.ge(.5),'outside_clipped':~g.clipped,
                 'rim_enrichment':g.membrane_rim_ratio.ge(1.25),'paired_excess':g['matches_0.85'].eq(1)-g.shift_match_fraction}
        bw=rng.exponential(size=(2000,donor.max()+1))[:,donor]*rng.exponential(size=(2000,field.max()+1))[:,field]*ws
        for m,v in metrics.items():
            point=np.average(v,weights=ws)
            lo,hi=np.quantile(bw@v/bw.sum(axis=1),[.025,.975])
            rows.append(dict(group=name,metric=m,n=len(g),fields=len(set(field)),estimate=point,lo=lo,hi=hi,weighted_detections=ws.sum(),projected_matches=point*ws.sum()))
    return pd.DataFrame(rows)

def run():
    key=pd.read_parquet(OUT/'review_key.parquet')
    d=key.merge(pd.read_csv(OUT/'image_test.csv'),validate='1:1')
    prob=d[d['sample']=='probability'].copy()
    prob['group']=prob.reason_set.map({v:k for k,v in SETS.items()}).fillna('Other geometry combinations')
    summary=estimates(prob,'group')
    summary=pd.concat([summary,estimates(prob.assign(group=np.where(prob.disposition=='analyzed','All analyzed','All excluded')),'group')])
    summary.to_csv(OUT/'detector_estimates.csv',index=False)
    cutoff=pd.read_parquet(OUT/'cutoff_key.parquet').merge(pd.read_csv(OUT/'cutoff_image_test.csv'),validate='1:1')
    estimates(cutoff,'size_bin').to_csv(OUT/'cutoff_estimates.csv',index=False)
    t=cutoff.assign(match=cutoff['matches_0.85'].eq(1)).groupby(['donor','size_bin']).match.mean().unstack()
    diff=(t['20–22']-t['18–20']).to_numpy()
    s=np.random.default_rng(20261202).choice(diff,(10000,len(diff))).mean(axis=1)
    (OUT/'cutoff_contrast.json').write_text(json.dumps(dict(equal_donor_difference=float(diff.mean()),lower=float(np.quantile(s,.025)),upper=float(np.quantile(s,.975)),donors=len(diff)),indent=2))
    asm=pd.read_parquet(REPO/'tmp/v27-terminal-replay/assignments.parquet')
    asm=asm[asm.destination=='Conflicting markers - excluded']
    records=[]
    for tag,g in asm.groupby('image'):
        ledger=pd.read_parquet(OUT/'ledger'/(tag+'.parquet'),columns=['disposition','v33_class','phenotype','tags'])
        m=g.set_index('object_id').join(ledger,validate='1:1')
        assert m.disposition.notna().all() and (m.disposition=='marker conflict').sum()==(ledger.disposition=='marker conflict').sum()
        records.append(m.reset_index().assign(donor=tag))
    markers=pd.concat(records)
    markers.to_parquet(OUT/'marker_conflict_detail.parquet',index=False)
    markers.groupby(['donor','disposition','rule']).size().rename('cells').to_csv(OUT/'conflict_rules.csv')
    paths=[RAW.parents[0]/f'uniform-20donor-{v}' for v in ['20261029-v19','20261112-v21']]+[DEV/v for v in ['uniform-20donor-20261120-v24-reviewed','uniform-20donor-v27-reviewed','uniform-20donor-v28-singles','uniform-20donor-v29-frozen']]
    stages=[]
    for path in paths:
        c=pd.read_csv(path/'census.csv')
        stages.append(c[['image','objects_detected','analysed']].assign(generation=path.name))
    pd.concat(stages).to_csv(OUT/'generation_census.csv',index=False)
if __name__=='__main__':run()
