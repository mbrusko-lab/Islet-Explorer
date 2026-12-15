"""Rebuild the composition graph for four additional seeds and each omitted biological donor."""
import os
for env in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS','VECLIB_MAXIMUM_THREADS','BLIS_NUM_THREADS','ARROW_NUM_THREADS'):
    os.environ[env]='1'
from pathlib import Path
from hashlib import sha256
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp
import argparse,json,sys,time
import anndata as ad
import pandas as pd
import numpy as np
from sklearn.metrics import adjusted_rand_score

import roots;ROOT=roots.RUN;OUT=ROOT/'analysis';WORK=OUT/'composition-fits';WORK.mkdir(parents=True,exist_ok=True)
import object_calls
RES=(0.3,0.5,0.8,1.0)
SOURCE=ROOT/'analysis-source/islet_explorer.h5ad'
PRODUCER=ROOT/'app-source/data/generation'
if not PRODUCER.is_dir():
    PRODUCER=ROOT/'app-source/scripts'
sys.path.insert(0,str(PRODUCER))
from build_protein_embedding import cluster_graph

def prepare():
    a=ad.read_h5ad(SOURCE);o=a.obs; source_order=list(a.uns['endocrine_labels']);assert set(source_order)=={'Alpha cell','Beta cell','Delta cell','CHGA+ hormone-negative'} and len(source_order)==4
    cnt=np.asarray(a.obsm['phenotype_counts'],float)[:,[list(a.uns['phenotype_names']).index(k) for k in source_order]]
    fit=(o.total_cells_core>=1)&(o.total_cells_peri>0)&o.core_complete.eq(True)&(cnt.sum(axis=1)>0)
    assert o.shape[0]==object_calls.counted_owners() and o.qupath_object_id.is_unique and fit.equals(o.in_composition_embedding.astype(bool))
    assert set(o.qupath_object_id).isdisjoint(pd.read_csv(ROOT/'retired_clusters.csv').object_uuid)
    assert {'Islet','EndocrineCluster'}==set(o.object_class)
    shares=cnt[fit]/cnt[fit].sum(axis=1)[:,None];assert np.allclose(shares.sum(axis=1),1.)
    ref=o.loc[fit,['qupath_object_id','imageid','object_class','leiden_umap_1','leiden_umap_2']+[f'leiden_{r}' for r in RES]].copy().reset_index(drop=True).rename(columns={'qupath_object_id':'object_uuid','imageid':'case_id','leiden_umap_1':'umap1','leiden_umap_2':'umap2'})
    ref['case_id']=ref.case_id.astype(str).astype(int).astype(str)
    for col,axis in zip(source_order,shares.T):ref[col]=axis
    ref.to_parquet(WORK/'reference.parquet',index=False)
    np.savez(WORK/'input.npz',shares=shares,donor=ref.case_id.astype(str).to_numpy(dtype='U'),uuid=ref.object_uuid.astype(str).to_numpy(dtype='U'))
    return ref

def perturb(job):
    kind,value=job;s=int(value) if kind=='seed' else 0
    prefix=f'{kind}-{value}';fi=WORK/'input.npz'
    with np.load(fi) as n:
        select=(n['donor']!=str(value)) if kind=='donor_omission' else np.ones(len(n['donor']),dtype=bool)
        x=n['shares'][select,:];uids=n['uuid'][select]
    std=x.std(axis=0);scaled=(x[:,std>0]-x.mean(axis=0)[std>0])/std[std>0]
    graph=cluster_graph(scaled,seed=s,with_umap=False)
    labels=pd.DataFrame({'object_uuid':uids})
    for r in RES:labels[f'leiden_{r}']=graph.obs[f'leiden_{r}'].astype(str).to_numpy()
    dst=WORK/(prefix+'.parquet');tmp=dst.with_suffix('.tmp');labels.to_parquet(tmp,index=False);tmp.replace(dst)
    return prefix

def run(workers):
    # Barlow and atlas sources use the same sorted 20-donor object order. The four
    # integer count columns are available immediately; verify them against AnnData
    # before accepting any perturbation or the selected resolution.
    frame=pd.read_csv(ROOT/'analysis-source/barlow_islet_features.csv');assert len(frame)==object_calls.counted_owners() and frame.qupath_object_id.is_unique
    columns=['n_core_'+s for s in ('Alpha cell','Beta cell','Delta cell','CHGA+ hormone-negative')]
    used=frame.loc[frame.eligible_pair_current].copy();v=used[columns].to_numpy(float);early_shares=v/v.sum(axis=1)[:,None];early_ids=used.qupath_object_id.astype(str).to_numpy(dtype='U');early_donors=used.case_id.astype(str).to_numpy(dtype='U')
    np.savez(WORK/'input.npz',shares=early_shares,donor=early_donors,uuid=early_ids)
    donors=sorted(set(early_donors.tolist()),key=int);assert len(donors)==20
    jobs=[('seed',s) for s in range(5)]+[('donor_omission',d) for d in donors]
    with ProcessPoolExecutor(max_workers=workers,mp_context=mp.get_context('spawn')) as pool:
        for done in pool.map(perturb,jobs):print('Rebuilt',done,flush=True)
    while not SOURCE.exists():time.sleep(2)
    ref=prepare();np.testing.assert_array_equal(ref.object_uuid,early_ids);np.testing.assert_array_equal(ref.case_id,early_donors);np.testing.assert_array_equal(ref.iloc[:,-4:].to_numpy(),early_shares)
    metrics=[];support=[]
    for r in RES:
        field=f'leiden_{r}';full=ref.set_index('object_uuid')[field].astype(str);full_counts=ref.groupby([field,'case_id'],observed=True).size().unstack(fill_value=0)
        for cluster,c in full_counts.iterrows():support.append(dict(resolution=r,leiden_cluster=cluster,n_objects=int(c.sum()),n_donors=int((c>0).sum()),largest_donor_share=c.max()/c.sum(),donors='|'.join(c.index[c>0])))
        for kind,value in jobs:
            z=pd.read_parquet(WORK/f'{kind}-{value}.parquet').set_index('object_uuid')[field].astype(str);assert z.index.is_unique
            ari=adjusted_rand_score(full.loc[z.index],z)
            if kind=='seed' and value==0:assert ari==1.,f'Canonical seed primary disagrees at {r}: ARI={ari}'
            if kind=='donor_omission':assert len(z)==sum(ref.case_id!=value)
            metrics.append(dict(resolution=r,perturbation=kind,replicate=str(value),ari=ari,n_shared=len(z),n_clusters=z.nunique()))
    metrics=pd.DataFrame(metrics);support=pd.DataFrame(support);selection=[]
    for r,m in metrics.groupby('resolution'):
        seeds=m[(m.perturbation=='seed')&(m.replicate!='0')];donor=m[m.perturbation=='donor_omission'];s=support[support.resolution==r]
        score=(seeds.ari.median()+donor.ari.median())/2
        selection.append(dict(resolution=r,median_seed_ari=seeds.ari.median(),median_donor_omission_ari=donor.ari.median(),minimum_seed_ari=seeds.ari.min(),minimum_donor_omission_ari=donor.ari.min(),n_clusters=len(s),n_multidonor_clusters=int((s.n_donors>=2).sum()),minimum_cluster_donor_support=int(s.n_donors.min()),stability_score=score))
    diag=pd.DataFrame(selection);qual=diag[diag.n_multidonor_clusters>=2];assert len(qual)
    chosen=float(qual.loc[np.isclose(qual.stability_score,qual.stability_score.max(),rtol=0,atol=1e-12),'resolution'].min())
    for df in (metrics,support,diag):df['selected']=df.resolution==chosen
    diag.to_csv(OUT/'leiden_resolution_summary.csv',index=False);support.to_csv(OUT/'leiden_cluster_support.csv',index=False);metrics.to_csv(OUT/'workbook_leiden_stability.csv',index=False)
    (OUT/'leiden_ready.json').write_text(json.dumps(dict(selected_resolution=chosen,score='Equal weight to median ARI across seeds 1–4 and median ARI across 20 donor omissions. At least two clusters observed in at least two donors each. Lower resolution in a tie.',source_sha256=sha256(SOURCE.read_bytes()).hexdigest(),shared_objects=len(ref),workers=workers,features=list(ref.columns[-4:]),seed=0,minimum_intra_cells=1,n_neighbors=30,software=__import__('importlib.metadata').metadata.version('scanpy'),phenotype_uuid_reference=str(WORK/'reference.parquet')),indent=2)+'\n')
    print(diag.to_string(index=False),flush=True)
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--workers',type=int,default=4);args=ap.parse_args();run(args.workers)
