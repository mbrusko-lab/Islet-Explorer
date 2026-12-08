"""Reopen both analytical atlases and each donor and object export against the audited final science."""
from concurrent.futures import ProcessPoolExecutor,ThreadPoolExecutor
from pathlib import Path
import os
import pandas as pd
from app_source_donors import ADAPTER, BASE, ROOT, SCI, STAGE, SHARDS, read, dump, digest, wait_file
import verify_source_closure as validation
import object_calls
from single_object_census import classify,summarize

def donor(tag):
    validation.OUT=ADAPTER
    validation.RETIREMENTS=ROOT
    validation.SCI=SCI
    validation.STAGE=STAGE
    validation.SUMMARY=SHARDS
    rec=validation.donor(tag)
    f=tag+'.parquet'
    cols=['assigned_core_uuid','phenotype','public_broad_class','subtype_status','edge_adjusted_physical_eligible','edge_adjusted_nucleus_eligible','qc_typing_eligible']
    # The census counts served objects: an object cut by the acquisition edge stays in the scientific tables uncounted.
    objects=pd.read_parquet(SCI/'objects'/f).drop(index=object_calls.edge_cut(tag))
    singles=classify(objects,pd.read_parquet(SCI/'memberships'/f),pd.read_parquet(SCI/'inventory'/f,columns=cols))
    published=pd.read_csv(STAGE/'endocrine_objects_by_donor.csv').set_index('case_id').loc[int(tag.split('_')[-1])]
    for k,n in summarize(singles).items():
        assert published[k]==n,(tag,k)
    rec['singles']=len(singles)
    dump(ROOT/'source-readback'/(tag+'.json'),rec)
    return rec

def stage_workbook():
    path=ROOT/'analysis/workbook_ready.json'
    wait_file(path)
    rec=read(path)
    files=rec['files']
    assert len(files)==8 and all(n.startswith('workbook_') and n.endswith('.csv') and n==Path(n).name for n in files)
    for name,wanted in {**files,path.name:digest(path)}.items():
        orig=path.parent/name
        assert digest(orig)==wanted
        dest=STAGE/name
        if not dest.exists():
            os.link(orig,dest)
        assert digest(dest)==wanted
    return rec

def main():
    with ThreadPoolExecutor(1) as thread:
        wb=thread.submit(stage_workbook)
        wait_file(STAGE/'uniform_release.json')
        manifest=read(STAGE/'uniform_release.json')
        proof=read(SCI/'final_state_verification.json')
        assert proof['pass'] and proof['typing_ready_sha256']==manifest['typing_ready_sha256']
        tags=sorted(read(ROOT/'typing/READY.json')['donors'])
        with ProcessPoolExecutor(8) as pool:
            records=list(pool.map(donor,tags))
        # The app serves the counted objects: an object cut by the acquisition edge stays in the scientific tables
        # (and in their cohort totals) uncounted.
        counted=object_calls.counted_totals()
        served=pd.concat([pd.read_parquet(SCI/'objects'/(t+'.parquet'),columns=['new_class','physical_core','physical_peri']).drop(index=object_calls.edge_cut(t)) for t in tags])
        banded=served.loc[served.new_class.ne('EndocrineSingle')]
        assert len(served)==counted['all_objects'] and len(banded)==counted['islets']+counted['clusters']
        assert len(records)==20 and sum(r['objects'] for r in records)==len(banded) and sum(r['singles'] for r in records)==counted['singles']
        assert sum(r['complete_core_peri_records'] for r in records)==int(banded.physical_core.sum()+banded.physical_peri.sum())
        rec=wb.result()
    assert rec['n_fitted']==manifest['eligible_pairs']
    dump(ROOT/'source_closure.json',{'pass':True,'typing_ready_sha256':digest(ROOT/'typing/READY.json'),'scientific_ready_sha256':digest(SCI/'READY.json'),
         'independent_final_state_sha256':digest(SCI/'final_state_verification.json'),
         'uniform_release_sha256':digest(STAGE/'uniform_release.json'),'workbook_ready_sha256':digest(STAGE/'workbook_ready.json'),
         'workbook_files':rec['files'],'active_h5ad_sha256':digest(STAGE/'islet_explorer.h5ad'),
         'trajectory_h5ad_sha256':digest(STAGE/'adata_ins_root.h5ad'),'graph_inputs_sha256':digest(STAGE/'barlow_islet_features.csv'),
         'donors':{t:digest(ROOT/'source-readback'/(t+'.json')) for t in tags}})
    print('Source acceptance passed across all donors and workbook files',flush=True)

if __name__=='__main__':main()
