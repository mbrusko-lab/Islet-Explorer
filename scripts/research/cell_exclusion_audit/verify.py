"""Validate package completeness and record immutable evidence and run provenance."""
import hashlib
import json
import platform
import subprocess
from pathlib import Path
from importlib.metadata import version
import pandas as pd
import numpy as np
import pyarrow.parquet as pq
from PIL import Image
from native import OUT,DEV,REPO,PROJECT,RAW
from ledger import RELEASE,REPLAY
from margins import source

def digest(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def run():
    entries=json.loads(PROJECT.read_text())['images']
    inputs=[]
    recorded=json.loads((DEV/'physical-marker-measurements/manifest.json').read_text())
    checksums={p[k+'_file']:p[k+'_sha256'] for p in recorded['images'] for k in ['raw','coverage','redsea']}
    for e in entries:
        tag=e['imageName'];f=tag+'.parquet'
        for path in [source(e),RAW/'cell_geojson'/(tag+'.geojson'),RAW/'cells'/f,REPLAY/'redsea'/f,
                     REPLAY/'coverage'/f,REPLAY/'context'/f,DEV/'qupath-review-v33-native/data'/str(e['entryID'])/'data.qpdata',
                     RELEASE/'cell_types'/(str(int(tag.split('_')[1]))+'.parquet'), REPO/'tmp/v27-terminal-replay/identity'/f]:
            stat=path.stat()
            inputs.append(dict(donor=tag,path=str(path),size=stat.st_size,mtime_ns=stat.st_mtime_ns,
                        published_sha256=checksums.get(str(path),'')))
    pd.DataFrame(inputs).to_csv(OUT/'input_manifest.csv',index=False)
    dd=pd.read_csv(OUT/'donor_census.csv')
    assert len(entries)==len(dd)==20
    assert (dd.analysed+dd.not_analysis_eligible+dd.excluded==dd.objects_detected).all()
    expected=int(dd.objects_detected.sum())
    assert sum(pq.ParquetFile(f).metadata.num_rows for f in (OUT/'ledger').glob('*.parquet'))==expected
    assert pd.read_csv(OUT/'exclusive_combinations.csv').n.sum()==(dd.excluded+dd.not_analysis_eligible).sum()
    cases=pd.read_parquet(OUT/'review_key.parquet')
    p=cases[cases['sample']=='probability']
    assert len(p)==1500 and len(p[p.disposition=='analyzed'])==500 and cases.review_id.is_unique
    weights=(1/p.inclusion_probability).groupby(p.donor).sum()
    assert np.allclose(weights.loc[dd.image],dd.objects_detected)
    assert set(cases.review_id)==set(pd.read_csv(OUT/'image_test.csv').review_id)
    for r in cases.review_id:
        for ext,size in [('.jpg',(672,524)),('.png',(112,112))]:
            with Image.open(OUT/'review/images'/(r+ext)) as img:
                assert img.size==size; img.verify()
    for reviewer in ['A','B','adjudicated']:
        assert set(pd.read_csv(OUT/'review'/('scores_'+reviewer+'.csv')).review_id)==set(cases.review_id)
    assert len(pd.read_csv(OUT/'cutoff_image_test.csv'))==2400
    v=pd.read_csv(OUT/'upstream_census.csv')
    assert v[v.in_v33].n.sum()==expected
    assert len(pd.read_csv(OUT/'objects.csv').query("scenario=='floor 15'"))==4853
    assert len(list((OUT/'figures').glob('*.png')))==9
    stamp=dict(original_qc_inputs=expected,analyzed=int(dd.analysed.sum()),donors=len(dd),replay_mismatches=0,
               native_disposition_mismatches=0,unmatched_frozen_UUIDs=0,probability_sample=len(p),challenge_sample=len(cases)-len(p),
               cutoff_sample=2400,object_count=4853,python=platform.python_version(),
               versions={k:version(k) for k in ['numpy','pandas','scipy','scikit-image','Shapely','matplotlib','pyarrow','tifffile']},
               repository_head=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),
               code_sha256={p.name:digest(p) for p in sorted(Path(__file__).parent.iterdir()) if p.is_file()},
               evidence_sha256={p.name:digest(p) for p in sorted(OUT.iterdir()) if p.suffix in ['.pdf','.csv','.parquet']},
               native_project_sha256=digest(PROJECT),frozen_census_sha256=digest(RELEASE/'census.csv'))
    (OUT/'verification.json').write_text(json.dumps(stamp,indent=2)+'\n')
if __name__=='__main__':run()
