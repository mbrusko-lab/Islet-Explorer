"""Balanced local comparison of ordinary-nucleus detections across the legacy size cutoff."""
import hashlib
import numpy as np
import pandas as pd
from concurrent.futures import ProcessPoolExecutor
from native import OUT,PROJECT
from image_test import run
import json

if __name__=='__main__':
    rows=[]
    for path in sorted((OUT/'ledger').glob('*.parquet')):
        d=pd.read_parquet(path,columns=['donor','reason_set','area_um2','disposition','field_250um','qc_analysis_eligible','qc_reasons'])
        for j,(lo,hi) in enumerate([(12,16),(16,18),(18,20),(20,22),(22,24),(24,28)]):
            ok=d.area_um2.between(lo,hi,inclusive='left') & (d.qc_analysis_eligible|d.qc_reasons.eq('cell_area_below_min'))
            pool=d[ok]
            pick=pool.sample(20,random_state=20261202+int(path.stem.split('_')[1])+j).copy()
            pick['inclusion_probability']=20/len(pool)
            pick['size_bin']=f'{lo}–{hi}'
            pick['review_id']=[hashlib.sha256(('cutoff'+path.stem+i).encode()).hexdigest()[:14] for i in pick.index]
            rows.append(pick.reset_index())
    pd.concat(rows).to_parquet(OUT/'cutoff_key.parquet',index=False)
    with ProcessPoolExecutor(4) as pool:
        result=pd.concat(pool.map(run,[(entry,'cutoff_key.parquet') for entry in json.loads(PROJECT.read_text())['images']]))
    result.to_csv(OUT/'cutoff_image_test.csv',index=False)
