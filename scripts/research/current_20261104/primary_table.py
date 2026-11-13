"""Collect current model tests and apply the specified ten-test BH adjustment."""
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[3]
OUT=ROOT/"output/app_hypotheses_20261104"
MEASURES={
    "H1":"Core immune fraction and core β-cell density",
    "H2":"Nonvascular ColIV coverage and core immune density",
    "H3":"Near-crossing minus reference immune density",
    "H4":"LGALS3+ macrophage share and core β-cell density",
    "H5":"Endocrine objects with at least one β cell",
    "H6":"Excess endocrine adjacency and core β-cell density",
    "H7":"Nerve–capillary proximity and core β-cell density",
    "H8":"Immune field and small β-bearing Cluster density",
    "H9":"ColIV association in the shared β-density range",
    "H10":"Fixed spatial score in the C-peptide model",
}
def collect():
    components=[]
    for part in ["h1_h4","h5","h6_h8","h9_h10"]:
        path=OUT/part/"primary_comparisons.csv"
        if not path.exists():path=path.with_name("primary_tests.csv")
        d=pd.read_csv(path)
        d["source"]=str(path.relative_to(OUT))
        components.append(d)
    d=pd.concat(components,ignore_index=True).set_index("hypothesis").loc[list(MEASURES)].reset_index()
    assert len(d)==10
    valid=d.p_value.dropna().sort_values();assert valid.between(0,1).all()
    adj=np.minimum.accumulate((valid.to_numpy()*10/np.arange(1,len(valid)+1))[::-1])[::-1]
    d["p_bh_ten_slots"]=np.nan;d.loc[valid.index,"p_bh_ten_slots"]=np.minimum(1,adj)
    d["measures"]=d.hypothesis.map(MEASURES)
    d["observation_unit"]=d.hypothesis.map(lambda h:"200 µm tissue tiles" if h=="H8" else "clinical donors" if h=="H10" else "endocrine objects")
    d.to_csv(OUT/"primary_statistics.csv",index=False)
    return d
if __name__=="__main__":print(collect()[["hypothesis","n_donors","n_objects","p_value","p_bh_ten_slots"]].to_string(index=False))
