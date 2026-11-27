from pathlib import Path
import sys

import anndata as ad
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'uniform'))
from package_trajectory_h5ad import package


def test_legacy_projection_preserves_labs_and_removes_single(tmp_path):
    names = ['7_Cluster_1','8_Islet_1','8_Single_2','unresolved']
    source = ad.AnnData(np.ones((4,1)),obs=pd.DataFrame(
        {'islet_id':names,'GADA':[1]*4,'legacy_donation_note':['text']*4,
         'C_peptide_ng_mL':['<0.02','','',''], 'HbA1c_percent':[0.,5.8,0.,0.]},index=names))
    source.uns['groovy_comp_AAb_GADA'] = np.ones(4)
    source.write_h5ad(tmp_path/'old.h5ad')
    package(tmp_path/'old.h5ad',tmp_path/'candidate.h5ad')
    final = ad.read_h5ad(tmp_path/'candidate.h5ad')
    assert final.obs_names.tolist()==names[:2]
    assert final.obs.object_class.tolist()==['EndocrineCluster','Islet']
    assert final.obs.C_peptide_censored.tolist()==[True,False]
    assert final.obs.C_peptide_ng_mL.iloc[0]==.02 and np.isnan(final.obs.C_peptide_ng_mL.iloc[1])
    assert np.isnan(final.obs.HbA1c_percent.iloc[0]) and final.obs.HbA1c_percent.iloc[1]==5.8
    assert not {'GADA','legacy_donation_note'}.intersection(final.obs)
    assert 'groovy_comp_AAb_GADA' not in final.uns
