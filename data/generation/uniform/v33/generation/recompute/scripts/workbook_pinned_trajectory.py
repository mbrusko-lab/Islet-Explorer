"""Run the served PAGA and diffusion trajectory in the pinned private app environment."""
import os,sys,json,hashlib
from pathlib import Path
from importlib.metadata import version
import numpy as np
import pandas as pd
from scipy import sparse

out=Path(os.environ.get('WORKBOOK_OUTPUT','/results'))
src=Path(os.environ['ISLET_DATA_ROOT'])/'barlow_islet_features.csv'
app=Path(os.environ.get('WORKBOOK_APP_PYTHON','/app-python'));sys.path.insert(0,str(app))
import paga_pseudotime as p

barlow=pd.read_csv(src);assert len(barlow)==int(os.environ['V33_OWNER_OBJECTS']) and barlow.qupath_object_id.is_unique and barlow.islet_id.is_unique
frozen=pd.read_csv('/inputs/retired_clusters.csv');assert not set(frozen.object_uuid)&set(barlow.qupath_object_id)
assert version('scanpy')=='1.12.3' and version('fa2-modified')=='0.4'
primary=p.compute_pseudotime(1,None);assert 'error' not in primary,primary.get('error')
layout=p.compute(1,None,age_weight=0);assert 'error' not in layout,layout.get('error');assert layout['layout_key']=='X_draw_graph_fa'
ctx=p._context(1,None);a=ctx['A'];sub=ctx['sub'];assert list(layout['islet_id'])==sub.islet_id.astype(str).to_list()
scores=np.asarray(layout['pseudotime']);assert np.isfinite(scores).all() and np.allclose(scores,primary['pseudotime']) and scores.min()>=0 and scores.max()<=1
programs,_=p.phenotype_inputs(sub);assert len(programs)==16
all_features,unscaled=p.trajectory_inputs(sub);expected=[n for n,col in zip(all_features,unscaled.T) if np.std(col)>0]
assert ctx['features']==expected and len(all_features)==64
x=pd.DataFrame({'islet_id':layout['islet_id'],'object_uuid':sub.qupath_object_id.to_numpy(),'pseudotime_raw':scores,'paga_cluster':layout['leiden'],'paga_x':layout['fa_1'],'paga_y':layout['fa_2'],'diffusion_profile':ctx['inv']})
x['pseudotime_rank']=(x.pseudotime_raw.rank(method='average')-0.5)/len(x)
for k in range(a.obsm['X_diffmap'].shape[1]):x[f'diffusion_{k}']=a.obsm['X_diffmap'][:,k][ctx['inv']]
x.to_csv(out/'paga_dpt_by_object.csv',index=False,float_format='%.17g')
co=a.uns['paga']['connectivities'].tocoo();categories=np.asarray(a.obs['leiden'].cat.categories,dtype=str)
edges=pd.DataFrame({'from_paga_cluster':categories[co.row],'to_paga_cluster':categories[co.col],'connectivity':co.data});edges[edges.from_paga_cluster.astype(int)<edges.to_paga_cluster.astype(int)].to_csv(out/'paga_edges.csv',index=False)
root=barlow.set_index('islet_id').loc[layout['root_islet_id']];assert root.donor_status=='ND' and x.set_index('islet_id').loc[layout['root_islet_id'],'pseudotime_raw']==0
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
rec=dict(objects=len(barlow),fitted=len(x),root_uuid=root.qupath_object_id,root_case=int(root.case_id),root_islet_id=layout['root_islet_id'],n_profiles=int(a.n_obs),n_without_inputs=int(layout['n_without_inputs']),n_features=len(ctx['features']),phenotype_programs=programs,excluded_constant_inputs=[n for n in all_features if n not in expected],features=ctx['features'],root_method=layout['root_method'],source_sha256=sha(src),app_python_sha256=sha(app/'paga_pseudotime.py'),fit_sha256=sha(out/'paga_dpt_by_object.csv'),paga_edges_sha256=sha(out/'paga_edges.csv'),layout=layout['layout_key'],n_neighbors=p.N_NEIGHBORS,feature_metric=p.METRIC,leiden_resolution=p.LEIDEN_RESOLUTION,software={k:version(k) for k in ('scanpy','fa2-modified','igraph','numpy','anndata','scipy')})
(out/'paga_ready.json').write_text(json.dumps(rec,indent=2)+'\n');print(json.dumps(rec),flush=True)
