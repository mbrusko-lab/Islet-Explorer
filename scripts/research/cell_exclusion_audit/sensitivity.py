"""Recompute rule intersections, conditional physical densities and core/peri eligibility bounds."""
import gzip
import json
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
import shapely
from shapely.geometry import shape
from native import OUT, REPO, DEV
from ledger import RELEASE

ENDO=['Alpha cell','Beta cell','Delta cell','CHGA+ hormone-negative']
def analyze(row):
    tag,cid=row['image'],str(row['case_id'])
    d=pd.read_parquet(OUT/'ledger'/(tag+'.parquet'))
    a=d.disposition.eq('analyzed')
    q=d.qc_reasons
    native=pd.read_parquet(OUT/'margins'/(tag+'.parquet')).set_index('object_id').loc[d.index]
    r_margin=native.rectangle_margin_um.le(5)
    p_margin=native.min_vertex_to_padding_um.le(5)
    areas=d.area_um2
    floor_only=q.eq('cell_area_below_min')
    counts=[]
    unions=d.reason_set.value_counts()
    tokens=sorted(set(';'.join(q.unique()).split(';'))-{''})
    for rule in tokens+['marker conflict']:
        fired=d.reason_set.str.split(';').map(lambda s:rule in s)
        counts.append(dict(donor=tag,rule=rule,triggered=fired.sum(),sole=d.reason_set.eq(rule).sum(),original=len(d)))
    geofile=RELEASE/'gson'/(cid.zfill(4)+'.geojson.gz')
    with gzip.open(geofile) as f: features=json.load(f)['features']
    expanded={i['properties']['name'].removesuffix('_exp20um'):shape(i['geometry']) for i in features if i['properties'].get('classification',{}).get('name')=='IsletExpanded'}
    inventory=pd.read_csv(REPO/"output/v29-candidate/frozen/object_results.csv")
    inventory=inventory[inventory.case_id==int(cid)].set_index('combined_islet_id')
    keys=[v.split('_',1)[1] for v in inventory.index]
    assert set(keys)==set(expanded)
    idx={k:i for i,k in enumerate(keys)}
    core=d.islet_num.map(idx).fillna(-1).to_numpy(int)
    assert np.array_equal((core>=0)[a],d.loc[a,'cell_region'].eq('core'))
    pts=shapely.points(d[['x_um','y_um']].to_numpy()/0.3774)
    peri_obj,peri_cell=shapely.STRtree(pts).query([expanded[k] for k in keys],predicate='covers')
    outside=core[peri_cell]<0
    peri_obj,peri_cell=peri_obj[outside],peri_cell[outside]
    def membership(mask):
        selected=np.asarray(mask)
        return (np.bincount(core[(core>=0)&selected],minlength=len(keys)),
                np.bincount(peri_obj[selected[peri_cell]],minlength=len(keys)))
    basecore,baseperi=membership(a)
    endocrine,_=membership(d.phenotype.isin(ENDO))
    assert np.array_equal(basecore,inventory.total_cells_core),(tag,'core')
    assert np.array_equal(baseperi,inventory.total_cells_peri),(tag,'peri', np.abs(baseperi-inventory.total_cells_peri).sum())
    assert np.array_equal(endocrine,inventory.n_endocrine_core),(tag,'endocrine')
    scenarios={f'floor {t}':floor_only & (areas>=t) for t in [0,5,10,12,14,15,16,17,18,19,20]}
    for token in tokens:
        scenarios['waive '+token]=q.eq(token)
    scenarios.update({'include unresolved conflicts':d.disposition.eq('marker conflict'),
      'waive floor and filled nucleus':q.isin(['cell_area_below_min','nucleus_fills_cell','cell_area_below_min;nucleus_fills_cell'])})
    baseline=(endocrine>0)&(baseperi>0)
    scenarios_out=[]
    obj_out=[]
    composition=[]
    for scenario,g in scenarios.items():
        c,p=membership(g)
        low=(endocrine>0)&((baseperi+p)>0)
        high=((endocrine+c)>0)&((baseperi+p)>0)
        n=int(g.sum())
        scenarios_out.append(dict(donor=tag,scenario=scenario,added=n,baseline_cells=a.sum(),total_physical_if_usable=a.sum()+n,
          tissue_mm2=row['tissue_area_mm2'],density_change=n/row['tissue_area_mm2'],paired_baseline=baseline.sum(),
          additional_paired_if_new_cells_untyped=low.sum()-baseline.sum(),additional_paired_upper_bound=high.sum()-baseline.sum()))
        if scenario in ['floor 0','floor 15','include unresolved conflicts','waive floor and filled nucleus']:
            obj_out.extend(dict(donor=tag,object_name=key,scenario=scenario,base_core=bc,base_peri=bp,base_endocrine=ec,additional_core=x,additional_peri=y)
              for key,bc,bp,ec,x,y in zip(keys,basecore,baseperi,endocrine,c,p))
            for label,count in d.loc[a,'phenotype'].value_counts().items():
                composition.append(dict(donor=tag,scenario=scenario,phenotype=label,count=count,baseline_fraction=count/a.sum(),physical_fraction_if_all_added_untyped=count/(a.sum()+n)))
    m=[]
    for key,mask in {'within 5 µm of TIFF':r_margin,'within ~5 µm of black padding':p_margin,'padding screen beyond TIFF inset':p_margin&~r_margin,'whole image':np.ones(len(d),bool)}.items():
        for status in ['analyzed','marker conflict','geometry QC']:
            m.append(dict(donor=tag,zone=key,disposition=status,count=(mask&d.disposition.eq(status)).sum()))
    groups=d.groupby('reason_set').agg(n=('donor','size'),median_area_um2=('area_um2','median'),median_dapi=('cell_dapi','median')).reset_index().assign(donor=tag)
    return (pd.DataFrame(counts),groups,pd.DataFrame(scenarios_out),pd.DataFrame(obj_out),pd.DataFrame(composition),pd.DataFrame(m))

if __name__=='__main__':
    with ProcessPoolExecutor(4) as pool:
        rows=list(pool.map(analyze,pd.read_csv(RELEASE/'census.csv').to_dict('records')))
    for name,frames in zip(['rules','intersections','scenarios','objects','composition','margin_counts'],zip(*rows)):
        pd.concat(frames,ignore_index=True).to_csv(OUT/(name+'.csv'),index=False)
