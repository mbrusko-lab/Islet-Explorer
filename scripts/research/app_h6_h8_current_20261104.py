"""Current v2 geometry, spatial measurements, endocrine graphs and whole-tissue fields."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import argparse
import gzip
import hashlib
import json
import os
import numpy as np
import pandas as pd
import shapely
from shapely.geometry import shape
from scipy.spatial import cKDTree
from h6_permutation_measurements_20261026 import evaluate_graph

ROOT = Path(__file__).resolve().parents[2]
APP = ROOT/'data/development/uniform-20donor-20261102-component-app-v2'
AUD = ROOT/'output/component_candidate_build_20261102_v2/endocrine_object_audit'
OUT = ROOT/'output/app_hypotheses_20261104/h6_h8'
SHARED = OUT.parent/'shared'
DATA = OUT/'data'
BY = DATA/'by_donor'
PX = 0.3774
ENDO = ['Beta cell','Alpha cell','Delta cell','CHGA+ hormone-negative']
STATES = ['ND','Aab+','T1D']

def donor_ids():
    return sorted(int(path.stem) for path in (APP/'cell_types').glob('*.parquet'))

def tags():
    return {int(p.name.split('_')[1].split('.')[0]):p.name.split('.')[0] for p in (APP/'images').glob('*.tiff')}

def write_spec():
    spec = {'source':str(APP),'case_ids':donor_ids(),
            'H6':{'exposure':'Beta–Alpha/Delta observed fraction of all endocrine centroid pairs within 20 µm minus the mean of 1999 permutations of labels within that object. Per-object SHA256 seed plus 20261026. At least 10 endocrine cells, 2 Beta, 2 Alpha+Delta, and nonzero null variance.','cohort':'Complete core, 20 and 100 µm acquisition support per historical graph cohort.','outcome':'Beta cells per mm² of core, globally standardized.','covariates':['Beta fraction','Delta fraction','other endocrine fraction (Alpha reference)','log core area','log1p core+peri immune count','log1p core immune count']},
            'H7':{'exposure':'Fraction of accepted Nerve structure area in the tissue-supported 0–20 µm peri region within 20 µm of accepted Capillary geometry. Union overlaps and exclude all endocrine outlines. Undefined if no nerve area.','outcome':'log1p Beta cells per mm² core, globally standardized, retaining zero counts.','covariates':['peri Nerve area fraction','peri Capillary area fraction','log core area','log core perimeter','log1p nearby immune cell density'],'cohort':'Complete core and 20 µm neighborhood.','sensitivities':['10 and 5 µm accepted-geometry proximity','exact geometry overlap','historical per-image B3TUBB threshold nerve and GAP43-supported 20 µm proximity on current TIFFs and Capillary geometry']},
            'H6_H7_model':'Fixed slope by disease with all continuous predictors standardized within donors, correlated random intercept/slope by donor, independent covariance only if singular or nonconverged. If neither valid, full-rank donor regressions with positive residual degrees of freedom. Group comparison needs at least two estimable donors in each state. Pairwise and within-state BH families separate. Retain random-intercept-only supporting model if random slopes cannot be estimated.',
            'H8':{'primary':'200 µm tissue tiles, including zero-object tiles. Small Beta-bearing Cluster = 2–9 named endocrine core cells including ≥1 Beta. Count per valid tissue mm².','field_change':'Eligible extraendocrine cells with per-image accepted CK19 or panCK positivity, and SMA or VIM positivity, supply epithelial and stromal field counts per mm². ColIV is represented by geometry and does not enter the cell-positive field.','model':'Donor-specific linear regressions of standardized object density on within-donor standardized log1p immune, epithelial-marker-positive, stromal-marker-positive densities and log valid tile area. Adjust measurable missing-positive-state fraction when it varies. Compare independent immune-field coefficients across disease by Kruskal–Wallis; separate three-field and nine-pair BH families.','sensitivity':['100 and 400 µm grids','lower and upper membership bounds','whole-cell size','geometric area size']},'no_cross_donor_marker_intensity':True}
    (OUT/'protocol_before_fit.json').write_text(json.dumps(spec,indent=2)+'\n')

def geometry(case):
    path=APP/'gson'/f'{case:04d}.geojson.gz'
    with gzip.open(path,'rt') as f:
        features=json.load(f)['features']
    geom={k:[] for k in ['Tissue','Islet','EndocrineSingle','Capillary','Nerve']}
    records=[]
    for feat in features:
        p=feat['properties']; cl=p['classification']['name']
        if cl not in geom:continue
        g=shape(feat['geometry']);geom[cl].append(g)
        if cl in ['Islet','EndocrineSingle']:
            records.append({'case_id':case,'object_name':p['name'],'islet_id':f"{case}_{p['name']}",'object_class':p.get('object_class',cl),'geom_class':cl,'local_index':len(geom[cl])-1})
    for cl,items in geom.items():
        objects=shapely.transform(np.asarray(items,dtype=object),lambda a:a*PX)
        invalid=~shapely.is_valid(objects)
        if invalid.any():objects[invalid]=shapely.make_valid(objects[invalid])
        geom[cl]=objects
    geom['Tissue']=shapely.union_all(geom['Tissue'])
    records=pd.DataFrame(records)
    objects=np.asarray([geom[r.geom_class][r.local_index] for r in records.itertuples()],dtype=object)
    centers=shapely.centroid(objects)
    records['core_area_um2']=shapely.area(objects);records['core_perimeter_um']=shapely.length(objects)
    records['centroid_x_um']=shapely.get_x(centers);records['centroid_y_um']=shapely.get_y(centers)
    records['geometry_wkb']=shapely.to_wkb(objects);records['object_class']=np.where(records.geom_class=='EndocrineSingle','EndocrineSingle',records.object_class)
    records.to_parquet(BY/f'{case}_geometry.parquet',index=False)
    (BY/f'{case}_tissue.wkb').write_bytes(shapely.to_wkb(geom['Tissue']))
    return geom,records

def local_union(tree,geoms,region):
    idx=tree.query(region,predicate='intersects')
    if not len(idx):return shapely.GeometryCollection()
    return shapely.union_all(shapely.intersection(geoms[idx],region))

def structure_measurements(case):
    path=BY/f'{case}_neurovascular.parquet'
    if path.exists():return len(pd.read_parquet(path))
    geoms,records=geometry(case);tissue=geoms['Tissue']
    cores=np.concatenate([geoms['Islet'],geoms['EndocrineSingle']]);etree=shapely.STRtree(cores)
    nerves=geoms['Nerve'];vessels=geoms['Capillary'];ntree=shapely.STRtree(nerves);vtree=shapely.STRtree(vessels)
    output=[]
    for r in records[records.geom_class.eq('Islet')].itertuples():
        core=geoms['Islet'][r.local_index];outer=core.buffer(20)
        tile=shapely.box(*outer.bounds)
        in_tissue=shapely.intersection(tissue,tile)
        peri=outer.intersection(in_tissue).difference(local_union(etree,cores,outer))
        nr=local_union(ntree,nerves,peri);vg=local_union(vtree,vessels,core.buffer(41));vs=vg.intersection(peri)
        a=peri.area;n=nr.area
        result={'islet_id':r.islet_id,'case_id':case,'peri_assessed_area_um2':a,'nerve_area_um2':n,'cd31_area_um2':vs.area,'nerve_area_fraction':n/a if a>0 else np.nan,'cd31_area_fraction':vs.area/a if a>0 else np.nan,
                'nerve_vessel_overlap':nr.intersection(vg).area/n if n>0 else np.nan}
        for dist in [5,10,20]:
            result[f'nerve_near_cd31_{dist}um']=nr.intersection(vg.buffer(dist)).area/n if n>0 else np.nan
        output.append(result)
    pd.DataFrame(output).to_parquet(path,index=False)
    return len(output)

def binary_calls():
    cols=['case_id','cell_region','phenotype','Ki67_pos','CK19_pos','panCK_pos','SMA_pos','VIM_pos']
    groups={}
    for d in pd.read_csv(APP/'cell_distance.csv',usecols=cols,chunksize=250000):
        for case,v in d.groupby('case_id',sort=False):groups.setdefault(case,[]).append(v)
    for case,parts in groups.items():
        cells=pd.read_parquet(APP/'cell_types'/f'{case}.parquet');d=pd.concat(parts,ignore_index=True)
        assert len(d)==len(cells)
        for field in ('cell_region','phenotype','Ki67_pos'):assert d[field].equals(cells[field].astype(d[field].dtype)),(case,field)
        d.insert(0,'object_id',cells.object_id);d.to_parquet(BY/f'{case}_binary_calls.parquet',index=False)

def load_edge(case):
    p=SHARED/'edge/cells'/f'{case}.parquet'
    if not p.is_file():raise FileNotFoundError(p)
    return pd.read_parquet(p)

def build_graphs(case):
    source=pd.read_parquet(APP/'cell_types'/f'{case}.parquet')
    edge=load_edge(case)
    source=source[source.object_id.isin(edge.loc[edge.edge_analysis_eligible,'object_id'])]
    core=source[source.cell_region.eq('core')&source.phenotype.isin(ENDO)]
    rows=[];draws=[];nodes=[];edge_records=[]
    for name,d in core.groupby('islet_name'):
        d=d.sort_values('object_id').reset_index(drop=True);labels=pd.Categorical(d.phenotype,categories=ENDO).codes.astype(np.int8)
        if len(d)<10 or np.sum(labels==0)<2 or np.isin(labels,[1,2]).sum()<2:continue
        coords=d[['x_um','y_um']].to_numpy();edges=cKDTree(coords).query_pairs(20.,output_type='ndarray');oid=f'{case}_{name}'
        if not len(edges):continue
        result,null=evaluate_graph((oid,case,labels,edges))
        result.update(n_edges=len(edges),n_endocrine_nodes=len(d),n_beta_nodes=int((labels==0).sum()),n_alpha_nodes=int((labels==1).sum()),n_delta_nodes=int((labels==2).sum()))
        rows.append(result);draws.append(null);nodes.append(d[['object_id','phenotype','x_um','y_um']].assign(islet_id=oid))
        edge_records.append(pd.DataFrame({'islet_id':oid,'source_id':d.object_id.to_numpy()[edges[:,0]],'target_id':d.object_id.to_numpy()[edges[:,1]]}))
    pd.DataFrame(rows).to_parquet(BY/f'{case}_graphs.parquet',index=False)
    if rows:
        pd.concat(nodes).to_parquet(BY/f'{case}_graph_nodes.parquet',index=False)
        pd.concat(edge_records).to_parquet(BY/f'{case}_graph_edges.parquet',index=False)
        np.savez_compressed(BY/f'{case}_nulls.npz',islet_ids=np.array([r['islet_id']for r in rows]),draws=np.stack(draws))
    return len(rows)

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('stage',choices=['structure','states','graphs','spec']);parser.add_argument('--cases',type=int,nargs='*');parser.add_argument('--workers',type=int,default=2);args=parser.parse_args()
    BY.mkdir(parents=True,exist_ok=True)
    if args.stage=='spec':write_spec()
    elif args.stage=='states':binary_calls()
    else:
        cases=args.cases or donor_ids();fn=structure_measurements if args.stage=='structure' else build_graphs
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            for case,num in zip(cases,pool.map(fn,cases)):print(args.stage,case,num,flush=True)
