"""Audit saved acquisition support without rebuilding geometry or cell data."""
from pathlib import Path
from datetime import datetime, timezone
import hashlib,json
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[2]
SRC=ROOT/'output/app_hypotheses_20261104/shared'
OUT=ROOT/'output/hypotheses_filter_corrected_20261106'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    for p in ['shared','audit','statistics','figures']:(OUT/p).mkdir(parents=True,exist_ok=True)
    paths=[SRC/'objects.parquet',SRC/'edge/object_eligibility.csv',*sorted((SRC/'edge/audits').glob('*.json'))]
    hashes={str(p.relative_to(ROOT)):sha(p) for p in paths}
    spec={'created_utc':datetime.now(timezone.utc).isoformat(),
      'authorization':'Check the other hypotheses for unnecessary filters or negligible edge exclusions, correct them, and rerun affected analyses. Show plots/statistical changes without rebuilding the pipeline or creating Prism exports.',
      'scope':'H1-H5 and H7-H10 filter audit; corrected H6 carried forward unchanged',
      'shared_geometric_correction':'For a used 20, 100 or 250 µm neighborhood, accept at most one source-coordinate pixel area of acquisition shortfall; use the same calibrated rule for every donor and physical class.',
      'core_rule':'Preserve source core-completeness/ancestry/member-cell flags; no relaxation of substantive core damage flags.',
      'model_scope':'Remove only unused restrictions. Retain explicitly approved target populations, actual mathematical denominators, necessary measurements, clinical/censor rules, model estimability and relevant shared-range conditions.',
      'preserved':'All cell identities, positions, polygons, counts, measured areas, saved graph/image/field values, app pseudotime, neighborhoods, clusters and prior outputs.',
      'restoration':'If a saved regional density is NaN solely because negligible acquisition shortfall failed the old support flag, expose count*1e6/area from already saved counts and areas; preserve original value in a separate audit column.',
      'methods':'Existing ordinary/rank/HC3/regression/prediction methods and correction families; no outcome-selected filters or biological branch assignments.',
      'Prism_exports':0,'pipeline_rebuilt':False,'source_hashes':hashes}
    (OUT/'analysis_specification_before_fit.json').write_text(json.dumps(spec,indent=2,ensure_ascii=False)+'\n')
    e=pd.read_csv(paths[1],dtype={'case_id':str})
    e['islet_id']=e.case_id+'_'+e.object_name
    assert len(e)==10080 and e.islet_id.is_unique
    cal=[]
    for p in paths[2:]:
        x=json.loads(p.read_text());cal.append({'case_id':str(x['case_id']),'pixel_um':x['pixel_um'],'pixel_area_um2':x['pixel_um']**2})
    c=pd.DataFrame(cal);assert len(c)==20 and c.case_id.is_unique
    e=e.merge(c,on='case_id',validate='many_to_one')
    for r in [20,100,250]:
        col=f'neighborhood_complete_{r}'
        e[f'missing_{r}um_area_um2']=(e[f'neighborhood_requested_area_{r}_um2']-e[f'neighborhood_observed_area_{r}_um2']).clip(lower=0)
        e[f'missing_{r}um_area_percent']=100*e[f'missing_{r}um_area_um2']/e[f'neighborhood_requested_area_{r}_um2']
        e[col+'_corrected']=e[col] | e[f'missing_{r}um_area_um2'].le(e.pixel_area_um2)
        e[f'negligible_{r}um_shortfall_restored']=~e[col] & e[col+'_corrected']
    d=pd.read_parquet(paths[0]);d.case_id=d.case_id.astype(str)
    newcols=[c for c in e if c not in d and c not in ['object_id','image']]
    d=d.merge(e[['islet_id',*newcols]],on='islet_id',how='left',validate='one_to_one')
    restorations=[]
    for lo,hi in [(20,100),(100,250)]:
        density=f'immune_density_field{lo}_{hi}_mm2';area=f'field{lo}_{hi}_area_um2';count=f'n_immune_field{lo}_{hi}'
        d[density+'_original']=d[density]
        restore=d[f'neighborhood_complete_{hi}_corrected'] & ~d[f'neighborhood_complete_{hi}'] & d[density].isna() & d[area].gt(0)
        d.loc[restore,density]=d.loc[restore,count]*1e6/d.loc[restore,area]
        for _,row in d.loc[restore].iterrows():restorations.append({'islet_id':row.islet_id,'variable':density,'count':row[count],'area_um2':row[area],'restored_density':row[density]})
    d.to_parquet(OUT/'shared/objects.parquet',index=False)
    e.to_parquet(OUT/'shared/edge_support.parquet',index=False)
    e.to_csv(OUT/'shared/edge_support.csv',index=False)
    c.to_csv(OUT/'audit/pixel_calibration.csv',index=False)
    pd.DataFrame(restorations).to_csv(OUT/'audit/restored_saved_count_area_densities.csv',index=False)
    e[e[[f'negligible_{r}um_shortfall_restored' for r in [20,100,250]]].any(axis=1)].to_csv(OUT/'audit/all_negligible_support_corrections.csv',index=False)
    assert hashes=={str(p.relative_to(ROOT)):sha(p) for p in paths}
    result={'status':'passed','paired_objects':len(d),'full_geometry_objects':len(e),'source_files_unchanged':True,'source_hashes':hashes,
      'changed_core_flags':0,'density_values_restored_from_saved_counts_and_areas':len(restorations),
      'pixel_area_um2':sorted(e.pixel_area_um2.unique().tolist()),'negligible_corrections':{str(r):int((e.core_complete&e[f'negligible_{r}um_shortfall_restored']).sum()) for r in [20,100,250]},
      'models_fitted':0,'pipeline_rebuilt':False,'Prism_exports':0}
    (OUT/'audit/shared_validation.json').write_text(json.dumps(result,indent=2)+'\n')
    print({k:v for k,v in result.items() if k!='source_hashes'})

if __name__=='__main__':main()
