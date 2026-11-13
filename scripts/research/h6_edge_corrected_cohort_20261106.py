"""Apply owner-approved H6 eligibility corrections to saved measurements only."""
from pathlib import Path
import hashlib
import json
from datetime import datetime, timezone
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'output/h6_edge_corrected_20261106'
SRC=ROOT/'output/app_hypotheses_20261104'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    for sub in ['data','audit','statistics','figures']:(OUT/sub).mkdir(parents=True,exist_ok=True)
    graph_path=SRC/'h6_h8/data/h6_graph_objects.parquet'
    old_path=SRC/'h6_h8/data/h6_model_cohort.csv'
    edge_path=SRC/'shared/edge/object_eligibility.csv'
    shared_path=SRC/'shared/objects.parquet'
    files=[graph_path,old_path,edge_path,shared_path,ROOT/'scripts/research/app_h6_h8_bind_current_20261104.py']
    files+=sorted((SRC/'shared/edge/audits').glob('*.json'))
    before={str(p.relative_to(ROOT)):sha(p) for p in files}
    spec={'created_utc':datetime.now(timezone.utc).isoformat(),
      'authorization':'Remove H6’s unnecessary 100-µm filter and correct the negligible 20-µm edge exclusion for 6563. Rerun H6 and show plots, statistics and T1D changes without rebuilding pipeline or Prism exports.',
      'scope':'H6 only, all 20 donors, Islets and EndocrineClusters kept separate',
      'new_eligibility':'core_complete AND (neighborhood_complete_20 OR missing_20um_area <= one_source_pixel_area) AND combined_spatially_informative',
      'tolerance':'One source-image pixel area at the coordinate calibration already used by the saved geometric measurements; uniformly applied before fitting across all donors and classes.',
      'removed_rule':'neighborhood_complete_100',
      'preserved':'All cell identities/counts, geometry, core-edge flags, graph thresholds, saved permutation references, adjacency values, covariates, model formulas and correction families.',
      'primary':'Within-donor β-cell density ~ combined excess adjacency (%) + log1p core+peri immune count; compare donor coefficients across disease groups.',
      'additional_analyses':'Existing unadjusted and alpha/delta companions, donor mean excess, matched-stratum companion, residual/HC3/influence checks; no new statistical methods.',
      'single_object_rule':'An eligible single object is included in descriptive summaries but cannot furnish the existing within-donor regression slope.',
      'if_then':'No biological branch assignments. Nonsignificance is not evidence that a meaningful effect has been excluded.',
      'Prism_exports':0,'source_hashes':before}
    (OUT/'analysis_specification_before_fit.json').write_text(json.dumps(spec,indent=2,ensure_ascii=False)+'\n')
    d=pd.read_parquet(graph_path)
    d['case_id']=d.case_id.astype(str)
    e=pd.read_csv(edge_path,dtype={'case_id':str})
    e['islet_id']=e.case_id+'_'+e.object_name
    edgecols=['neighborhood_requested_area_20_um2','neighborhood_observed_area_20_um2']
    assert d.islet_id.is_unique and e.islet_id.is_unique
    d=d.merge(e[['islet_id',*edgecols]],on='islet_id',validate='one_to_one',how='left')
    assert d[edgecols].notna().all().all()
    calibrations=[]
    for p in files[5:]:
        a=json.loads(p.read_text())
        calibrations.append({'case_id':str(a['case_id']),'pixel_um':a['pixel_um'],
            'pixel_area_um2':a['pixel_um']**2,'source_audit':str(p.relative_to(ROOT)),
            'ome_pixel_x_um':a.get('ome_calibration_um',{}).get('X'),
            'ome_pixel_y_um':a.get('ome_calibration_um',{}).get('Y')})
    calibration=pd.DataFrame(calibrations)
    assert len(calibration)==20 and calibration.case_id.is_unique
    d=d.merge(calibration[['case_id','pixel_um','pixel_area_um2']],on='case_id',validate='many_to_one')
    d['missing_20um_area_um2']=(d[edgecols[0]]-d[edgecols[1]]).clip(lower=0)
    d['missing_20um_area_percent']=100*d.missing_20um_area_um2/d[edgecols[0]]
    d['neighborhood_complete_20_with_pixel_tolerance']=d.neighborhood_complete_20 | d.missing_20um_area_um2.le(d.pixel_area_um2)
    d['previous_eligible']=d.eligible
    d['eligible_without_100um_filter']=d.core_complete & d.neighborhood_complete_20 & d.combined_spatially_informative
    d['eligible']=d.core_complete & d.neighborhood_complete_20_with_pixel_tolerance & d.combined_spatially_informative
    d['newly_included']=d.eligible & ~d.previous_eligible
    d['correction_reason']=np.select([d.newly_included & ~d.neighborhood_complete_20,d.newly_included],
        ['negligible_20um_shortfall_and_100um_requirement_removed','100um_requirement_removed'],default='unchanged')
    old=pd.read_csv(old_path,dtype={'case_id':str})
    assert set(old.islet_id)==set(d.loc[d.previous_eligible,'islet_id'])
    assert (d.previous_eligible<=d.eligible).all()
    new=d[d.eligible].copy()
    assert len(new)==817 and int(d.newly_included.sum())==51
    tol=d[d.eligible & ~d.neighborhood_complete_20]
    assert list(tol.islet_id)==['6563_Islet_49']
    assert set(d.loc[d.newly_included & d.donor_status.eq('T1D'),'islet_id'])=={'6520_Islet_1','6563_Islet_49'}
    modelcols=['beta_density_mm2','combined_excess','log_nearby_immune']
    assert np.isfinite(new[modelcols].to_numpy()).all()
    # Original values are carried through exactly, not regenerated/recalibrated.
    original=pd.read_parquet(graph_path).set_index('islet_id')
    protected=[c for c in original.columns if c not in ['eligible','case_id']]
    pd.testing.assert_frame_equal(d.set_index('islet_id')[protected].sort_index(),original[protected].sort_index(),check_dtype=True)
    d.to_parquet(OUT/'data/h6_graph_objects_eligibility_audit.parquet',index=False)
    new.to_csv(OUT/'data/h6_model_cohort.csv',index=False)
    new.to_parquet(OUT/'data/h6_model_cohort.parquet',index=False)
    d[d.newly_included].to_csv(OUT/'data/newly_included_objects.csv',index=False)
    calibration.to_csv(OUT/'audit/calibration.csv',index=False)
    counts=d.groupby(['case_id','donor_status','object_class'],observed=True).agg(
        saved_graph_objects=('islet_id','size'),previous_eligible=('previous_eligible','sum'),
        without_100um=('eligible_without_100um_filter','sum'),corrected_eligible=('eligible','sum'),
        newly_included=('newly_included','sum')).reset_index()
    counts.to_csv(OUT/'data/donor_eligibility_counts.csv',index=False)
    summary=counts.groupby(['donor_status','object_class'],observed=True).sum(numeric_only=True).reset_index()
    summary.to_csv(OUT/'data/group_eligibility_counts.csv',index=False)
    after={str(p.relative_to(ROOT)):sha(p) for p in files}
    assert before==after
    receipt={'status':'passed','saved_graph_objects':len(d),'previous_cohort':len(old),'corrected_cohort':len(new),
             'new_objects':51,'100um_only_additions':50,'20um_tolerance_additions':1,
             'protected_original_columns_identical':True,'source_files_unchanged':True,
             'models_run':0,'pipeline_rebuilt':False,'Prism_exports':0,'source_hashes':after}
    (OUT/'audit/cohort_validation.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(summary.to_string(index=False))

if __name__=='__main__':main()
