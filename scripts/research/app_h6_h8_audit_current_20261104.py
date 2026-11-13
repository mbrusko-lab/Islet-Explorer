"""Verify current source bindings, cohort reconciliation, model diagnostics and deliverables."""
from pathlib import Path
from datetime import datetime,timezone
import hashlib,json
import numpy as np
import pandas as pd
from app_h6_h8_current_20261104 import APP,OUT,BY,DATA,ROOT,SHARED,donor_ids

def digest(path):
    with path.open('rb') as src:return hashlib.file_digest(src,'sha256').hexdigest()

def main():
    primary=pd.read_csv(OUT/'primary_tests.csv');six=pd.read_csv(DATA/'h6_model_cohort.csv');seven=pd.read_parquet(DATA/'h7_geometry_objects.parquet');census=pd.read_parquet(DATA/'h8_full_object_census.parquet');tiles=pd.read_parquet(DATA/'h8_all_tissue_tiles.parquet')
    se=seven[seven.eligible&seven.nerve_near_cd31_20um.notna()];t=tiles[tiles.grid_um.eq(200)]
    assert six.islet_id.is_unique and se.islet_id.is_unique and census.islet_id.is_unique and tiles.tile_id.is_unique
    assert np.allclose(six.excess_percentage_points,100*(six.combined_observed-six.combined_null_mean))
    assert np.allclose(se.beta_density_mm2,1e6*se.n_beta_core/se.core_area_um2)
    assert np.allclose(se.log1p_beta_density,np.log1p(se.beta_density_mm2))
    assert np.allclose(t.small_beta_cluster_observed_density_mm2,1e6*t.small_beta_cluster_observed/t.valid_area_um2)
    assert int(t.small_beta_cluster_observed.sum())==int(census.loc[census.density_eligible,'small_beta_cluster_observed'].sum())
    assert t.eligible_objects.sum()==census.density_eligible.sum()
    assert int(t.nonembedded_objects.sum())==int((census.density_eligible&~census.in_composition_embedding).sum())
    for field in ('nerve_near_cd31_20um','nerve_area_fraction','cd31_area_fraction'):
        assert se[field].between(-1e-10,1+1e-10).all()
    assert set(primary.hypothesis)=={'H6','H7','H8'}
    statrows=primary.set_index('hypothesis');assert int(statrows.loc['H6','n_objects'])==len(six) and int(statrows.loc['H7','n_objects'])==len(se) and int(statrows.loc['H8','n_objects'])==len(t)
    convergence={}
    for h in ['H6','H7']:
        diagnostics=json.loads((OUT/'models'/f'{h}_diagnostics.json').read_text());convergence[h]={name:{k:rec[k] for k in ['singular','optimizer','messages','warnings']} for name,rec in diagnostics.items()}
    names=['protocol_before_fit.json','primary_tests.csv'];sources=[APP/'uniform_release.json',APP/'cell_distance.csv',APP/'endocrine_object_audit.json',SHARED/'objects.parquet',SHARED/'edge/edge_manifest.json',ROOT/'output/component_candidate_build_20261102_v2/endocrine_object_audit/single_associations.csv']
    sources += sorted((APP/'cell_types').glob('*.parquet'))+sorted((APP/'gson').glob('*.geojson.gz'))+sorted((ROOT/'scripts/research').glob('app_h*current_20261104.*'))
    provenance={str(p.relative_to(ROOT)):digest(p) for p in sources}
    (OUT/'source_sha256.json').write_text(json.dumps(provenance,indent=2)+'\n')
    manifest=json.loads((OUT/'figure_manifest.json').read_text());files={}
    for r in manifest['figures']:
        for fname in [r['png'],r['pdf'],r['svg'],r['legend'],*r['data_csv']]:
            p=Path(fname);assert p.exists() and p.stat().st_size>0,p;files[str(p.relative_to(ROOT))]=digest(p)
    spec=OUT/'protocol_before_fit.json';fit=min(p.stat().st_mtime for p in (OUT/'models').glob('*.rds'));assert spec.stat().st_mtime<fit
    audit={'source_build':APP.name,'protocol_mtime_utc':datetime.fromtimestamp(spec.stat().st_mtime,timezone.utc).isoformat(),'first_fit_mtime_utc':datetime.fromtimestamp(fit,timezone.utc).isoformat(),'H6_permutations_per_object':1999,'H6_graphs_before_eligibility':sum(len(pd.read_parquet(p)) for p in BY.glob('*_graphs.parquet')),'H6_eligible':len(six),'H6_donors':six.case_id.nunique(),'H7_eligible':len(se),'H7_zero_beta':int(se.n_beta_core.eq(0).sum()),'H7_donors':se.case_id.nunique(),'H7_image_companions_donors':len(list(BY.glob('*_historical_image.parquet'))),'H8_positive_area_200um_tiles':len(t),'H8_zero_object_tiles':int(t.all_geometric_objects.eq(0).sum()),'H8_zero_endpoint_tiles':int(t.small_beta_cluster_observed.eq(0).sum()),'H8_geometric_census':len(census),'H8_eligible_objects':int(census.density_eligible.sum()),'H8_nonembedded_eligible_objects':int((census.density_eligible&~census.in_composition_embedding).sum()),'H8_target_objects':int(t.small_beta_cluster_observed.sum()),'H8_extraendocrine_marker_missing_cell_events_in_200um_grid':int(t.field_marker_missing_cells.sum()),'H8_fields':'CK19 or panCK and SMA or VIM accepted per-image binary states, counted in extraendocrine cells','R_model_diagnostics':convergence,'figures':len(manifest['figures']),'all_figure_files_and_exact_tables_present':True,'cross_donor_marker_intensity_used':False}
    raw_counts={}
    for code, expected in [('h6',len(six)),('h7',len(se)),('h8',len(t))]:
        points=pd.read_csv(DATA/f'{code}_raw_scatter_observations.csv');donors=pd.read_csv(DATA/f'{code}_raw_scatter_donors.csv');overlap=pd.read_csv(DATA/f'{code}_raw_scatter_overlap.csv')
        assert len(points)==expected and int(donors.n_observations.sum())==expected
        if code=='h8':
            assert np.allclose(points.x,points.immune_cells*1e6/points.valid_area_um2) and np.allclose(points.y,points.small_beta_cluster_observed*1e6/points.valid_area_um2)
            assert np.allclose(donors.x,donors.immune_cells*1e6/donors.valid_area_um2) and np.allclose(donors.y,donors.target_clusters*1e6/donors.valid_area_um2)
        else:
            means=points.groupby('case_id')[['x','y']].mean().sort_index();assert np.allclose(means,donors.set_index('case_id')[['x','y']].sort_index())
        for row in overlap[overlap.level.eq('individual')].itertuples():
            group=points[points.donor_status.eq(row.donor_status)];assert len(group)==row.n and int(group.x.eq(0).sum())==row.x_zero and int(group.y.eq(0).sum())==row.y_zero and int((group.x.eq(0)&group.y.eq(0)).sum())==row.both_zero
        raw_counts[code]={'points':len(points),'donors':len(donors),'both_zero':int((points.x.eq(0)&points.y.eq(0)).sum())}
    pairs=pd.read_csv(DATA/'h6_matched_beta_density_strata.csv');assignments=pd.read_csv(DATA/'h6_matched_beta_density_assignments.csv');boundaries=pd.read_csv(DATA/'h6_matched_beta_density_boundaries.csv');accepted=assignments.dropna(subset=['paired_stratum_id'])
    assert len(assignments)==len(six) and accepted.islet_id.is_unique and accepted.paired_stratum_id.nunique()==len(pairs)
    verification=accepted.groupby(['paired_stratum_id','positive_excess']).beta_density_mm2.mean().unstack().reindex(pairs.paired_stratum_id)
    assert np.allclose(verification[False],pairs.nonpositive_excess) and np.allclose(verification[True],pairs.positive_excess)
    assert boundaries.groupby('measurement').n_unique_intervals.first().eq(3).all()
    audit['raw_scatter_verified']=raw_counts
    audit['H6_matched_composition_size']={'eligible':len(assignments),'both_sign_strata':len(pairs),'objects_in_both_sign_strata':len(accepted),'donors_in_both_sign_strata':accepted.case_id.nunique()}
    (OUT/'numerical_QA.json').write_text(json.dumps(audit,indent=2)+'\n');(OUT/'artifact_sha256.json').write_text(json.dumps(files,indent=2)+'\n')
    rows=primary.copy();rows.to_csv(OUT/'primary_comparisons.csv',index=False)
    print(json.dumps({k:v for k,v in audit.items() if k!='R_model_diagnostics'},indent=2))

if __name__=='__main__':main()
