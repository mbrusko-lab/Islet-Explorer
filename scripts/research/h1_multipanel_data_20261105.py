#!/usr/bin/env python3
"""Data foundations for the H1 multi-panel figure; no new statistical tests."""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'output/h1_multipanel_20261105/data'
SOURCE = ROOT / 'output/h1_separated_20261105/data/h1_islet_objects.csv'
GROUPS = ['ND', 'Aab+', 'T1D']
SUBSETS = ['beta_positive', 'beta_absent']
REGIONS = [
    ('core', 'Core', 'n_immune_core', 'core_area_um2', 'immune_density_core_mm2'),
    ('peri20', 'Peri 0–20 µm', 'n_immune_peri', 'peri_area_um2', 'immune_density_peri_mm2'),
    ('outer20_100', 'Surrounding 20–100 µm', 'n_immune_field20_100',
     'field20_100_area_um2', 'immune_density_field20_100_mm2'),
]


def sha(path):
    with Path(path).open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def write(data, name):
    data.to_csv(OUT / f'{name}.csv', index=False)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    data = pd.read_csv(SOURCE, dtype={'case_id': str})
    original_columns = list(data.columns)
    assert len(data) == 1219 and data.islet_id.is_unique
    assert data.object_class.eq('Islet').all() and data.case_id.nunique() == 20
    assert (data.n_beta_core.eq(0) == data.beta_density_mm2.eq(0)).all()
    assert data[['core_complete', 'neighborhood_complete_20', 'neighborhood_complete_100']].all().all()
    assert data.n_immune_nearby.gt(0).all()
    assert data.field20_100_area_um2.ge(1000).all()
    data['beta_subset'] = np.where(data.n_beta_core.ge(1), 'beta_positive', 'beta_absent')
    assert data.beta_subset.value_counts().to_dict() == {'beta_positive': 866, 'beta_absent': 353}
    formula_errors = {}
    for name, _, count, area, density in REGIONS:
        assert data[area].gt(0).all() and np.isfinite(data[density]).all()
        recalculated = data[count] * 1e6 / data[area]
        assert np.allclose(recalculated, data[density], atol=1e-8, rtol=1e-12)
        formula_errors[name] = float(np.abs(recalculated-data[density]).max())
    assert np.allclose(data.immune_localization_fraction,
                       data.n_immune_core/(data.n_immune_core+data.n_immune_peri), atol=1e-12)
    assert np.allclose(data.log_field, np.log1p(data.immune_density_field20_100_mm2), atol=1e-12)
    assert np.allclose(data.beta_density_mm2, data.n_beta_core*1e6/data.core_area_um2,
                       atol=1e-8, rtol=1e-12)
    write(data, 'h1_islet_objects')

    cohort = data[['case_id', 'donor_status']].drop_duplicates()
    cohort['disease_order'] = cohort.donor_status.map(dict(zip(GROUPS, range(3))))
    cohort['case_number'] = pd.to_numeric(cohort.case_id)
    cohort = cohort.sort_values(['disease_order', 'case_number']).drop(columns=['disease_order', 'case_number'])
    count_rows, fraction_rows, density_rows, audit_rows, measure_rows, covar_rows = [], [], [], [], [], []
    for donor in cohort.itertuples(index=False):
        all_islets = data[data.case_id.eq(donor.case_id)]
        n_positive = int(all_islets.n_beta_core.ge(1).sum())
        fraction_rows.append(dict(case_id=donor.case_id, donor_status=donor.donor_status,
                                  n_eligible_islets=len(all_islets), n_beta_positive=n_positive,
                                  n_beta_absent=len(all_islets)-n_positive,
                                  beta_positive_islet_fraction=n_positive/len(all_islets),
                                  beta_absent_islet_fraction=1-n_positive/len(all_islets)))
        for subset in SUBSETS:
            d = all_islets[all_islets.beta_subset.eq(subset)]
            n = len(d)
            common = dict(beta_subset=subset, case_id=donor.case_id, donor_status=donor.donor_status,
                          n_islets=n, available=n > 0)
            count_rows.append({**common, 'n_eligible_islets_both_subsets':len(all_islets),
                               'subset_fraction_of_eligible_islets':n/len(all_islets)})
            for name, label, count, area, density in REGIONS:
                density_rows.append({**common, 'region':name, 'region_label':label,
                                     'immune_density_mm2':d[density].mean() if n else np.nan})
                audit_rows.append({**common, 'region':name,
                                   'mean_immune_count_per_islet_region':d[count].mean() if n else np.nan,
                                   'sum_object_associated_immune_counts':d[count].sum() if n else np.nan,
                                   'mean_region_area_um2':d[area].mean() if n else np.nan,
                                   'sum_object_associated_region_area_um2':d[area].sum() if n else np.nan,
                                   'mean_per_islet_density_mm2':d[density].mean() if n else np.nan,
                                   'n_zero_immune_islets':int(d[count].eq(0).sum()) if n else np.nan})
            measure_rows.append({**common,
                                 'immune_localization_fraction':d.immune_localization_fraction.mean() if n else np.nan,
                                 'core_immune_density_mm2':d.immune_density_core_mm2.mean() if n else np.nan,
                                 'beta_density_mm2':d.beta_density_mm2.mean() if n else np.nan,
                                 'beta_cell_count':d.n_beta_core.mean() if n else np.nan})
            covar_rows.append({**common,
                              'mean_core_area_um2':d.core_area_um2.mean() if n else np.nan,
                              'mean_core_area_mm2':d.core_area_um2.mean()/1e6 if n else np.nan,
                              'mean_peri_core_area_ratio':(d.peri_area_um2/d.core_area_um2).mean() if n else np.nan,
                              'mean_nearby_immune_count':d.n_immune_nearby.mean() if n else np.nan,
                              'mean_outer_immune_density_mm2':d.immune_density_field20_100_mm2.mean() if n else np.nan,
                              **{'mean_'+col:d[col].mean() if n else np.nan
                                 for col in ['log_area','log_area_ratio','log_nearby','log_field']}})

    counts = pd.DataFrame(count_rows)
    fractions = pd.DataFrame(fraction_rows)
    regions = pd.DataFrame(density_rows)
    measurements = pd.DataFrame(measure_rows)
    assert len(counts) == 40 and counts.available.sum() == 37
    assert len(regions) == 120 and regions.available.sum() == 111
    assert regions.loc[~regions.available, 'immune_density_mm2'].isna().all()
    assert len(fractions) == 20 and fractions.n_eligible_islets.sum() == 1219
    assert fractions.n_beta_positive.sum() == 866 and fractions.n_beta_absent.sum() == 353
    for frame, name in [(counts,'h1_subset_counts_by_donor'), (fractions,'h1_beta_presence_by_donor'),
                        (regions,'h1_region_density_by_donor'), (pd.DataFrame(audit_rows),'h1_region_count_area_audit'),
                        (measurements,'h1_measurements_by_donor'), (pd.DataFrame(covar_rows),'h1_covariates_by_donor')]:
        write(frame,name)
    group_counts = counts.groupby(['beta_subset','donor_status'], sort=False).agg(
        n_islets=('n_islets','sum'), n_cohort_donors=('case_id','size'),
        n_donors_available=('available','sum')).reset_index()
    write(group_counts,'h1_subset_counts_by_disease')
    group_region = regions.groupby(['beta_subset','donor_status','region','region_label'], sort=False).agg(
        n_islets=('n_islets','sum'), n_donors_available=('available','sum'),
        equal_donor_mean_density_mm2=('immune_density_mm2','mean')).reset_index()
    write(group_region,'h1_region_density_group_means')
    presence_summary = fractions.groupby('donor_status',sort=False).agg(
        n_donors=('case_id','size'), n_eligible_islets=('n_eligible_islets','sum'),
        n_beta_positive=('n_beta_positive','sum'), n_beta_absent=('n_beta_absent','sum'),
        equal_donor_mean_positive_fraction=('beta_positive_islet_fraction','mean')).reset_index()
    presence_summary['pooled_islet_positive_fraction'] = presence_summary.n_beta_positive/presence_summary.n_eligible_islets
    write(presence_summary,'h1_beta_presence_group_summary')

    # Confirm the new summaries exactly reproduce the approved beta-absent endpoint inputs.
    prior_means = pd.read_csv(ROOT/'output/h1_beta_absent_immune_20261105/statistics/h1_immune_donor_means.csv',
                              dtype={'case_id':str})
    comparison_errors = {}
    for endpoint, field in [('immune_localization_fraction','immune_localization_fraction'),
                            ('immune_density_core_mm2','core_immune_density_mm2')]:
        prior = prior_means[prior_means.endpoint.eq(endpoint)]
        current = measurements[measurements.beta_subset.eq('beta_absent') & measurements.available]
        matched = current.merge(prior,on=['case_id','donor_status'],validate='one_to_one')
        assert len(matched) == 18
        assert np.allclose(matched[field],matched.value,atol=1e-9,rtol=1e-12)
        comparison_errors[endpoint] = float(np.abs(matched[field]-matched.value).max())

    bind_statistics()
    method_lines = [
        'Source cohort: the 1,219 physical Islets in the previously approved H1-eligible cohort.',
        'No additional eligibility filtering, retyping, geometry rebuilding, statistical testing, or trajectory fitting.',
        'All 1,219 source rows and original fields are retained, with beta_subset appended.',
        'Beta-positive means at least one accepted Beta cell in the core; beta-absent means zero.',
        'The beta-positive-islet fraction for each donor uses all its H1-eligible islets as denominator.',
        'Core immune density = core immune count / whole core area in mm2.',
        'Peri immune density = peri immune count / actual 0-20 micrometre tissue-clipped peri area in mm2.',
        'Surrounding immune density = outer immune count / actual 20-100 micrometre tissue area in mm2 after removing all Islet/Cluster cores and their 0-20 micrometre peri bands.',
        'This surrounding measurement is a local non-endocrine field, not a specifically segmented exocrine compartment or whole-section density.',
        'For every region and beta subset, the donor value is the arithmetic mean of per-islet densities.',
        'Group means weight available donors equally. Missing donor-subset combinations are NA, never zero.',
        'Region count/area sums are object-associated audit totals; overlapping neighborhoods can reuse cells and area, so these are not unique tissue-wide totals.',
        'No ratios of pooled counts or areas replace the arithmetic means used in the plots.',
        'Covariate profiles show arithmetic means of the raw per-islet covariates and separately their existing transformed values.',
        'All reused tests retain their source endpoint, original p value and existing BH family. No new multiplicity adjustment has been computed.',
    ]
    (OUT/'methods.txt').write_text('\n'.join(method_lines)+'\n')
    validation = {'status':'passed','source_path':str(SOURCE),'source_sha256':sha(SOURCE),
                  'input_original_columns':original_columns,'objects_retained':1219,'donors':20,
                  'beta_positive_islets':866,'beta_absent_islets':353,
                  'donor_subset_rows':40,'available_donor_subset_rows':37,
                  'donor_subset_region_rows':120,'available_donor_subset_region_rows':111,
                  'maximum_density_formula_errors':formula_errors,
                  'agreement_with_previous_beta_absent_donor_means':comparison_errors,
                  'unavailable_donor_subsets':counts[~counts.available][['beta_subset','case_id','donor_status']].to_dict('records'),
                  'new_statistical_tests':0,'prism_exports':0}
    (OUT/'validation.json').write_text(json.dumps(validation,indent=2)+'\n')
    print(json.dumps({k:validation[k] for k in ['status','objects_retained','donors','available_donor_subset_region_rows','unavailable_donor_subsets']},indent=2))


def bind_statistics():
    sources = {
        'beta_positive_association':ROOT/'output/h1_beta_subsets_20261105/statistics',
        'beta_absent_immune':ROOT/'output/h1_beta_absent_immune_20261105/statistics',
    }
    bindings = {}
    for scope, directory in sources.items():
        bindings[scope] = {}
        for p in sorted(directory.glob('*.csv')):
            d = pd.read_csv(p)
            bindings[scope][p.stem] = {'path':str(p),'sha256':sha(p),'rows':len(d),'columns':list(d.columns)}
    (OUT/'statistics_bindings.json').write_text(json.dumps(bindings,indent=2)+'\n')
    # Normalize existing result rows only for caption assembly; no fitting occurs here.
    rows=[]
    for scope,directory in sources.items():
        prefix = 'h1_' if scope=='beta_positive_association' else 'h1_immune_'
        for suffix,test,comparison in [
            ('welch_omnibus','Welch one-way ANOVA','ND vs Aab+ vs T1D'),
            ('kruskal_wallis','Kruskal-Wallis','ND vs Aab+ vs T1D'),
            ('welch_pairwise','Welch t-test',None),
            ('wilcoxon_pairwise','Wilcoxon rank-sum',None)]:
            p=directory/(prefix+suffix+'.csv')
            d=pd.read_csv(p)
            if scope=='beta_positive_association':d=d[d.beta_subset.eq('beta_positive')]
            for r in d.to_dict('records'):
                endpoint='adjusted_beta_density_slope' if scope=='beta_positive_association' else r['endpoint']
                rows.append({'analysis':scope,'endpoint':endpoint,'test':test,
                             'comparison':comparison or r['group_1']+' vs '+r['group_2'],
                             'p_value':r.get('p_value'), 'p_BH':r.get('p_BH',np.nan),
                             'statistic':r.get('F',r.get('statistic',r.get('t',np.nan))),
                             'df_num':r.get('df_num',np.nan),'df_den':r.get('df_den',np.nan),
                             'df':r.get('df',np.nan),'source_path':str(p),'source_sha256':sha(p)})
    write(pd.DataFrame(rows),'h1_reused_tests_for_legend')


if __name__=='__main__':main()
