#!/usr/bin/env python3
"""Count accepted immune subtypes in the existing H1 islets and regions.

The current cell identities, core memberships, edge flags and region geometry
are reused. No typing, segmentation, eligibility rules or statistical models
are changed here. Object-associated surrounding regions may overlap.
"""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import hashlib
import json
import re

import numpy as np
import pandas as pd
import shapely

from h1_features_20261022 import geometry, union_local, PIXEL_UM

ROOT = Path(__file__).resolve().parents[2]
APP = ROOT / 'data/development/uniform-20donor-20261102-component-app-v2'
BASE = ROOT / 'output/h1_separated_20261105/data/h1_islet_objects.csv'
EDGE = ROOT / 'output/app_hypotheses_20261104/shared/edge'
OLD_AUDIT = ROOT / 'output/app_hypotheses_20261104/shared/donor_source_audit.csv'
OUT = ROOT / 'output/h1_immune_subtypes_20261105'
DATA = OUT / 'data'
LABELS = json.loads((APP / 'uniform_release.json').read_text())['label_groups']['immune']
assert len(set(LABELS)) == len(LABELS)
MAC_INDEX = [i for i, label in enumerate(LABELS) if 'Macrophage' in label]


def sha(path):
    with Path(path).open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def mappings(labels=LABELS):
    mac_indices = [i for i, label in enumerate(labels) if 'Macrophage' in label]
    fixed = {
        'Hematopoietic CD45+': ('hematopoietic_cd45_unsubtyped', 'Hematopoietic CD45+'),
        'T cell': ('t_cell_unsubtyped', 'T cell (unsubtyped)'),
        'CD8a Tcell': ('cd8a_t_cell', 'CD8a T cell'),
        'CD4 Tcell': ('cd4_t_cell', 'CD4 T cell'),
        'B cell': ('b_cell', 'B cell'),
    }
    records = [dict(subtype_id='all_immune', subtype_label='All immune cells',
                    subtype_family='reference', raw_labels=json.dumps(labels),
                    plot_order=0, mutually_exclusive_leaf=False),
               dict(subtype_id='macrophage_all', subtype_label=f'Macrophage (all {len(mac_indices)} profiles)',
                    subtype_family='macrophage_aggregate',
                    raw_labels=json.dumps([labels[i] for i in mac_indices]),
                    plot_order=6, mutually_exclusive_leaf=False)]
    plot_order = {'CD4 Tcell': 1, 'CD8a Tcell': 2, 'B cell': 3,
                  'T cell': 4, 'Hematopoietic CD45+': 5}
    for i, label in enumerate(labels):
        if label in fixed:
            key, pretty = fixed[label]
            family = 'nonmacrophage'
            order = plot_order[label]
        elif label in ('Macrophage_LGALS3+', 'Macrophage_LGALS3-', 'Macrophage_Gal3+', 'Macrophage_Gal3-'):
            positive = label.endswith('+')
            # Keep source counts separate when a release contains both spellings.
            # current_subtypes pools the counts under the canonical LGALS3 key.
            marker = label.split('_')[-1][:-1].lower()
            key = f'mac_{marker}{"pos" if positive else "neg"}'
            pretty = 'Macrophage Gal3⁺' if positive else 'Macrophage Gal3⁻'
            family = 'macrophage_profile'
            order = 7 + mac_indices.index(i)
        else:
            # Reproduce the source release's individual counts. Current H1 readers
            # combine the archived rows before deriving Gal3 fractions or densities.
            statuses = re.fullmatch(r'CD68([+-])CD163([+-])Macrophage_LGALS3([+-])(?:CD4([+-]))?', label)
            assert statuses, label
            signs = [value for value in statuses.groups() if value is not None]
            tokens = ['pos' if value == '+' else 'neg' for value in signs]
            key = 'mac_' + '_'.join(name + value for name, value in zip(['cd68', 'cd163', 'lgals3', 'cd4'], tokens))
            pretty = ' '.join(name + value for name, value in zip(['CD68', 'CD163', 'LGALS3', 'CD4'], signs))
            family = 'macrophage_profile'
            order = 7 + mac_indices.index(i)
        records.append(dict(subtype_id=key, subtype_label=pretty, subtype_family=family,
                            raw_labels=json.dumps([label]), plot_order=order,
                            mutually_exclusive_leaf=True))
    return records


MAPPING = mappings()
COUNT_COLUMNS = ['n_immune_core', 'n_immune_peri', 'n_immune_field20_100']
REPLACED = ['n_immune_core', 'n_immune_peri', 'n_immune_nearby',
            'n_immune_field20_100', 'immune_localization_fraction',
            'immune_density_core_mm2', 'immune_density_peri_mm2',
            'immune_density_field20_100_mm2', 'log_nearby', 'log_field']


def donor(case):
    source = pd.read_csv(BASE, dtype={'case_id': str})
    source = source[source.case_id.eq(case)]
    cell_path = APP / 'cell_types' / f'{case}.parquet'
    flag_path = EDGE / 'cells' / f'{case}.parquet'
    cells = pd.read_parquet(cell_path)
    flags = pd.read_parquet(flag_path)
    assert cells.object_id.is_unique and flags.object_id.is_unique
    keeps = flags.set_index('object_id').loc[cells.object_id, 'edge_analysis_eligible'].to_numpy(bool)
    owner = cells.islet_name.astype('string').fillna('').to_numpy()
    in_core = cells.cell_region.eq('core').to_numpy()
    codes = pd.Categorical(cells.phenotype, categories=LABELS).codes
    points = shapely.points(cells[['x_um', 'y_um']].to_numpy())
    tree = shapely.STRtree(points)
    cores, expanded, tissue, repairs, geo_path = geometry(APP, int(case))
    expanded_shapes = np.asarray(list(expanded.values()), dtype=object)
    expanded_tree = shapely.STRtree(expanded_shapes)
    rows, regional = [], []
    max_area_error = 0.
    for base in source.to_dict('records'):
        name = base['object_name']
        assert cores[name][0] == 'Islet'
        core = cores[name][1]
        peri = expanded[name].difference(core)
        outer = core.buffer(100)
        surrounding = outer.difference(core.buffer(20)).intersection(tissue)
        surrounding = surrounding.difference(union_local(expanded_tree, expanded_shapes, outer))
        ci = np.flatnonzero(in_core & (owner == name) & keeps)
        pi = tree.query(peri, predicate='covers')
        pi = pi[(~in_core[pi]) & keeps[pi]]
        fi = tree.query(surrounding, predicate='covers')
        fi = fi[keeps[fi]]
        areas = np.array([core.area, peri.area, surrounding.area])
        source_areas = np.array([base['core_area_um2'], base['peri_area_um2'], base['field20_100_area_um2']])
        assert np.allclose(areas, source_areas, atol=1e-5, rtol=1e-10), base['islet_id']
        max_area_error = max(max_area_error, float(np.max(np.abs(areas-source_areas))))
        ids = [ci, pi, fi]
        leaf_counts = np.column_stack([np.bincount(codes[ix][codes[ix] >= 0], minlength=len(LABELS)) for ix in ids])
        total_counts = leaf_counts.sum(axis=0)
        assert np.array_equal(total_counts, [base[c] for c in COUNT_COLUMNS]), base['islet_id']
        assert len(ci) == base['n_cells_core'] and len(pi) == base['n_cells_peri']
        assert int(cells.iloc[ci].phenotype.eq('Beta cell').sum()) == base['n_beta_core']
        all_counts = np.vstack([total_counts, leaf_counts[MAC_INDEX].sum(axis=0), leaf_counts])
        assert all_counts.shape == (len(MAPPING), 3)
        common = base.copy()
        # Unmeasured 100-250 um total-immune values remain explicitly labelled
        # total_ rather than looking like subtype-specific observations.
        for col in list(common):
            if col in REPLACED or col.startswith('n_immune_') or col.startswith('immune_density_'):
                common['total_' + col] = common.pop(col)
        common['beta_subset'] = 'beta_positive' if base['n_beta_core'] > 0 else 'beta_absent'
        for mapping, values in zip(MAPPING, all_counts):
            ic, ip, surround = map(int, values)
            nearby = ic + ip
            density = values * 1e6 / source_areas
            row = {**common, **{k: mapping[k] for k in ['subtype_id', 'subtype_label', 'subtype_family']},
                   'n_immune_core': ic, 'n_immune_peri': ip,
                   'n_immune_nearby': nearby, 'n_immune_field20_100': surround,
                   'immune_localization_fraction': ic / nearby if nearby else np.nan,
                   'immune_density_core_mm2': density[0],
                   'immune_density_peri_mm2': density[1],
                   'immune_density_field20_100_mm2': density[2],
                   'log_nearby': np.log1p(nearby), 'log_field': np.log1p(density[2]),
                   'subtype_present_nearby': nearby > 0}
            rows.append(row)
            for region, count, area, d in zip(['core', 'peri20', 'outer20_100'], values, source_areas, density):
                regional.append(dict(islet_id=base['islet_id'], case_id=case,
                                     donor_status=base['donor_status'], beta_subset=common['beta_subset'],
                                     subtype_id=mapping['subtype_id'], region=region,
                                     immune_count=int(count), area_um2=area,
                                     immune_density_mm2=float(d)))
    frame = pd.DataFrame(rows)
    region_frame = pd.DataFrame(regional)
    frame.to_parquet(DATA / 'per_donor' / f'{case}.parquet', index=False)
    region_frame.to_parquet(DATA / 'per_donor' / f'{case}_regions.parquet', index=False)
    audit = dict(case_id=case, islets=len(source), tissue_cells=len(cells),
                 edge_eligible_cells=int(keeps.sum()), cell_types_sha256=sha(cell_path),
                 cell_types_path=str(cell_path), edge_flags_sha256=sha(flag_path),
                 geometry_sha256=sha(geo_path), geometry_path=str(geo_path),
                 in_memory_geometry_repairs=repairs, max_area_absolute_error_um2=max_area_error,
                 aggregate_counts_exact=True, beta_counts_exact=True)
    print(f'{case}: {len(source)} islets, aggregate and beta counts exact', flush=True)
    return audit


def main():
    DATA.mkdir(parents=True, exist_ok=True)
    (DATA / 'per_donor').mkdir(exist_ok=True)
    source = pd.read_csv(BASE, dtype={'case_id': str})
    assert len(source) == 1219 and source.islet_id.is_unique
    assert source.object_class.eq('Islet').all()
    assert source.n_beta_core.gt(0).sum() == 866 and source.n_beta_core.eq(0).sum() == 353
    assert source.n_immune_nearby.gt(0).all()
    cases = sorted(source.case_id.unique(), key=int)
    assert len(cases) == 20
    pd.DataFrame(MAPPING).sort_values('plot_order').to_csv(DATA / 'subtype_mapping.csv', index=False)
    with ProcessPoolExecutor(max_workers=3) as pool:
        audits = list(pool.map(donor, cases))
    data = pd.concat([pd.read_parquet(DATA / 'per_donor' / f'{case}.parquet') for case in cases], ignore_index=True)
    assert len(data) == len(source)*len(MAPPING) and not data.duplicated(['islet_id', 'subtype_id']).any()
    ref = data[data.subtype_id.eq('all_immune')].set_index('islet_id').loc[source.islet_id]
    reference_errors = {}
    for col in REPLACED:
        a, b = ref[col].to_numpy(float), source[col].to_numpy(float)
        assert np.allclose(a, b, atol=1e-8, rtol=1e-12, equal_nan=True), col
        reference_errors[col] = float(np.nanmax(np.abs(a-b)))
    leaves = data[data.subtype_family.isin(['nonmacrophage', 'macrophage_profile'])]
    for col in COUNT_COLUMNS:
        summed = leaves.groupby('islet_id')[col].sum().reindex(ref.index)
        assert np.array_equal(summed, ref[col])
        mac = data[data.subtype_family.eq('macrophage_profile')].groupby('islet_id')[col].sum()
        pooled = data[data.subtype_id.eq('macrophage_all')].set_index('islet_id')[col].reindex(mac.index)
        assert np.array_equal(mac, pooled)
    assert data.loc[~data.subtype_present_nearby, 'immune_localization_fraction'].isna().all()
    assert data.loc[data.subtype_present_nearby, 'immune_localization_fraction'].between(0, 1).all()
    assert data.loc[~data.subtype_present_nearby, ['n_immune_core', 'n_immune_peri', 'immune_density_core_mm2', 'immune_density_peri_mm2']].eq(0).all().all()
    data.to_csv(DATA / 'h1_subtype_objects.csv', index=False)
    data.to_parquet(DATA / 'h1_subtype_objects.parquet', index=False)
    regions = pd.concat([pd.read_parquet(DATA / 'per_donor' / f'{case}_regions.parquet') for case in cases], ignore_index=True)
    regions.to_parquet(DATA / 'islet_subtype_regions.parquet', index=False)
    available = data.groupby(['subtype_id', 'subtype_label', 'subtype_family', 'beta_subset', 'case_id', 'donor_status'], sort=False).agg(
        n_islets=('islet_id', 'size'), n_subtype_present_nearby=('subtype_present_nearby', 'sum'),
        n_valid_fractions=('immune_localization_fraction', 'count'),
        n_subtype_core=('n_immune_core', 'sum'), n_subtype_peri=('n_immune_peri', 'sum'),
        n_subtype_surrounding=('n_immune_field20_100', 'sum'),
        immune_fraction_donor_mean=('immune_localization_fraction', 'mean'),
        core_density_donor_mean=('immune_density_core_mm2', 'mean')).reset_index()
    # Complete the donor × beta-state × subtype inventory, leaving missing
    # donor/beta combinations missing rather than assigning zero measurements.
    cohort = source[['case_id', 'donor_status']].drop_duplicates()
    types = pd.DataFrame(MAPPING)[['subtype_id', 'subtype_label', 'subtype_family']]
    complete = cohort.merge(pd.DataFrame({'beta_subset': ['beta_positive', 'beta_absent']}), how='cross').merge(types, how='cross')
    keys = ['subtype_id', 'subtype_label', 'subtype_family', 'beta_subset', 'case_id', 'donor_status']
    coverage = complete.merge(available, on=keys, how='left', validate='one_to_one')
    coverage['donor_subset_available'] = coverage.n_islets.notna()
    coverage['n_islets'] = coverage.n_islets.fillna(0).astype(int)
    for col in ['n_subtype_present_nearby', 'n_valid_fractions', 'n_subtype_core', 'n_subtype_peri', 'n_subtype_surrounding']:
        coverage[col] = coverage[col].fillna(0).astype(int)
    coverage['n_undefined_fractions'] = coverage.n_islets-coverage.n_valid_fractions
    coverage.to_csv(DATA / 'subtype_coverage_by_donor.csv', index=False)
    coverage.groupby(['subtype_id', 'subtype_label', 'subtype_family', 'beta_subset', 'donor_status'], sort=False).agg(
        n_islets=('n_islets', 'sum'), n_cohort_donors=('case_id', 'size'),
        n_donors_with_islets=('donor_subset_available', 'sum'),
        n_subtype_present_nearby=('n_subtype_present_nearby', 'sum'),
        n_valid_fractions=('n_valid_fractions', 'sum'),
        n_undefined_fractions=('n_undefined_fractions', 'sum')).reset_index().to_csv(DATA / 'subtype_coverage_by_disease.csv', index=False)
    means = regions.groupby(['subtype_id', 'beta_subset', 'case_id', 'donor_status', 'region'], sort=False).agg(
        n_islets=('islet_id', 'size'), immune_density_mm2=('immune_density_mm2', 'mean'),
        mean_immune_count=('immune_count', 'mean'), mean_region_area_um2=('area_um2', 'mean')).reset_index()
    region_grid = complete.merge(pd.DataFrame({'region': ['core', 'peri20', 'outer20_100']}), how='cross')
    means = region_grid.merge(means, on=['subtype_id', 'beta_subset', 'case_id', 'donor_status', 'region'], how='left', validate='one_to_one')
    means['available'] = means.n_islets.notna()
    means['n_islets'] = means.n_islets.fillna(0).astype(int)
    means.to_csv(DATA / 'subtype_regional_density_by_donor.csv', index=False)
    means.groupby(['subtype_id', 'subtype_label', 'subtype_family', 'beta_subset', 'donor_status', 'region'], sort=False).agg(
        n_donors_available=('available', 'sum'), n_islets=('n_islets', 'sum'),
        immune_density_mm2=('immune_density_mm2', 'mean')).reset_index().to_csv(DATA / 'subtype_regional_density_by_disease.csv', index=False)
    audit_frame = pd.DataFrame(audits)
    old = pd.read_csv(OLD_AUDIT, dtype={'case_id': str}).set_index('case_id')
    assert all(r['cell_types_sha256'] == old.loc[r['case_id'], 'cell_types_sha256'] for r in audits)
    audit_frame.to_csv(DATA / 'donor_source_audit.csv', index=False)
    validation = dict(status='passed', source_cohort=str(BASE), source_cohort_sha256=sha(BASE),
                      app_root=str(APP), uniform_release_sha256=sha(APP / 'uniform_release.json'),
                      source_cohort_islets=1219, source_donors=20, beta_positive_islets=866, beta_absent_islets=353,
                      subtype_count=len(MAPPING), mutually_exclusive_leaf_subtypes=len(LABELS), macrophage_profiles=len(MAC_INDEX),
                      measurement_rows=len(data), regional_rows=len(regions),
                      all_immune_reference_max_errors=reference_errors,
                      leaf_counts_sum_to_all_immune=True, macrophage_profiles_sum_to_aggregate=True,
                      existing_source_cell_hashes_matched=20, pixel_size_um=PIXEL_UM,
                      zero_subtype_nearby_fraction='undefined / missing; never zero-imputed',
                      zero_subtype_nearby_density='zero count over unchanged positive region area',
                      regional_donor_summary='Arithmetic mean of per-islet subtype densities, retaining zero counts over every base-cohort islet in that donor/beta subset.',
                      new_statistical_tests=0, prism_exports=0,
                      output_measurements_sha256=sha(DATA / 'h1_subtype_objects.csv'),
                      donors=audits)
    (OUT / 'source_validation.json').write_text(json.dumps(validation, indent=2)+'\n')
    print(json.dumps({k: v for k, v in validation.items() if k != 'donors'}, indent=2))


if __name__ == '__main__':
    main()
