"""Check reviewed anatomical inventories, endpoint denominators and drill-down files together."""
import gzip
import json
from pathlib import Path
import sys
from uuid import UUID

import numpy as np
import pandas as pd
import pytest
from shapely.geometry import box, mapping

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'uniform'))
import assemble_uniform as assembly
from build_trajectory_overlap_inputs import augment


def build_fixture(root, monkeypatch, reviewed=True, edit=None, edit_context=None):
    tag = 'ND_1'
    out = root / 'output'
    for folder in ('cells', 'typing/context', 'typing/identity', 'typing/redsea', 'inputs/tissue', 'islets',
                   'output/gson', 'output/cells', 'output/donors', 'output/cell_types'):
        (root / folder).mkdir(parents=True)
    macrophage = 'Macrophage_LGALS3+'
    core_labels = ['CHGA+ hormone-negative', macrophage, macrophage, 'Excluded', 'Excluded', 'Beta cell']
    peri_labels = [macrophage, 'Alpha cell', None, 'Delta cell', None, None]
    regions, objects = [], []
    names = ['Cluster_1', 'Islet_2', 'Islet_3', 'Cluster_4', 'Cluster_5', 'Single_6']
    for i, (name, core, peri) in enumerate(zip(names, core_labels, peri_labels)):
        x = 200 * i + 80
        kind = {'Islet': 'Islet', 'Cluster': 'EndocrineCluster', 'Single': 'EndocrineSingle'}[name.split('_')[0]]
        objects.append({'id': str(UUID(int=i+1)), 'geometry': mapping(box(x - 5, 75, x + 5, 85)),
                        'properties': {'name': name, 'classification': {'name': kind},
                                       'measurements': {'Whole cells': 1 if kind == 'EndocrineSingle' else 2}}})
        regions.append((name, core, x))
        if peri:
            regions.append(('', peri, x + 10))
    if edit:
        edit(objects)
    (root / 'islets' / f'{tag}.geojson').write_text(json.dumps(objects))
    (root / 'inputs/tissue' / f'{tag}.geojson').write_text(json.dumps([
        {'geometry': mapping(box(0, 0, 1200, 160)), 'properties': {'classification': {'name': 'Tissue'}}}]))
    for cls in assembly.STRUCTURE_CLASSES:
        path = root / 'structures' / cls / f'{cls}__{tag}.geojson'
        path.parent.mkdir(parents=True)
        path.write_text('[]')

    cells = pd.DataFrame(regions, columns=['islet_num', 'label', 'x'])
    cells['object_id'] = [f'cell-{i}' for i in cells.index]
    ctx = cells[['object_id', 'islet_num']].assign(qc_analysis_eligible=True)
    ctx[assembly.OVERLAP_COLUMNS] = 0
    if edit_context:
        edit_context(ctx)
    ctx.to_parquet(root / 'typing/context' / f'{tag}.parquet')
    reg = assembly.RG.load()
    states = reg.markers('state')
    markers = list(dict.fromkeys(assembly.MARKERS + states))
    ident = cells[['object_id', 'label']].copy()
    for field in assembly.IDENTITY_COLUMNS[2:]:
        ident[field] = ''
    # Marker signal alone must not change these cells' assigned phenotypes.
    for marker in states:
        ident[marker + '_pos'] = 1
    ident.to_parquet(root / 'typing/identity' / f'{tag}.parquet')
    rs = cells[['object_id']].assign(qc_analysis_eligible=True)
    for marker in markers:
        rs[reg.column(marker, 'whole_cell')] = 1.0
    rs.to_parquet(root / 'typing/redsea' / f'{tag}.parquet')
    pd.DataFrame({'image': tag, 'marker': markers, 'measurement': 'whole_cell', 'level_log': 0.0}).to_csv(
        root / 'typing/levels.csv', index=False)
    (root / 'typing/display_levels.csv').write_text('image,marker,level_log,measurement\n')
    monkeypatch.setattr(assembly.LV, 'empty_nulls', lambda run: {})
    raw = pd.DataFrame({'Object ID': cells.object_id, 'Centroid X µm': assembly.PX * cells.x,
                        'Centroid Y µm': assembly.PX * 80})
    raw[list(assembly.MORPHOLOGY.values())] = 1.0
    raw.to_parquet(root / 'cells' / f'{tag}.parquet')
    labels = [*assembly.NAMED_ENDOCRINE, macrophage]
    groups = dict(labels=labels, endocrine=assembly.NAMED_ENDOCRINE, immune=[macrophage], macrophages=[macrophage],
                  frequencies={label: 1 / len(labels) for label in labels})
    donors = pd.DataFrame([dict(imageid=1, donor_status='ND', age=23, gender='F', GADA=0, IA2A=0, ZnT8A=0, mIAA=0)])
    return assembly.build_image(root, out, tag, '1', donors, groups, reviewed_objects=reviewed)


@pytest.mark.parametrize('reviewed', [True, False])
def test_per_image_scientific_keys_and_physical_inventory(tmp_path, monkeypatch, reviewed):
    result = build_fixture(tmp_path, monkeypatch, reviewed)
    all_names = {'Cluster_1', 'Islet_2', 'Islet_3', 'Cluster_4', 'Cluster_5'}
    paired = {'Cluster_1', 'Islet_2'}
    assert {row['name'] for row in result['comp']} == all_names
    for key in ('targets', 'markers'):
        assert {row['_islet_name'] for row in result[key]} == all_names
    exported = {'1_' + name for name in (all_names if reviewed else paired)}
    assert {row['islet_id'] for row in result['features']} == exported
    assert {p.stem for p in (tmp_path / 'output/cells').glob('*.csv')} == exported
    assert set(result['adata'].obs_names) == exported
    assert result['census']['objects_paired'] == len(paired)
    assert result['census']['objects'] == len(all_names)
    assert result['census']['excluded'] == 2
    assert result['census']['singles'] == 1
    assert {row['islet_key'] for row in result['lookup']} == all_names
    with gzip.open(tmp_path / 'output/gson/0001.geojson.gz', 'rt') as fh:
        features = json.load(fh)['features']
    assert {f['properties']['name'] for f in features if f['properties']['classification']['name'] == 'Islet'} == all_names
    reasons = {r['islet_id']: r['reason'] for r in result['unpaired']}
    assert reasons['1_Islet_3'] == 'no analysed cell in the band'
    assert reasons['1_Cluster_4'] == 'no analysed cell in the core'
    assert '1_Islet_2' not in reasons
    if not reviewed:
        assert 'paired_regions_measured' not in result['adata'].obs
        return
    assert reasons['1_Cluster_5'] == 'both regions empty'
    ids = {name: str(UUID(int=i)) for i, name in enumerate(['Cluster_1', 'Islet_2', 'Islet_3', 'Cluster_4',
                                                            'Cluster_5', 'Single_6'], start=1)}
    physical = [f['properties'] for f in features if f['properties']['classification']['name'] in ('Islet', 'EndocrineSingle')]
    assert {p['name']: p['qupath_object_id'] for p in physical} == ids
    assert {p['name']: p['assigned_instanseg_cells'] for p in physical} == {
        name: 1 if name == 'Single_6' else 2 for name in ids}
    assert all(r['assigned_instanseg_cells'] == 2 for r in result['lookup'])
    assert {r['islet_key']: r['qupath_object_id'] for r in result['lookup']} == {k: ids[k] for k in all_names}
    features_by_id = pd.DataFrame(result['features']).set_index('islet_id')
    assert set(features_by_id.index[features_by_id.paired_regions_measured]) == {'1_Cluster_1', '1_Islet_2'}
    assert features_by_id.loc['1_Islet_2', 'n_endocrine_core'] == 0
    obs = result['adata'].obs
    macrophage = 'prop_Macrophage_LGALS3+'
    assert obs.loc['1_Islet_2', macrophage] == obs.loc['1_Islet_3', macrophage] == 1
    assert obs.loc['1_Cluster_4', 'peri_prop_Delta_cell'] == 1
    assert np.isnan(obs.loc['1_Cluster_4', macrophage]) and np.isnan(obs.loc['1_Islet_3', 'peri_prop_Delta_cell'])
    overlap = augment(features_by_id.reset_index(), tmp_path / 'output/cells').set_index('islet_id')
    assert set(overlap.index) == exported
    assert overlap.filter(like='overlap__').loc['1_Cluster_5'].eq(0).all()
    for name, expected in [('Islet_3', [('core', 'Macrophage_LGALS3+')]), ('Cluster_4', [('peri', 'Delta cell')]),
                           ('Cluster_5', [])]:
        cells = pd.read_csv(tmp_path / f'output/cells/1_{name}.csv')
        assert list(zip(cells.cell_region, cells.phenotype)) == expected
        assert set(assembly.MARKERS).issubset(cells.columns)


@pytest.mark.parametrize(('edit', 'message'), [
    (lambda fs: fs[0].update(id=fs[-1]['id']), 'duplicate QuPath object UUID'),
    (lambda fs: fs[-1]['properties'].update(name=fs[0]['properties']['name']), 'duplicate object name'),
    (lambda fs: fs[-1].update(geometry=None), 'missing geometry'),
    (lambda fs: fs[-1].update(geometry={'type': 'Point', 'coordinates': [5, 5]}), 'invalid physical geometry'),
])
def test_invalid_reviewed_source_fails(tmp_path, monkeypatch, edit, message):
    with pytest.raises(ValueError, match=message):
        build_fixture(tmp_path, monkeypatch, edit=edit)


@pytest.mark.parametrize('index', [0, 4, 5])
def test_cell_referencing_removed_object_fails_including_excluded_and_single(tmp_path, monkeypatch, index):
    with pytest.raises(ValueError, match='cell assignments reference absent final objects'):
        build_fixture(tmp_path, monkeypatch, edit=lambda objects: objects.pop(index))
    assert not list((tmp_path / 'output/cells').iterdir())


def test_current_name_cannot_hide_stale_parent_uuid(tmp_path, monkeypatch):
    def stale_uuid(ctx):
        ids = {name: str(UUID(int=i)) for i, name in enumerate(
            ['Cluster_1', 'Islet_2', 'Islet_3', 'Cluster_4', 'Cluster_5', 'Single_6'], start=1)}
        ctx['endocrine_object_id'] = ctx.islet_num.map(ids)
        ctx.loc[ctx.islet_num.eq('Single_6'), 'endocrine_object_id'] = str(UUID(int=70))
    with pytest.raises(ValueError, match='cell endocrine_object_id disagrees with final parent identity'):
        build_fixture(tmp_path, monkeypatch, edit_context=stale_uuid)


@pytest.mark.parametrize('value', [None, 0, -1, 0.5, True, '2'])
def test_unverified_source_fit_cannot_reach_scientific_outputs(tmp_path, monkeypatch, value):
    def change_count(features):
        props = features[0]['properties']
        if value is None:
            props.pop('measurements')
        else:
            props['measurements']['Whole cells'] = value
    with pytest.raises(ValueError, match='lacks a verified positive whole-cell fit'):
        build_fixture(tmp_path, monkeypatch, edit=change_count)
    assert not list((tmp_path / 'output/gson').iterdir()) and not list((tmp_path / 'output/cells').iterdir())


def test_absent_source_uuid_is_not_synthesized(tmp_path, monkeypatch):
    result = build_fixture(tmp_path, monkeypatch, edit=lambda fs: fs[0].pop('id'))
    assert next(row for row in result['lookup'] if row['islet_key'] == 'Cluster_1')['qupath_object_id'] is None


def test_unmeasured_cores_have_no_protein_coordinates(tmp_path, monkeypatch):
    source = build_fixture(tmp_path, monkeypatch)['adata']
    fit, report = assembly.protein_fit_input(source, reviewed_objects=True)
    assert set(fit.obs_names) == {'1_Cluster_1', '1_Islet_2', '1_Islet_3'}
    assert report['objects_without_a_protein_fit'] == 2
    fit.obsm['X_umap'] = np.arange(6).reshape(3, 2).astype(float)
    fit.obs['leiden_1.0'] = pd.Categorical(['1', '0', '0'])
    restored = assembly.restore_protein_inventory(source, fit)
    assert restored.obs_names.equals(source.obs_names)
    no_data = ~source.obs_names.isin(fit.obs_names)
    assert np.isnan(restored.obsm['X_umap'][no_data]).all()
    assert restored.obs.loc[no_data, 'leiden_1.0'].isna().all()
    np.testing.assert_equal(restored.X, source.X)
