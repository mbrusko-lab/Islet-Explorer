"""Exercise the reviewed object gate through the per-image assembler and its exports."""
import gzip
import json
from pathlib import Path
import sys

import pandas as pd
import pytest
from shapely.geometry import box, mapping

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'uniform'))
import assemble_uniform as assembly


def build_fixture(root, monkeypatch, reviewed, has_eligible_pair):
    tag = 'ND_1'
    out = root / 'output'
    for folder in ('cells', 'typing/context', 'typing/identity', 'typing/redsea', 'inputs/tissue', 'islets',
                   'output/gson', 'output/cells', 'output/donors', 'output/cell_types'):
        (root / folder).mkdir(parents=True)
    macrophage = 'Macrophage_LGALS3+'
    core_labels = ['CHGA+ hormone-negative' if has_eligible_pair else macrophage, macrophage, 'Beta cell', 'Excluded']
    peri_labels = [macrophage, 'Alpha cell', None, 'Delta cell']
    regions, objects = [], []
    names = ['Cluster_1', 'Islet_2', 'Islet_3', 'Cluster_4']
    for i, (name, core, peri) in enumerate(zip(names, core_labels, peri_labels)):
        x = 200 * i + 80
        kind = 'Islet' if name.startswith('Islet') else 'EndocrineCluster'
        objects.append({'geometry': mapping(box(x - 5, 75, x + 5, 85)),
                        'properties': {'name': name, 'classification': {'name': kind}}})
        regions.append((name, core, x))
        if peri:
            regions.append(('', peri, x + 10))
    (root / 'islets' / f'{tag}.geojson').write_text(json.dumps(objects))
    (root / 'inputs/tissue' / f'{tag}.geojson').write_text(json.dumps([
        {'geometry': mapping(box(0, 0, 800, 160)), 'properties': {'classification': {'name': 'Tissue'}}}]))
    for cls in assembly.STRUCTURE_CLASSES:
        path = root / 'structures' / cls / f'{cls}__{tag}.geojson'
        path.parent.mkdir(parents=True)
        path.write_text('[]')

    cells = pd.DataFrame(regions, columns=['islet_num', 'label', 'x'])
    cells['object_id'] = [f'cell-{i}' for i in cells.index]
    ctx = cells[['object_id', 'islet_num']].assign(qc_analysis_eligible=True)
    ctx[assembly.OVERLAP_COLUMNS] = 0
    ctx.to_parquet(root / 'typing/context' / f'{tag}.parquet')
    reg = assembly.RG.load()
    states = reg.markers('state')
    markers = list(dict.fromkeys(assembly.MARKERS + states))
    ident = cells[['object_id', 'label']].copy()
    for field in assembly.IDENTITY_COLUMNS[2:]:
        ident[field] = ''
    # Positive hormone measurements on macrophages must never qualify an object by themselves.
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
    return assembly.build_image(root, out, tag, '1', donors, groups, require_endocrine_core=reviewed)


@pytest.mark.parametrize(('reviewed', 'has_eligible_pair'), [(True, True), (True, False), (False, True)])
def test_per_image_scientific_keys_and_physical_inventory(tmp_path, monkeypatch, reviewed, has_eligible_pair):
    result = build_fixture(tmp_path, monkeypatch, reviewed, has_eligible_pair)
    all_names = {'Cluster_1', 'Islet_2', 'Islet_3', 'Cluster_4'}
    paired = {'Cluster_1', 'Islet_2'}
    if reviewed:
        paired = {'Cluster_1'} if has_eligible_pair else set()
    region_names = paired if reviewed else all_names
    assert {row['name'] for row in result['comp']} == region_names
    for key in ('targets', 'markers'):
        assert {row['_islet_name'] for row in result[key]} == region_names
    paired_ids = {'1_' + name for name in paired}
    assert {row['islet_id'] for row in result['features']} == paired_ids
    assert {p.stem for p in (tmp_path / 'output/cells').glob('*.csv')} == paired_ids
    if paired:
        assert set(result['adata'].obs_names) == paired_ids
    else:
        assert result['adata'] is None
    assert result['census']['objects_paired'] == len(paired)
    assert result['census']['objects'] == len(all_names)
    assert result['census']['excluded'] == 1
    assert {row['islet_key'] for row in result['lookup']} == all_names
    with gzip.open(tmp_path / 'output/gson/0001.geojson.gz', 'rt') as fh:
        features = json.load(fh)['features']
    assert {f['properties']['name'] for f in features if f['properties']['classification']['name'] == 'Islet'} == all_names
    reasons = {r['islet_id']: r['reason'] for r in result['unpaired']}
    assert reasons['1_Islet_3'] == 'no analysed cell in the band'
    assert reasons['1_Cluster_4'] == 'no analysed cell in the core'
    if reviewed:
        assert reasons['1_Islet_2'] == 'no analysed endocrine cell in the core'
    if reviewed:
        for feature in result['features']:
            assert feature['n_endocrine_core'] == 1
            assert feature['total_cells_core'] == feature['total_cells_peri'] == 1
