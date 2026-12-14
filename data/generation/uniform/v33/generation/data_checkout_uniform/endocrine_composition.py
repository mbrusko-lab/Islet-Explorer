"""Validate macrophage composition on the complete current anatomical inventory."""
import hashlib
import json
from pathlib import Path

import pandas as pd

import roots


MACROPHAGES = ('Macrophage_LGALS3+', 'Macrophage_LGALS3-')
HALO_CORRECTION = (roots.DATA_CHECKOUT / 'output/v33_core_adjudication_20261203'
                   / 'adjudication/halo_correction')


def digest(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def targeted_halo_exclusions():
    source = HALO_CORRECTION / 'added_exclusions.json'
    proof = json.loads((HALO_CORRECTION / 'verification.json').read_text())
    if digest(source) != proof['files'][source.name]:
        raise ValueError('Artifact exclusions differ from the verified native replay.')
    records = json.loads(source.read_text())
    result = {}
    for key, id_column in [('cells', 'cell_uuid'), ('objects', 'object_uuid')]:
        for row in records[key]:
            result.setdefault(row['donor'], {'cells': set(), 'objects': set()})[key].add(row[id_column])
    return result


def checked_intra_counts(science):
    exclusions = targeted_halo_exclusions()
    surviving_artifacts = []
    verification = json.loads((science / 'final_state_verification.json').read_text())
    ready = json.loads((science / 'READY.json').read_text())
    if (verification.get('pass') is not True
            or verification['scientific_ready_sha256'] != digest(science / 'READY.json')
            or verification['typing_ready_sha256'] != digest(science.parent.parent / 'typing/READY.json')):
        raise ValueError('Current anatomy and typing must have the same verified source.')
    frames = []
    for donor in verification['donors']:
        tag = donor['donor']
        filename = tag + '.parquet'
        hashes = donor['file_sha256']
        paths = {key: science / key / filename for key in ('objects', 'inventory', 'memberships')}
        for key, path in paths.items():
            if digest(path) != hashes[key]:
                raise ValueError(f'{tag} {key} changed after final-state verification.')
        objects = pd.read_parquet(paths['objects'])
        cells = pd.read_parquet(paths['inventory'], columns=[
            'assigned_core_uuid', 'edge_adjusted_physical_eligible', 'phenotype', 'subtype_status'])
        if tag in exclusions:
            surviving_artifacts.extend(cells.index.intersection(exclusions[tag]['cells']))
            surviving_artifacts.extend(objects.index.intersection(exclusions[tag]['objects']))
        members = pd.read_parquet(paths['memberships'], filters=[('region', '==', 'core')],
                                  columns=['cell_uuid', 'endocrine_object_uuid'])
        parents = members.set_index('cell_uuid', verify_integrity=True).endocrine_object_uuid
        pd.testing.assert_series_equal(parents.sort_index(), cells.assigned_core_uuid.dropna().sort_index(),
                                       check_names=False, check_dtype=False)
        if not objects.index.is_unique or not parents.isin(objects.index).all():
            raise ValueError(f'{tag} has inconsistent object identities.')
        assigned = cells.loc[parents.index]
        physical = assigned.loc[assigned.edge_adjusted_physical_eligible]
        macrophages = physical.loc[physical.phenotype.isin(MACROPHAGES) & physical.subtype_status.eq('assigned')]
        result = objects[['new_name', 'new_class', 'physical_core']].rename(columns={
            'new_name': 'object_name', 'new_class': 'object_class', 'physical_core': 'intra_cells'})
        result['intra_macrophages'] = macrophages.assigned_core_uuid.value_counts().reindex(objects.index, fill_value=0)
        expected = objects.reindex(columns=['core_count__' + name for name in MACROPHAGES], fill_value=0).sum(axis=1)
        if (not result.intra_macrophages.eq(expected).all() or
                not result.intra_cells.eq(physical.assigned_core_uuid.value_counts().reindex(objects.index, fill_value=0)).all()):
            raise ValueError(f'{tag} stored counts disagree with the final cell UUIDs.')
        result.insert(0, 'donor', tag)
        frames.append(result.rename_axis('object_uuid').reset_index())
    counts = pd.concat(frames, ignore_index=True)
    if surviving_artifacts:
        raise ValueError(f'{len(surviving_artifacts)} confirmed artifact cell or object UUIDs remain in '
                         'the scientific inventory. Apply the verified native exclusion decisions before plotting.')
    if (len(counts) != ready['objects'] or counts.object_uuid.duplicated().any()
            or set(counts.donor) != set(ready['donor_receipts'])):
        raise ValueError('The final anatomical inventory is incomplete.')
    return counts


def require_valid_composition(counts):
    # Apply before any plot selection, finite-area check, graph eligibility or object-class filter.
    conflicts = counts.loc[counts.intra_cells.gt(0) & counts.intra_macrophages.eq(counts.intra_cells)]
    if len(conflicts):
        objects = ', '.join(f'{r.donor} {r.object_name}' for r in conflicts.itertuples())
        raise ValueError(f'{len(conflicts)} retained endocrine objects have only macrophages '
                         f'among their counted intra cells: {objects}')
