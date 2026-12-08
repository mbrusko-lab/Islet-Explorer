"""Nuclear state callability remains explicit when a cell is admitted for typing."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'uniform'))
import assemble_uniform as assembly


def test_nuclear_states_require_a_nuclear_outline_even_with_whole_cell_signal():
    readings = pd.DataFrame(
        {
            'object_id': ['a', 'b', 'c'],
            'qc_nucleus_eligible': [True, False, True],
            'Cell__Ki67': [10.0, 100.0, 0.0],
        }
    )
    levels = pd.DataFrame(
        {'measurement': ['whole_cell'], 'level_log': [1.0]}, index=['Ki67']
    )

    class Registry:
        def measurement(self, marker):
            return 'nucleus' if marker == 'Ki67' else 'whole_cell'

        def markers(self, role):
            return ['Ki67']

        def column(self, marker, measurement):
            return 'Cell__Ki67'

    ident = pd.DataFrame(
        {'object_id': ['b', 'c', 'a'], 'Ki67_pos': pd.array([None, 0, 1], dtype='Int8')}
    )
    flags, _ = assembly.cell_states(ident, readings, levels, Registry(), 'test')
    assert flags.Ki67_pos.isna().tolist() == [True, False, False]
    assert flags.qc_nucleus_eligible.tolist() == [False, True, True]
    assert flags.Ki67_pos.dropna().tolist() == [0, 1]
    ident.loc[0, 'Ki67_pos'] = 0
    with pytest.raises(ValueError, match='differs from identity'):
        assembly.cell_states(ident, readings, levels, Registry(), 'test')


def test_missing_outline_retains_measured_membrane_states():
    readings = pd.DataFrame(
        {'Membrane__CD44': [10.0, np.nan], 'qc_nucleus_eligible': [False, False]}
    )
    result = assembly.ID.state_call(readings, 'Membrane__CD44', 'CD44', 1.0)
    assert result.iloc[0] == 1
    assert pd.isna(result.iloc[1])


def test_calibration_excludes_outline_missing_cells_from_ki67_only(
    tmp_path, monkeypatch
):
    import levels as calibration

    class Registry:
        def measurement(self, marker):
            return 'nucleus' if marker == 'Ki67' else 'whole_cell'

        def measured_markers(self):
            return ['Ki67', 'CD44']

        def candidates(self, marker):
            return ['whole_cell']

        def differentiation(self, marker):
            return None

        def column(self, marker, measurement):
            return 'Cell__' + marker

    reg = Registry()
    keys = ['a', 'b', 'c']
    redsea = tmp_path / 'typing' / 'redsea'
    redsea.mkdir(parents=True)
    (tmp_path / 'cells').mkdir()
    pd.DataFrame(
        {
            'object_id': keys,
            'qc_analysis_eligible': [True] * 3,
            'qc_nucleus_eligible': [True, False, True],
            'Cell__Ki67': [0.0, 100.0, 2.0],
            'Cell__CD44': [1.0, 50.0, 0.0],
        }
    ).to_parquet(redsea / 'test.parquet')
    pd.DataFrame(
        {
            'Object ID': keys,
            'Centroid X µm': [1.0, 2.0, 3.0],
            'Centroid Y µm': [1.0, 2.0, 3.0],
        }
    ).to_parquet(tmp_path / 'cells/test.parquet')
    context = tmp_path / 'context.parquet'
    pd.DataFrame(
        {
            'object_id': keys,
            'context': ['tissue'] * 3,
            'endocrine_object_class': [None] * 3,
            **{c: [0.0] * 3 for c in calibration.OVERLAP.values()},
        }
    ).to_parquet(context)
    monkeypatch.setattr(calibration.CC, 'context_path', lambda *args: context)
    frame = calibration.load(tmp_path, 'test', reg)
    assert pd.isna(frame.loc[1, 'Cell__Ki67'])
    assert frame.loc[1, 'Cell__CD44'] == 50.0
    lv = calibration.level_for(
        frame, reg, 'Ki67', 'whole_cell', 'tissue_p99', 1.0, np.nan
    )
    assert lv['zero_fraction'] == 0.5


def test_assembly_rejects_mixed_endpoint_generations():
    result = {'cell_states': {}}
    with pytest.raises(ValueError, match='Mixed cell eligibility generations'):
        assembly.cell_state_metadata(
            {'a': result, 'b': {**result, 'endpoint_eligibility': True}}
        )
