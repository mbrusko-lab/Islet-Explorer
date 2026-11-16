"""Metadata contracts only; no synthetic typing or image evidence."""
import sys
from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'uniform'))
import assemble_uniform as assembly
from composition_embedding import endocrine_labels


def test_legacy_and_current_macrophage_profiles_share_counts_and_frequencies(tmp_path):
    profiles = assembly.CT.macrophage_labels()
    assert profiles == ['Macrophage_LGALS3+', 'Macrophage_LGALS3-']
    rules = pd.read_csv(assembly.HERE / 'app_phenotype_rules.csv').fillna('')
    macrophages = rules[rules.label.str.contains('Macrophage_')].set_index('label')
    assert macrophages.index.tolist() == profiles
    assert macrophages.any_positive.tolist() == ['CD68|CD163'] * 2
    assert macrophages.all_positive.tolist() == ['CD45|LGALS3', 'CD45']
    assert macrophages.all_negative.tolist() == ['', 'LGALS3']

    # Each Gal3 sign occurs in nine marker profiles and both spellings of the Gal3-only label.
    saved = [head + label + suffix for head in ('CD68+CD163+', 'CD68+CD163-', 'CD68-CD163+')
             for label in profiles for suffix in ('CD4+', 'CD4-', '')] + [
                 'Macrophage_Gal3+', 'Macrophage_Gal3-', *profiles, 'CD4 Tcell']
    cd4_flags = [1, 0, 1] * 6 + [0, 1, 0, 1, 1]
    folder = tmp_path / 'typing' / 'identity'
    folder.mkdir(parents=True)
    pd.DataFrame({'object_id': range(len(saved)), 'label': saved, 'compartment': 'Hematopoietic',
                  'lineage': ['Myeloid'] * 22 + ['T'], 'named_by': ['CD68;CD163'] * 22 + ['CD4'],
                  'status': '', 'pos__CD4': cd4_flags}).to_parquet(folder / 'test.parquet')
    cells = assembly.read_app_identity(tmp_path, 'test')
    assert cells.label.tolist() == [label for label in profiles for _ in range(3)] * 3 + profiles * 2 + ['CD4 Tcell']
    assert cells.pos__CD4.tolist() == cd4_flags
    groups = assembly.label_groups(tmp_path, [{'image_name': 'test'}])
    assert set(groups['macrophages']) == set(profiles)
    assert set(groups['immune']) == set(profiles) | {'CD4 Tcell'}
    assert groups['frequencies'] == pytest.approx({**dict.fromkeys(profiles, 11 / 23), 'CD4 Tcell': 1 / 23})


def test_resolved_group_uses_the_actual_four_name_registry_without_status_inference():
    lab = assembly.ID.labels_table(assembly.RG.load())
    names = list(assembly.NAMED_ENDOCRINE)
    group = assembly.endocrine_group(lab, names + ['Unclassified', 'Exocrine'], {},
                                    assembly.RESOLVED_COMPONENT_SCHEMA)
    assert set(group) == set(names)
    assert len(group) == 4
    assert 'Unclassified' not in group
    for missing in names:
        with pytest.raises(ValueError, match='all four'):
            assembly.endocrine_group(lab, [x for x in names if x != missing], {},
                                     assembly.RESOLVED_COMPONENT_SCHEMA)
    for unresolved in ('Islet', 'EndocrineCluster', 'EndocrineSingle', 'Endocrine'):
        with pytest.raises(ValueError, match='unnamed'):
            assembly.endocrine_group(lab, names + [unresolved], {}, assembly.RESOLVED_COMPONENT_SCHEMA)


def test_historical_group_is_preserved():
    lab = assembly.ID.labels_table(assembly.RG.load())
    names = list(assembly.NAMED_ENDOCRINE)
    comp = {label: {('Epithelial', 'Endocrine')} for label in names}
    labels = names + list(assembly.ENDOCRINE_STARTS) + ['Islet', 'Tissue']
    assert assembly.endocrine_group(lab, labels, comp, 'uniform.component_selection/1') == labels[:-2]


def test_resolved_embedding_rejects_an_unnamed_or_missing_denominator_member():
    names = list(assembly.NAMED_ENDOCRINE)
    source = SimpleNamespace(uns={'endocrine_group_contract': 'named_four/1', 'endocrine_labels': names})
    assert endocrine_labels(source) == names
    for labels in (names + ['Unclassified'], names[:-1], names[:-1] + ['EndocrineSingle']):
        source.uns['endocrine_labels'] = labels
        with pytest.raises(ValueError, match='exactly the four'):
            endocrine_labels(source)
