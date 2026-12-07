"""Reconstruct v33 object measurements from the final cell and membership records."""
import numpy as np
import pandas as pd

CELL = 'cell_uuid'
OBJECT = 'endocrine_object_uuid'


def require(condition, message):
    if not condition:
        raise ValueError(message)


def compare(measured, expected, name):
    a = measured.to_numpy(dtype=float, na_value=np.nan)
    b = expected.to_numpy(dtype=float, na_value=np.nan)
    match = np.isclose(a, b, rtol=1e-10, atol=1e-10, equal_nan=True)
    if not match.all():
        raise ValueError(f'{name} disagrees with final cells for {(~match).sum()} objects, including {measured.index[~match][:4].tolist()}')


def verify_memberships(cells, objects, members, retired=(), removed_cells=()):
    require(cells.index.is_unique and objects.index.is_unique, 'Duplicate cell or object key')
    require(not objects.index.isin(retired).any(), 'Retired object in final inventory')
    require(not cells.index.isin(removed_cells).any(), 'Removed cell in final inventory')
    require(members.region.isin(['core', 'peri']).all(), 'Unknown region')
    require(not members.duplicated([CELL, OBJECT]).any(), 'Duplicate membership')
    require(members[CELL].isin(cells.index).all(), 'Membership refers to a removed cell')
    require(members[OBJECT].isin(objects.index).all(), 'Membership refers to a retired object')
    for field in ['assigned_core_uuid', 'display_parent']:
        require(cells[field].dropna().isin(objects.index).all(), f'Retired or missing parent in {field}')
    core = members.loc[members.region.eq('core')].set_index(CELL)[OBJECT].sort_index()
    current = cells.assigned_core_uuid.dropna().sort_index()
    require(core.index.is_unique and core.index.equals(current.index) and
            np.array_equal(core, current), 'Final core parents differ from memberships')
    for field in ['edge_adjusted_physical_eligible', 'edge_adjusted_nucleus_eligible']:
        require(np.array_equal(members[field], members[CELL].map(cells[field])), 'Stale membership '+field)
    require(np.array_equal(members.core_complete, members[OBJECT].map(objects.corrected_core_complete)),
            'Membership inherited a superseded core eligibility')
    singles = objects.index[objects.new_class.eq('EndocrineSingle')]
    peri = members.loc[members.region.eq('peri')]
    require(not peri[OBJECT].isin(singles).any(), 'A Single owns a rim')
    require(not peri[CELL].isin(current.loc[~current.isin(singles)].index).any(),
            'A cell in an islet or cluster core also contributes to a rim')


def verify_counts(cells, objects, members, policy):
    single = objects.new_class.eq('EndocrineSingle')
    for region in ('core', 'peri'):
        rows = members.loc[members.region.eq(region)]
        ids, parents = rows[CELL], rows[OBJECT]
        physical = ids.map(cells.edge_adjusted_physical_eligible)

        def count(field, selection):
            expected = parents.loc[selection].value_counts().reindex(objects.index, fill_value=0)
            if region == 'peri':
                expected = expected.mask(single)
            compare(objects[field], expected, field)
            return expected

        if region == 'core':
            count('reviewed_core_cells_all', np.ones(len(rows), dtype=bool))
        count('pre_edge_physical_'+region, ids.map(cells.qc_typing_eligible))
        denominator = count('physical_'+region, physical)
        label, broad = ids.map(cells.phenotype), ids.map(cells.public_broad_class)
        assigned = ids.map(cells.subtype_status).eq('assigned')
        for column in objects:
            if column.startswith(region+'_count__'):
                name = column.split('__', 1)[1]
                selected = physical & label.eq(name)
                if name in policy['terminal_to_native']:
                    selected &= assigned
                count(column, selected)
            for part, selected in [('_broad_count__', physical), ('_broad_count_subtype_undetermined__', physical & ~assigned)]:
                if column.startswith(region+part):
                    count(column, selected & broad.eq(column.split('__', 1)[1]))
        immune = count(region+'_known_immune', physical & assigned & broad.eq('Immune'))
        count(region+'_known_endocrine', physical & assigned & broad.eq('Endocrine'))
        compare(objects[region+'_immune_prevalence'], immune.div(denominator.replace(0, np.nan)), region+' immune prevalence')
        ki67 = ids.map(cells.Ki67_pos)
        nuclear = physical & ids.map(cells.edge_adjusted_nucleus_eligible)
        callable_n = count(region+'_callable_ki67', nuclear & ki67.notna())
        positive_n = count(region+'_positive_ki67', nuclear & ki67.eq(1))
        compare(objects[region+'_fraction_ki67'], positive_n.div(callable_n.replace(0, np.nan)), region+' Ki67 fraction')
    pair = ~single & objects.corrected_core_complete & objects.physical_peri.gt(0)
    expected = pair & objects.core_known_endocrine.gt(0)
    compare(objects.eligible_pair_current, expected, 'graph eligibility')
    compare(objects.eligible_pair_complete_peri20, expected & objects.neighborhood_complete_20, 'complete-rim eligibility')
    broad_endo = objects['core_broad_count_subtype_undetermined__Endocrine']
    potential = pair & (objects.core_known_endocrine + objects['core_count__Unresolved identity'] + broad_endo).gt(0)
    compare(objects.eligible_pair_possible_after_review, potential, 'possible graph eligibility')
