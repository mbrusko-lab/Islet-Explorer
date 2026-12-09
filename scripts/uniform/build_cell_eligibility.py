"""Build the December 2026 endpoint-specific cohort from the verified v33 cell inventory."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

import sys

sys.path.insert(0, str(Path(__file__).resolve().parent / 'typing'))
import codex_typing as CT
from redsea_cells import ALIGN_MIN_R, geometry_qc


def build(audit, dest):
    census = pd.read_csv(audit / 'donor_census.csv').set_index(
        'image', verify_integrity=True
    )
    cohort = {r['image_name'] for r in CT.cohort_rows()}
    if set(census.index) != cohort:
        raise ValueError('Cohort differs from the audited donors')
    conflicts = pd.read_parquet(
        audit / 'marker_conflict_detail.parquet',
        columns=['object_id', 'donor', 'rule', 'disposition'],
    )
    conflicts = conflicts.loc[conflicts.disposition.eq('marker conflict')]
    corrected = pd.read_parquet(audit / 'conflict_marker_evidence.parquet')
    corrected = corrected.loc[
        corrected.positive_changed_HLADR | corrected.positive_changed_PDPN
    ]
    summary, queue = [], []
    for sub in ['eligibility', 'native_updates']:
        (dest / sub).mkdir(parents=True, exist_ok=True)
    for tag, benchmark in census.iterrows():
        src = pd.read_parquet(audit / 'ledger' / f'{tag}.parquet')
        if not src.index.is_unique or len(src) != benchmark.objects_detected:
            raise ValueError(f'{tag}: source UUID inventory differs')
        raw = (
            src[['x_um', 'y_um', 'area_um2', 'solidity']]
            .rename(
                columns={
                    'x_um': 'Centroid X µm',
                    'y_um': 'Centroid Y µm',
                    'area_um2': 'Cell: Area µm^2',
                    'solidity': 'Cell: Solidity',
                }
            )
            .rename_axis('Object ID')
            .reset_index()
        )
        qc, _ = geometry_qc(
            src.index.to_numpy(),
            src.has_native_nucleus.to_numpy(bool),
            raw,
            src.cell_area_px.to_numpy(),
            src.nucleus_area_px.to_numpy(),
        )
        qc = qc.set_index('object_id', verify_integrity=True)
        new = qc.join(
            src[
                [
                    'v33_class',
                    'x_um',
                    'y_um',
                    'area_um2',
                    'islet_num',
                    'endocrine_object_class',
                    'has_native_nucleus',
                    'disposition',
                    'reason_set',
                    'phenotype',
                ]
            ]
        ).rename(
            columns={
                'disposition': 'prior_disposition',
                'reason_set': 'prior_reason_set',
                'phenotype': 'prior_phenotype',
            }
        )
        eligible = new.qc_typing_eligible
        previous = new.prior_disposition.eq('analyzed')
        if (~eligible & previous).any():
            raise ValueError(f'{tag}: previously analyzed cell lost eligibility')
        conflict = new.prior_disposition.eq('marker conflict')
        rules = (
            conflicts.loc[conflicts.donor.eq(tag)]
            .set_index('object_id', verify_integrity=True)
            .rule
        )
        if set(new.index[conflict]) != set(rules.index) or not eligible[conflict].all():
            raise ValueError(f'{tag}: conflict rule join or eligibility differs')
        new['phenotype'] = new.prior_phenotype.replace(
            {'Panel undected': 'Panel undetected'}
        )
        added = eligible & ~previous
        new.loc[added, 'phenotype'] = CT.UNRESOLVED_IDENTITY
        new['typing_route'] = np.select(
            [~eligible, previous, conflict, ~new.has_native_nucleus],
            [
                'geometry_excluded',
                'prior_reviewed_call',
                'marker_conflict',
                'missing_nuclear_outline',
            ],
            default='area_floor',
        )
        new['prior_conflict_rule'] = rules.reindex(new.index)
        new['physical_marker_call_changed'] = new.index.isin(
            corrected.loc[corrected.donor.eq(tag), 'object_id']
        )
        new['case_id'] = int(tag.split('_')[1])
        new['donor'] = tag
        assert new.phenotype.notna().equals(eligible)
        assert (new.qc_nucleus_eligible == (eligible & new.has_native_nucleus)).all()
        assert not (new.qc_nucleus_eligible & new.nucleus_area_px.le(0)).any()
        assert (
            new.loc[eligible, 'area_um2'] >= CT.GEOMETRY_QC['min_cell_area_um2']
        ).all()
        new.to_parquet(dest / 'eligibility' / f'{tag}.parquet', compression='zstd')
        work = new.loc[
            added,
            [
                'donor',
                'case_id',
                'typing_route',
                'prior_conflict_rule',
                'physical_marker_call_changed',
                'qc_nucleus_eligible',
                'area_um2',
                'x_um',
                'y_um',
                'islet_num',
                'endocrine_object_class',
            ],
        ]
        queue.append(work.reset_index())
        update = new[
            [
                'v33_class',
                'qc_typing_eligible',
                'qc_nucleus_eligible',
                'typing_route',
                'qc_reasons',
                'prior_conflict_rule',
            ]
        ]
        update.to_csv(
            dest / 'native_updates' / f'{tag}.tsv.gz', sep='\t', compression='gzip'
        )
        tally = new.typing_route.value_counts()
        summary.append(
            dict(
                donor=tag,
                original=len(new),
                previously_analyzed=int(previous.sum()),
                physical_and_typing=int(eligible.sum()),
                nucleus_eligible=int(new.qc_nucleus_eligible.sum()),
                geometry_excluded=int((~eligible).sum()),
                unresolved_added=int(added.sum()),
                area_floor=int(tally.get('area_floor', 0)),
                missing_outline=int(tally.get('missing_nuclear_outline', 0)),
                marker_conflict=int(tally.get('marker_conflict', 0)),
                tissue_mm2=benchmark.tissue_area_mm2,
                physical_cells_per_mm2=eligible.sum() / benchmark.tissue_area_mm2,
            )
        )
    pd.concat(queue, ignore_index=True).to_parquet(
        dest / 'typing_queue.parquet', index=False, compression='zstd'
    )
    counts = pd.DataFrame(summary)
    counts.to_csv(dest / 'donor_counts.csv', index=False)
    totals = {
        k: int(counts[k].sum())
        for k in counts.columns
        if k not in ['donor', 'tissue_mm2', 'physical_cells_per_mm2']
    }
    record = dict(
        donors=len(counts),
        geometry_qc=CT.GEOMETRY_QC,
        source_audit=str(audit.resolve()),
        **totals,
    )
    (dest / 'eligibility_summary.json').write_text(json.dumps(record, indent=2) + '\n')
    print(json.dumps(record, indent=2))


def verify_measurements(dest):
    rows = []
    for file in sorted((dest / 'eligibility').glob('*.parquet')):
        record = json.loads(
            (dest / 'typing/redsea' / file.with_suffix('.json').name).read_text()
        )
        if record['geometry_qc'].get('config') != CT.GEOMETRY_QC:
            raise ValueError(f'{file.stem}: stale measurement settings')
        d = pd.read_parquet(file)
        measurements = pd.read_parquet(dest / 'typing/redsea' / file.name).set_index(
            'object_id', verify_integrity=True
        )
        if set(d.index) != set(measurements.index):
            raise ValueError(f'{file.stem}: measurement UUID inventory differs')
        r = measurements.loc[d.index]
        for col in [
            'qc_analysis_eligible',
            'qc_typing_eligible',
            'qc_nucleus_eligible',
            'qc_estimation_eligible',
            'qc_spillover_context_eligible',
            'qc_reasons',
            'qc_flags',
            'cell_area_px',
            'nucleus_area_px',
        ]:
            np.testing.assert_array_equal(r[col], d[col], err_msg=f'{file.stem}: {col}')
        missing = r.qc_typing_eligible & ~r.qc_nucleus_eligible
        alignment = record['alignment_check']
        correlations = [alignment['per_channel'][c]['r'] for c in record['channels']]
        if not np.isfinite(correlations).all() or min(correlations) < ALIGN_MIN_R:
            raise ValueError(f'{file.stem}: raw image channel alignment failed')
        np.testing.assert_allclose(min(correlations), alignment['min_r'])
        if (
            r.loc[missing, 'Nucleus__n_px'].ne(0).any()
            or r.loc[missing, 'Cytoplasm__n_px'].notna().any()
        ):
            raise ValueError(
                f'{file.stem}: unavailable compartment has unexpected pixel support'
            )
        for c in record['channels']:
            for comp in ['Cell', 'Membrane']:
                if not np.isfinite(r.loc[missing, comp + '__' + c]).all():
                    raise ValueError(f'{file.stem}: missing {comp} signal for {c}')
            for comp in ['Nucleus', 'Cytoplasm']:
                if r.loc[missing, comp + '__' + c].notna().any():
                    raise ValueError(f'{file.stem}: unexpected {comp} reading for {c}')
        rows.append(
            dict(
                donor=file.stem,
                matched_UUIDs=len(d),
                eligible_missing_outline=int(missing.sum()),
                measured_channels=len(record['channels']),
                minimum_alignment_r=record['alignment_check']['min_r'],
            )
        )
    out = pd.DataFrame(rows)
    if set(out.donor) != {r['image_name'] for r in CT.cohort_rows()}:
        raise ValueError('Incomplete measured cohort')
    counts = pd.read_csv(dest / 'donor_counts.csv').set_index('donor').loc[out.donor]
    np.testing.assert_array_equal(out.matched_UUIDs, counts.original)
    np.testing.assert_array_equal(out.eligible_missing_outline, counts.missing_outline)
    out.to_csv(dest / 'measurement_verification.csv', index=False)


def summarize_review(dest):
    """Reconcile the saved native project with the independent eligibility tables."""
    counts = pd.read_csv(dest / 'donor_counts.csv').set_index(
        'donor', verify_integrity=True
    )
    queue = pd.read_parquet(dest / 'typing_queue.parquet')
    if queue.duplicated(['donor', 'object_id']).any():
        raise ValueError('Duplicate cell in typing queue')
    cohort = {r['image_name'] for r in CT.cohort_rows()}
    if set(counts.index) != cohort or set(queue.donor) != cohort:
        raise ValueError('Donors differ between review, eligibility table and worklist')
    annotations = 0
    for donor, row in counts.iterrows():
        native = json.loads(
            (dest / 'native_verification' / f'{donor}.json').read_text()
        )
        classes = native['classes']
        work = queue.loc[queue.donor.eq(donor)].set_index('object_id')
        ledger = pd.read_parquet(
            dest / 'eligibility' / f'{donor}.parquet',
            columns=['phenotype', 'qc_typing_eligible', 'qc_nucleus_eligible'],
        )
        unresolved = ledger.phenotype.eq(CT.UNRESOLVED_IDENTITY)
        if (
            native['donor'] != donor
            or sum(classes.values()) != row.original
            or classes.get(CT.UNRESOLVED_IDENTITY, 0) != row.unresolved_added
            or classes.get('Excluded - cell QC', 0) != row.geometry_excluded
            or set(ledger.index[unresolved]) != set(work.index)
            or classes.get('Conflicting markers - excluded', 0)
            or ledger.qc_typing_eligible.sum() != row.physical_and_typing
            or ledger.qc_nucleus_eligible.sum() != row.nucleus_eligible
        ):
            raise ValueError(f'{donor}: saved review and cohort counts differ')
        annotations += native['annotations']
    result = dict(
        donors=len(cohort),
        cell_UUIDs=int(counts.original.sum()),
        annotation_UUIDs=int(annotations),
        unresolved_worklist=len(queue),
        prior_conflict_rules=queue.prior_conflict_rule.value_counts().to_dict(),
        prior_conflicts_with_corrected_positivity=int(
            (
                queue.physical_marker_call_changed
                & queue.typing_route.eq('marker_conflict')
            ).sum()
        ),
    )
    (dest / 'review_verification.json').write_text(json.dumps(result, indent=2) + '\n')
    plot_eligibility(counts, dest / 'eligibility_change.png')


def plot_eligibility(counts, output):
    import matplotlib

    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.ticker import PercentFormatter

    counts = counts.loc[
        (counts.physical_and_typing / counts.original).sort_values().index
    ]
    totals = counts.sum(numeric_only=True)
    figure, (cohort, donors) = plt.subplots(
        1, 2, figsize=(12, 7), gridspec_kw={'width_ratios': [1, 1.15]}
    )
    figure.subplots_adjust(left=0.08, right=0.97, top=0.81, bottom=0.13, wspace=0.49)
    figure.suptitle(
        'More cells qualify for typing than for nuclear analysis',
        x=0.06,
        y=0.96,
        ha='left',
        fontsize=20,
        weight='bold',
        color='#172e40',
    )
    figure.text(
        0.06,
        0.89,
        f'{int(totals.original):,} segmented cells across {len(counts)} donors',
        color='#556876',
        fontsize=12,
    )
    fields = ['previously_analyzed', 'nucleus_eligible', 'physical_and_typing']
    labels = ['Previous analysis', 'New · nuclear analysis', 'New · typing']
    colors = ['#8a9aa4', '#53658c', '#087f7b']
    shares = totals[fields] / totals.original
    cohort.barh([2, 1, 0], shares, color=colors, height=0.27)
    for y, (field, share, label) in enumerate(zip(fields, shares, labels)):
        cohort.text(0, 2 - y + 0.23, label, fontsize=11, weight='bold')
        cohort.text(
            0.02,
            2 - y,
            f'{int(totals[field]):,}   ({share:.1%})',
            color='white',
            va='center',
            fontsize=10,
            weight='bold',
        )
    cohort.set(
        yticks=[], ylim=(-0.5, 2.6), xlim=(0, 1), xlabel='Share of all segmented cells'
    )
    cohort.xaxis.set_major_formatter(PercentFormatter(1))
    cohort.set_title('Cohort totals', loc='left', pad=12)
    for y, (donor, row) in enumerate(counts.iterrows()):
        values = row[fields].to_numpy(float) / row.original
        donors.plot([values[0], values[-1]], [y, y], color='#c6cfd4', lw=1.8, zorder=1)
        donors.scatter(values, [y] * 3, color=colors, s=25, zorder=2)
    donors.set(
        yticks=range(len(counts)),
        yticklabels=counts.index,
        xlabel='Share of donor detections',
    )
    donors.tick_params(axis='y', labelsize=8)
    donors.xaxis.set_major_formatter(PercentFormatter(1))
    donors.set_title('Eligibility by donor', loc='left', pad=12)
    for axis in [cohort, donors]:
        axis.spines[['top', 'right', 'left']].set_visible(False)
        axis.tick_params(axis='y', length=0)
        axis.grid(axis='x', alpha=0.16)
        axis.set_axisbelow(True)
    figure.text(
        0.08,
        0.043,
        'Colors identify the same three cohorts in both panels. Typing includes unresolved identities.',
        fontsize=10,
        color='#556876',
    )
    figure.savefig(output, dpi=180, facecolor='white')
    plt.close(figure)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        '--audit', type=Path, default=Path('output/cell_exclusion_audit_20261202')
    )
    parser.add_argument(
        '--out', type=Path, default=Path('data/development/cell-eligibility-20261202')
    )
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument('--verify-measurements', action='store_true')
    modes.add_argument('--verify-review', action='store_true')
    args = parser.parse_args()
    if args.verify_measurements:
        verify_measurements(args.out)
    elif args.verify_review:
        summarize_review(args.out)
    else:
        build(args.audit, args.out)
