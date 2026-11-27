"""Reconcile v28 object IDs, regional counts, Singles and graph coverage against a frozen-geometry candidate."""
import argparse
import gzip
import json
from pathlib import Path
import subprocess
import sys

import anndata as ad
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'app/shiny_app/python'))
import paga_pseudotime as engine


def table(root, name, key):
    return pd.read_csv(root / (name + '.csv')).set_index(key, verify_integrity=True).sort_index()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('baseline', 'candidate', 'output'):
        p.add_argument(name, type=Path)
    p.add_argument('--graph-python', default=sys.executable, help='Python environment used by the staged app')
    args = p.parse_args()
    old, new = args.baseline, args.candidate
    args.output.mkdir(exist_ok=True, parents=True)
    lookup = table(old, 'islet_spatial_lookup', 'combined_islet_id')
    pd.testing.assert_frame_equal(lookup, table(new, 'islet_spatial_lookup', 'combined_islet_id'))
    assert lookup.object_class.value_counts().to_dict() == {'EndocrineCluster': 3385, 'Islet': 1468}
    retained_ids = set(lookup.index)
    census = table(new, 'census', 'case_id')
    old_census = table(old, 'census', 'case_id')
    cols = [c for c in census if c.startswith('singles') or c in ('objects', 'objects_paired', 'islets', 'clusters', 'analysed')]
    pd.testing.assert_frame_equal(census[cols], old_census[cols])
    assert len(census) == 20 and census.singles_analysed.sum() == 4761 and census.singles_in_peri_bands.sum() == 1199
    for cid in census.index:
        path = Path('cell_types') / f'{cid}.parquet'
        pd.testing.assert_frame_equal(pd.read_parquet(new / path), pd.read_parquet(old / path))
        path = Path('gson') / f'{cid:04d}.geojson.gz'
        with gzip.open(old / path) as before, gzip.open(new / path) as after:
            while block := before.read(1024**2):
                assert block == after.read(len(block)), path
            assert not after.read(1)
    features = table(new, 'barlow_islet_features', 'islet_id')
    nbr = table(new, 'neighborhood_metrics', 'islet_id')
    previous = table(old, 'neighborhood_metrics', 'islet_id')
    assert set(previous.index) == set(table(old, 'barlow_islet_features', 'islet_id').index)
    assert set(nbr.index) == set(features.index) == retained_ids
    pd.testing.assert_frame_equal(nbr.loc[previous.index], previous)
    restored = ~lookup.index.isin(previous.index)
    assert restored.sum() == 57
    assert {f.stem for f in (new / 'cells').glob('*.csv')} == retained_ids
    for key, row in features.iterrows():
        cells = pd.read_csv(new / 'cells' / (key+'.csv'), usecols=['cell_region'])
        assert sum(cells.cell_region == 'core') == row.total_cells_core
        assert sum(cells.cell_region == 'peri') == row.total_cells_peri
    assert nbr[nbr.total_cells_core == 0].immune_frac_core.isna().all()
    assert nbr[nbr.total_cells_peri == 0].immune_frac_peri.isna().all()
    assert (features[features.n_endocrine_core == 0].filter(regex='^(core|peri)_').isna().all().all())
    report = lookup[['case_id', 'object_class']].join(features[['total_cells_core', 'total_cells_peri', 'n_endocrine_core']])
    report['restored_from_v28'] = restored
    report['region_coverage'] = np.select([(report.total_cells_core == 0) & (report.total_cells_peri == 0),
                                            report.total_cells_core == 0, report.total_cells_peri == 0],
                                           ['both empty', 'empty core', 'empty peri'], 'both measured')
    for fname in ('islet_explorer.h5ad', 'adata_ins_root.h5ad'):
        a = ad.read_h5ad(new / fname, backed='r')
        obs = a.obs.set_index('combined_islet_id', verify_integrity=True).loc[report.index]
        assert a.n_obs == len(report)
        finite = np.isfinite(obs[['leiden_umap_1', 'leiden_umap_2']]).all(axis=1)
        assert np.array_equal(finite, report.n_endocrine_core > 0)
        assert 'GADA' not in obs and not any(k.endswith('AAb_GADA') for k in a.uns)
        a.file.close()
    report['composition_result'] = np.where(finite, 'placed', 'no core endocrine cells')
    code = """import json, sys
sys.path.insert(0, sys.argv[1])
import paga_pseudotime as engine
engine._FEATURES_CSV = sys.argv[2]
print(json.dumps(engine.compute()))
"""
    run = subprocess.run([args.graph_python, '-c', code, str(Path(engine.__file__).parent),
                          str(new / 'barlow_islet_features.csv')], check=True, stdout=subprocess.PIPE, text=True)
    fit = json.loads(run.stdout.splitlines()[-1])
    if 'error' in fit:
        raise ValueError(fit['error'])
    fitted = pd.DataFrame({k:fit[k] for k in ('islet_id', 'pseudotime', 'fa_1', 'fa_2', 'leiden')}).set_index('islet_id')
    report = report.join(fitted)
    report['trajectory_result'] = np.select([report.n_endocrine_core == 0, report.pseudotime.isna()],
                                             ['no core endocrine cells', 'no finite diffusion coordinate'], 'placed')
    assert report.loc[report.n_endocrine_core == 0, 'pseudotime'].isna().all()
    assert report.loc[(report.total_cells_core == 1) & (report.n_endocrine_core == 1), 'pseudotime'].notna().any()
    report.to_csv(args.output / 'object_results.csv')
    report[restored].to_csv(args.output / 'restored_objects.csv')
    summary = dict(trajectory_layout=fit['layout_key'], objects=len(report), restored=int(restored.sum()), donors=len(census),
                   composition=report.composition_result.value_counts().to_dict(),
                   trajectory=report.trajectory_result.value_counts().to_dict(),
                   by_coverage=report.region_coverage.value_counts().to_dict(),
                   singles=int(census.singles_analysed.sum()), singles_in_bands=int(census.singles_in_peri_bands.sum()))
    (args.output / 'summary.json').write_text(json.dumps(summary, indent=2)+'\n')
    print(json.dumps(summary))


if __name__ == '__main__':
    main()
