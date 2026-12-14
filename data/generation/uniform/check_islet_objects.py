#!/usr/bin/env python3
"""Check whole-cell fits and the disposition of every original classifier source.

Compare the native 1b association ledger with archived source and InstanSeg polygons and the final
endocrine objects. Fitted objects must contain their assigned whole cells. Each excluded source must
have zero assigned cells. A missing nucleus does not exclude a segmented whole cell.

    python data/generation/uniform/check_islet_objects.py --out <uniform-root> --images all
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import shapely
from shapely import STRtree
from shapely.geometry import shape

HERE = Path(__file__).resolve().parent
ENDOCRINE = ('Islet', 'EndocrineCluster', 'EndocrineSingle')
FRAGMENT = 'Hormone Fragment'
MEMBER_SHARE = 0.5
EDGE_SHARE = 0.05


def features(path: Path) -> list:
    raw = json.loads(path.read_text())
    return raw['features'] if isinstance(raw, dict) else raw


def valid(g):
    return g if g.is_valid else shapely.make_valid(g)


def check(out: Path, tag: str) -> dict:
    source_path = out / 'script1_outlines' / f'{tag}.geojson'
    cell_path = out / 'cell_geojson' / f'{tag}.geojson'
    audit_path = out / 'instanseg_association' / f'{tag}.json'
    sources = {f['id']: f for f in features(source_path) if
               f['properties'].get('classification', {}).get('name') in ENDOCRINE}
    objects = [f for f in features(out / 'islets' / f'{tag}.geojson') if
               f['properties'].get('classification', {}).get('name') in (*ENDOCRINE, FRAGMENT)]
    originals = features(cell_path)
    cells_by_id = {f['id']: f for f in originals if f['properties'].get('objectType') == 'cell'}
    cell_ids = list(cells_by_id)
    cells = [valid(shape(f['geometry'])) for f in cells_by_id.values()]
    objs = [valid(shape(f['geometry'])) for f in objects]
    classes = [f['properties']['classification']['name'] for f in objects]
    ledger = json.loads(audit_path.read_text())
    with source_path.open('rb') as fh:
        source_hash = hashlib.file_digest(fh, 'sha256').hexdigest()
    archive_path = out / ledger['inputs']['source_archive']
    with archive_path.open('rb') as fh:
        archived_hash = hashlib.file_digest(fh, 'sha256').hexdigest()
    with cell_path.open('rb') as fh:
        cell_hash = hashlib.file_digest(fh, 'sha256').hexdigest()
    receipt = json.loads((out / 'provenance' / tag / '0.json').read_text())
    instanseg = receipt['step_result']['details']['instanseg']
    inputs = ledger['inputs']
    invalid_inputs = (inputs['tag'] != tag or inputs['source_geojson_sha256'] != source_hash or archived_hash != source_hash
                      or inputs['cell_geojson_sha256'] != cell_hash or inputs['detections'] != len(originals)
                      or receipt['step'] != '0' or receipt['tag'] != tag or receipt['status'] != 'pass'
                      or inputs['instanseg_attempt'] != receipt['attempt_id'] or receipt['counts']['detections'] != len(originals)
                      or receipt['step_result']['ok'] is not True or receipt['step_result']['details']['detections'] != len(originals)
                      or instanseg['objects'] != len(originals) + receipt['step_result']['details'].get('duplicates_dropped', 0)
                      or instanseg['tiles'] < 1 or instanseg['failed_tiles'] != 0 or instanseg['interrupted'] is not False)
    rows = ledger['sources']
    invalid = set()
    owners, expected_outputs = {}, {}
    excluded_empty = excluded_competing = 0
    for source, row in rows.items():
        candidates, assigned, outputs = (set(row[k]) for k in ('candidate_cell_uuids', 'assigned_cell_uuids', 'output_uuids'))
        if not candidates <= cells_by_id.keys() or not assigned <= candidates or len(assigned) != len(row['assigned_cell_uuids']):
            invalid.add(source)
        no_nucleus = {i for i in assigned if i in cells_by_id and not cells_by_id[i].get('nucleusGeometry')}
        if set(row['assigned_without_nucleus']) != no_nucleus:
            invalid.add(source)
        for i in assigned:
            if i in owners:
                invalid.update([source, owners[i]])
            owners[i] = source
        per_output = row['output_cell_uuids']
        if set(per_output) != outputs:
            invalid.add(source)
        per_output_ids = [cid for ids in per_output.values() for cid in ids]
        if set(per_output_ids) != assigned or len(per_output_ids) != len(assigned):
            invalid.add(source)
        for output, ids in per_output.items():
            if output in expected_outputs:
                invalid.add(source)
            expected_outputs[output] = (source, set(ids))
        if row['status'] == 'fitted':
            if not assigned or source not in outputs:
                invalid.add(source)
        elif row['status'] == 'excluded_no_candidate' and not candidates and not assigned and not outputs:
            excluded_empty += 1
        elif row['status'] == 'excluded_competing_assignment' and candidates and not assigned and not outputs:
            excluded_competing += 1
        else:
            invalid.add(source)
    for source, row in rows.items():
        if row['status'] == 'excluded_competing_assignment' and not set(row['candidate_cell_uuids']) <= owners.keys():
            invalid.add(source)
    cells = np.asarray(cells, dtype=object)
    cell_tree = STRtree(cells)
    # QuPath's GeoJSON rounds to 0.01 px. Verify exclusions independently using overlaps that
    # remain when both exported polygons shrink by the maximum coordinate-rounding distance.
    for source, row in rows.items():
        if not row['status'].startswith('excluded_') or source not in sources:
            continue
        outline = valid(shape(sources[source]['geometry']))
        interior = outline.buffer(-0.011)
        robust = {cell_ids[i] for i in cell_tree.query(outline, predicate='intersects')
                  if interior.intersection(cells[i].buffer(-0.011)).area > 0}
        candidates = set(row['candidate_cell_uuids'])
        if not robust <= candidates:
            invalid.add(source)
        for cid in candidates & cells_by_id.keys():
            if outline.distance(valid(shape(cells_by_id[cid]['geometry']))) > 0.022:
                invalid.add(source)
    cell_area = shapely.area(cells)
    o_idx, c_idx = cell_tree.query(np.asarray(objs, dtype=object), predicate='intersects')
    share = shapely.area(shapely.intersection(np.asarray(objs, dtype=object)[o_idx], cells[c_idx])) / cell_area[c_idx]
    keep = share > EDGE_SHARE
    o_idx, c_idx, share = o_idx[keep], c_idx[keep], share[keep]
    members = np.bincount(o_idx[share >= MEMBER_SHARE], minlength=len(objs))
    holders = np.bincount(c_idx, minlength=len(cells))
    classes = np.asarray(classes)
    cut = (share < 1 - EDGE_SHARE)
    seen_outputs = set()
    actual_members = [set() for _ in objects]
    for obj, cell in zip(o_idx[share >= MEMBER_SHARE], c_idx[share >= MEMBER_SHARE]):
        actual_members[obj].add(cell_ids[cell])
    for f, member_ids in zip(objects, actual_members):
        uid, props = f['id'], f['properties']
        source, assigned = expected_outputs.get(uid, (None, set()))
        if uid in seen_outputs or not source or not assigned or assigned != member_ids:
            invalid.add(uid)
        seen_outputs.add(uid)
        metadata, counts = props.get('metadata', {}), props.get('measurements', {})
        if (metadata.get('Whole-cell fit source UUID') != source or metadata.get('Whole-cell fit status') != 'fitted'
                or counts.get('Whole cells') != len(assigned) or counts.get('Assigned cells without nucleus') !=
                sum(not cells_by_id[i].get('nucleusGeometry') for i in assigned if i in cells_by_id)):
            invalid.add(uid)
    return {
        'image': tag, 'objects': len(objs), 'hormone_fragments': int((classes == FRAGMENT).sum()),
        'excluded_no_candidate': excluded_empty, 'excluded_competing_assignment': excluded_competing,
        'invalid_input_evidence': int(invalid_inputs), 'invalid_dispositions': len(invalid),
        'unreconciled_source_uuids': len(sources.keys() ^ rows.keys()),
        'unreconciled_output_uuids': len(seen_outputs ^ expected_outputs.keys()),
        'incomplete_association_audit': int(ledger['status'] != 'complete'),
        'objects_without_a_whole_cell': int((members == 0).sum()),
        'cells_in_two_or_more_objects': int((holders >= 2).sum()),
        'cells_cut_by_an_object_edge': int(np.unique(c_idx[cut]).size),
        'singles_not_one_cell': int(((classes == 'EndocrineSingle') & (members != 1)).sum()),
        'clusters_or_islets_with_one_cell_or_none': int((np.isin(classes, ['EndocrineCluster', 'Islet']) & (members < 2)).sum()),
    }



def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--out', type=Path, required=True)
    ap.add_argument('--images', nargs='+', required=True, help='image names or "all"')
    ap.add_argument('--cohort', type=Path, default=HERE / 'cohort.csv')
    ap.add_argument('--csv', type=Path, default=None, help='also write the table here')
    a = ap.parse_args()
    tags = [r['image_name'] for r in csv.DictReader(a.cohort.open())] if a.images == ['all'] else a.images
    rows, missing = [], []
    for tag in tags:
        if not (a.out / 'islets' / f'{tag}.geojson').is_file():
            missing.append(tag)
            print(f'{tag}: no islet objects exported', flush=True)
            continue
        try:
            rows.append(check(a.out, tag))
        except (OSError, ValueError, KeyError, TypeError) as exc:
            print(f'{tag}: association evidence missing or invalid: {exc}', flush=True)
            missing.append(tag)
            continue
        print(json.dumps(rows[-1]), flush=True)
    if a.csv and rows:
        with a.csv.open('w', newline='') as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
    counts = {'image', 'objects', 'excluded_no_candidate', 'excluded_competing_assignment'}
    bad = missing + [r['image'] for r in rows if any(value for key, value in r.items() if key not in counts)]
    print(f'{len(tags) - len(bad)} of {len(tags)} images pass' + (f'; failing: {bad}' if bad else ''))
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
