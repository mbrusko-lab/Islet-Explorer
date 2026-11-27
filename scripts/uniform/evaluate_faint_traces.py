"""Benchmark review candidates on raw-image traces. Unmarked pixels have unknown truth."""
import argparse
from pathlib import Path

import cv2
import numpy as np
import pandas as pd
from PIL import Image

# Smooth at different widths to reflect the scale of each stain's continuous structures.
PARAMS = {'Tissue':(3,45), 'endocrine':(4,80), 'Nerve':(1.3,14), 'Capillary':(1.5,28),
          'Lymphatic':(1.5,28), 'Collagen IV':(1.3,28)}


def propose(raw, baseline, before, tissue, target, threshold):
    sigma, area = PARAMS[target]
    smooth = cv2.GaussianBlur(cv2.medianBlur(raw,3).astype(np.float32),(0,0),sigma)
    # Local contrast above the surrounding broad-scale background includes detached faint segments.
    level = smooth - cv2.GaussianBlur(smooth,(0,0),12)
    m = (level>=threshold) | before
    if target != 'Tissue':
        m &= tissue
    n, labels, stats, _ = cv2.connectedComponentsWithStats(m.astype(np.uint8),8)
    allowed = stats[:,cv2.CC_STAT_AREA] >= area
    allowed[0] = False
    return baseline | allowed[labels]


def compare_objects(before, after):
    na,a = cv2.connectedComponents(before.astype(np.uint8))
    nb,b = cv2.connectedComponents(after.astype(np.uint8))
    pairs = np.unique(np.stack([a[before & after],b[before & after]],axis=1),axis=0)
    a_degree = np.bincount(pairs[:,0],minlength=na)[1:]
    b_degree = np.bincount(pairs[:,1],minlength=nb)[1:]
    return {'added':int(sum(b_degree==0)), 'removed':int(sum(a_degree==0)),
            'merged':int(sum(b_degree>1)), 'split':int(sum(a_degree>1))}


def summarize(df):
    counts = {}
    for k in ('bright','faint','background'):
        d = df[df.reference==k]
        counts[k+'_profiles'] = len(d)
        counts[k+'_hits'] = int(sum(d.covered/d.pixels>=.5))
        counts[k+'_extent'] = d.covered.sum()/d.pixels.sum() if len(d) else np.nan
    hits = counts['bright_hits']+counts['faint_hits']
    counts['profile_precision'] = hits/(hits+counts['background_hits']) if hits else np.nan
    return counts


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory',type=Path)
    a = p.parse_args()
    fields = pd.read_csv(a.directory/'fields.csv')
    annotations = pd.read_csv(Path(__file__).with_name('faint_review_traces.csv'))
    trace_rows, object_rows = [], []
    for row in fields.itertuples():
        stem = str(a.directory / row.raw)[:-8]
        def read(name):
            return np.asarray(Image.open(stem+'_'+name+'.png'))
        raw = read('raw')
        baseline, tissue = read('outline')>0, read('tissue')>0
        before = read('classifier')>0
        if row.target!='Tissue':
            before &= tissue
        traces = annotations[(annotations.image==row.image)&(annotations.target==row.target)&(annotations.stratum==row.stratum)]
        base = dict(image=row.image,target=row.target,partition=row.partition,stratum=row.stratum)
        for version in ['baseline','classifier',10,20,35]:
            mask = baseline if version=='baseline' else before if version=='classifier' else propose(raw,baseline,before,tissue,row.target,version)
            object_rows.append(dict(**base,version=version,**compare_objects(baseline,mask),area_px=int(mask.sum())))
            for tr in traces.itertuples():
                coords = np.array([[int(v) for v in pair.split()] for pair in tr.xy.split('|')],np.int32)
                profile = np.zeros(raw.shape,np.uint8)
                cv2.polylines(profile,[coords],False,1,2)
                hit = np.count_nonzero(mask & (profile!=0))
                trace_rows.append(dict(**base,trace_id=tr.Index+1,reference=tr.reference,version=str(version),
                                       pixels=int(profile.sum()),covered=hit))
    traces = pd.DataFrame(trace_rows)
    traces.to_csv(a.directory/'trace_coverage.csv',index=False)
    objects = pd.DataFrame(object_rows)
    objects.to_csv(a.directory/'field_topology.csv',index=False)
    scores = []
    for (target,partition,version),d in traces.groupby(['target','partition','version']):
        scores.append(dict(target=target,partition=partition,version=version,**summarize(d)))
    scores = pd.DataFrame(scores)
    scores.to_csv(a.directory/'field_scores.csv',index=False)
    results = []
    for target,d in scores.groupby('target'):
        cal = d[d.partition=='calibration'].set_index('version')
        options = cal.loc[['10','20','35']]
        viable = options[(options.background_hits<=cal.loc['baseline','background_hits']) &
                         (options.bright_hits>=cal.loc['baseline','bright_hits'])]
        ordering = (viable if len(viable) else options).sort_values(['faint_hits','faint_extent','version'],ascending=False)
        chosen = ordering.index[0]
        held = d[d.partition=='held_out'].set_index('version')
        for v in ['baseline',chosen]:
            stats = objects[(objects.target==target)&(objects.partition=='held_out')&(objects.version==('baseline' if v=='baseline' else int(v)))]
            results.append(dict(target=target,version=v,**held.loc[v].drop(['target','partition']).to_dict(),
                                **stats[['added','removed','split','merged']].sum().to_dict(),
                                fields=len(stats),calibration_constraints_met=bool(len(viable))))
    pd.DataFrame(results).to_csv(a.directory/'held_out_results.csv',index=False)


if __name__=='__main__':
    main()
