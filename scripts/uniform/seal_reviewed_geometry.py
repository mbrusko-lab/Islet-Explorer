"""Seal retained v28 geometry and independent CD34 review masks after the held-out comparison."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

import pandas as pd

DECISIONS = {
    'Tissue':'Retain. The held-out faint profiles had no extent gain. The additional mask crossed dark regions and fragmented septa.',
    'endocrine':'Retain. Faint extent increased, but one faint profile still fell below half coverage. New isolated fragments appeared along a non-endocrine interface in ND_6516.',
    'Nerve':'Retain. The faint profile remained below half coverage. Additional detections followed round cellular profiles in Aab_6505.',
    'Capillary':'Retain CD31. A faint profile was recovered, but a background profile was also called positive.',
    'Lymphatic':'Retain. Added areas included widespread PDPN texture without a corresponding vessel in Aab_6558 and ND_6539.',
    'Collagen IV':'Retain. Added segments followed grain in ND_6356 and filled spaces between visible mesh in Aab_6505.',
}


def sha(path, opener=open):
    h = hashlib.sha256()
    with opener(path,'rb') as f:
        for chunk in iter(lambda:f.read(1<<20),b''):
            h.update(chunk)
    return h.hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ('baseline','accepted','vascular','frozen_report','output'):
        p.add_argument(arg,type=Path)
    a = p.parse_args()
    a.output.mkdir(parents=True,exist_ok=True)
    report = pd.read_csv(a.frozen_report/'object_results.csv')
    donors = pd.read_csv(a.vascular/'vascular_comparison.csv')
    rows, hashes = [], []
    for d in donors.itertuples():
        geo = Path('gson')/f'{int(d.donor):04d}.geojson.gz'
        old, new = sha(a.baseline/geo,gzip.open), sha(a.accepted/geo,gzip.open)
        if old != new:
            raise ValueError(f'{d.image}: geometry differs despite decision to retain the accepted mask')
        wanted = report[report.case_id==d.donor]
        source = pd.read_csv(a.baseline/'islet_spatial_lookup.csv').query('case_id == @d.donor')
        final = pd.read_csv(a.accepted/'islet_spatial_lookup.csv').query('case_id == @d.donor')
        assert source.set_index('combined_islet_id').sort_index().equals(final.set_index('combined_islet_id').sort_index())
        assert set(final.combined_islet_id) == set(wanted.combined_islet_id)
        regions = pd.read_csv(a.vascular/'regions/vascular_region_metrics.csv').query('case_id == @d.donor')
        assert not regions.duplicated(['islet_key','type']).any() and len(regions)==3*len(final)
        assert set(regions.islet_key)==set(final.islet_key)
        rows.append(dict(image=d.image,case_id=int(d.donor),objects=len(final),islets=sum(final.object_class=='Islet'),
                         clusters=sum(final.object_class=='EndocrineCluster'),added=0,removed=0,split=0,merged=0,
                         reclassified=0,outline_changed=0,restored_on_frozen_geometry=sum(wanted.restored_from_v28),
                         no_endocrine_composition=sum(wanted.n_endocrine_core==0)))
        hashes.append(dict(image=d.image,accepted_geojson_uncompressed_sha256=new,
                           baseline_geojson_uncompressed_sha256=old,review_mask_sha256=sha(a.vascular/(d.image+'.tif')),
                           viewer_pyramid_sha256=sha(next((a.vascular/'images').glob('vascular_'+d.image+'.ome.tif*')))))
    pd.DataFrame(rows).to_csv(a.output/'geometry_by_donor.csv',index=False)
    report.assign(geometry_disposition='identical to v28').to_csv(a.output/'final_object_ids.csv',index=False)
    manifest = dict(schema='islet.mask-review/1',accepted_v28_classes=DECISIONS,cd34_status='independent review candidate',
                    overlap_matching='Eight-connected raster components sharing at least one native pixel',
                    images=hashes)
    (a.output/'mask_review.json').write_text(json.dumps(manifest,indent=2)+'\n')


if __name__=='__main__':
    main()
