"""Allocate shared 20 µm immune cells to the nearest eligible endocrine boundary."""
import concurrent.futures
import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd
import shapely
from shapely.geometry import shape

from h1_features_20261022 import exclusive_peri_owners
from h1_features_20261022 import PIXEL_UM as PIXEL

ROOT=Path(__file__).resolve().parents[2]
APP=ROOT/'data/development/uniform-20donor-20261102-component-app-v2'
IMMUNE=json.loads((APP/'uniform_release.json').read_text())['label_groups']['immune']

RUN=ROOT/'output/app_hypotheses_20261104'
DATA=RUN/'h1_h4/data'


def donor(case):
    # Only core and expanded outlines are needed. Retain all 4853 geometries,
    # including objects with no paired application rows.
    raw=json.loads(gzip.decompress((APP/'gson'/f'{case:04d}.geojson.gz').read_bytes()))['features']
    core={};expanded={}
    for f in raw:
        cls=f['properties']['classification']['name']
        if cls in ['Islet','IsletExpanded']:
            name=f['properties']['name']; geom=shapely.transform(shapely.make_valid(shape(f['geometry'])),lambda p:p*PIXEL)
            if cls=='Islet':core[name]=geom
            else:expanded[name.removesuffix('_exp20um')]=geom
    flags=pd.read_parquet(RUN/'shared/edge/cells'/f'{case}.parquet',columns=['object_id','edge_analysis_eligible'])
    e=pd.read_parquet(APP/'cell_types'/f'{case}.parquet').merge(flags,on='object_id',validate='one_to_one');e=e[e.edge_analysis_eligible & e.cell_region.ne('core') & e.phenotype.isin(IMMUNE)]
    points=shapely.points(e[['x_um','y_um']].to_numpy()); tree=shapely.STRtree(points); names=sorted(core); cores=np.asarray([core[n] for n in names],dtype=object)
    flags_o=pd.read_parquet(RUN/'shared/edge/objects'/f'{case}.parquet').set_index('object_name')
    ids=[tree.query(expanded[n].difference(core[n]),predicate='covers') for n in names]
    owner=exclusive_peri_owners(points,cores,names,ids,flags_o.loc[names,'core_complete'].to_numpy())
    counts=np.bincount(owner[owner>=0],minlength=len(names))
    return pd.DataFrame({'islet_id':[f'{case}_{n}' for n in names],'n_immune_peri_exclusive':counts})


if __name__=='__main__':
    d=pd.read_parquet(DATA/'h1_analysis_objects.parquet')
    with concurrent.futures.ProcessPoolExecutor(4) as pool:owners=pd.concat(pool.map(donor,sorted(map(int,d.case_id.unique()))),ignore_index=True)
    q=d.merge(owners,on='islet_id',validate='one_to_one');assert (q.n_immune_peri>=q.n_immune_peri_exclusive).all()
    q['n_immune_nearby_exclusive']=q.n_immune_core+q.n_immune_peri_exclusive
    q.to_csv(DATA/'h1_companion_objects.csv',index=False)
