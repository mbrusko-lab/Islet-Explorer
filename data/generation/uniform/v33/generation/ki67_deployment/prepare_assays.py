"""Rebuild donor marker display scales and callability from the v33 compensated assay and masked-foreground overrides."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import json,sys
import pandas as pd
import numpy as np
import roots
OUT=roots.KI67/'deployment'
ROOT=roots.DATA_CHECKOUT
CODE=ROOT/'tmp/pubapp-endocrine-core-eligibility'
HOME=roots.WORK_CHECKOUT
ELIG=HOME/'data/development/cell-eligibility-20261202'
CAND=ROOT/'output/v33_halo_review_20261203/scientific'
LEVELS=HOME/'output/full_dataset_v33_consolidation_20261202/restored-typing/terminal-review/run/typing/levels.csv'
sys.path.insert(0,str(roots.checkout_path(
    CODE,
    'data/generation/uniform',
    'scripts/uniform',
)))
import assemble_uniform as assembly
from build_scientific_inputs import save, digest

def one(tag):
    marks=assembly.MARKERS
    fname=tag+'.parquet'
    inv=pd.read_parquet(CAND/'inventory'/fname,columns=['edge_adjusted_physical_eligible','edge_adjusted_nucleus_eligible'])
    cells=inv.index
    root=ELIG/'typing/redsea'
    receipt=json.loads((root/(tag+'.json')).read_text())
    assert receipt['channels'][8:10]==['PDPN','HLADR']
    lv=pd.read_csv(LEVELS).query('image==@tag').set_index('marker')
    assert lv.index.is_unique
    null=assembly.LV.empty_nulls(ELIG)
    missing=set(marks).difference(lv.index)
    assert missing=={'ColIV'},(tag,missing)
    levels=pd.Series([lv.loc[m,'level_raw'] if m in lv.index else null[tag,m] for m in marks],index=marks)
    compartments={m:assembly.RG.COMPARTMENT_COLUMN[lv.loc[m,'measurement']] if m in lv.index else 'Cell' for m in marks}
    cols=[compartments[m]+'__'+m for m in marks]
    v=pd.read_parquet(root/fname,columns=['object_id',*cols]).set_index('object_id').loc[cells,cols].astype("float64")
    v.columns=marks
    uris=CAND/'measurements/reviewed_compensated_gates.parquet'
    overrides=pd.read_parquet(uris, filters=[('donor','==',tag)],
         columns=['cell_uuid','marker','effective_compensated_mean','compartment','effective_donor_marker_gate','expected_level_raw'])
    matched=overrides[overrides.marker.isin(marks)].copy()
    assert not matched.duplicated(['cell_uuid','marker']).any()
    updated=0
    for marker, rows in matched.groupby('marker'):
        ids=rows.cell_uuid.to_numpy()
        assert pd.Index(ids).isin(cells).all() and rows.compartment.eq(compartments[marker]).all()
        assert np.allclose(rows.expected_level_raw,levels[marker])
        v.loc[ids,marker]=rows.effective_compensated_mean.to_numpy()
        updated+=len(ids)
    assert v.notna().sum(axis=0).min()>0
    v=v.clip(lower=0)
    eligible=inv.edge_adjusted_physical_eligible
    valid=v.loc[eligible]
    quantile=assembly.RG.load().const('HORMONE_SCALE_TOP_QUANTILE')
    q=valid.quantile(quantile/100)
    q=q.where(q>levels,valid.max())
    width=(q-levels).where(q>levels,np.inf)
    normalized=v.sub(levels).div(width).clip(0,1).astype('float32')
    # Uncallable marker measurements remain null; the positivity table keeps that distinction.
    gates=v.gt(levels).astype('Int8').mask(v.isna()).add_suffix('_pos')
    raw=ROOT/'data/development/uniform-20donor-20261029-v19-qc-work/cells'/fname
    rawcols=list(assembly.MORPHOLOGY.values())
    morph=pd.read_parquet(raw,columns=['Object ID',*rawcols]).set_index('Object ID').loc[cells]
    morph.columns=list(assembly.MORPHOLOGY)
    # Morphology endpoints attached to a nucleus require a callable nucleus.
    morph.loc[~inv.edge_adjusted_nucleus_eligible,morph.columns.str.startswith('Nucleus')]=np.nan
    assay=normalized.join(gates,validate='one_to_one').join(morph,validate='one_to_one')
    assert len(assay)==len(inv)
    save(assay,OUT/'assays'/fname,True)
    scales=pd.DataFrame({'marker':marks,'level_raw':levels.to_numpy(),'upper_raw':q.to_numpy(),
                         'measurement':[compartments[m] for m in marks],'observed_cells':valid.count().to_numpy()})
    scales.to_csv(OUT/'assays'/(tag+'.scales.csv'), index=False)
    (OUT/'assays'/(tag+'.json')).write_text(json.dumps(dict(donor=tag,physical=int(eligible.sum()),total=len(inv),
                  excluded_from_display_scaling=int((~eligible).sum()),masked_values_applied=updated,
                  redsea=digest(root/fname),levels=digest(LEVELS),
                  masked_override_source=digest(uris),PDPN_index=8,HLADR_index=9),indent=2)+'\n')
    print(tag,updated,flush=True)
if __name__=='__main__':
    (OUT/'assays').mkdir(exist_ok=True)
    tags=sorted(f.stem for f in (CAND/'inventory').glob('*.parquet'))
    with ProcessPoolExecutor(4) as pool:list(pool.map(one,sys.argv[1:] or tags))
