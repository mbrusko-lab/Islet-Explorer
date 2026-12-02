"""Link frozen conflict decisions to core marker coverage and physical-channel corrections."""
import pandas as pd
import numpy as np
from native import OUT, REPO, DEV
from ledger import REPLAY
def run():
    conflicts=pd.read_parquet(OUT/'marker_conflict_detail.parquet')
    rows=[]
    for tag,g in conflicts[conflicts.disposition=='marker conflict'].groupby('donor'):
        f=tag+'.parquet'
        g=g.set_index('object_id')
        ident=pd.read_parquet(REPO/'tmp/v27-terminal-replay/identity'/f).set_index('object_id').loc[g.index]
        cov=pd.read_parquet(REPLAY/'coverage'/f).set_index('object_id').loc[g.index]
        markers=[m[5:] for m in ident if m.startswith('pos__') and 'covint__'+m[5:] in cov]
        interior=pd.DataFrame({m:ident['pos__'+m]&ident['canary__'+m].eq(1)&cov['covint__'+m].gt(.5) for m in markers})
        phys=pd.read_parquet(DEV/'physical-marker-measurements/cells'/f,columns=['object_id','whole_positive__HLADR','whole_positive__PDPN'])
        if 'object_id' in phys: phys=phys.set_index('object_id')
        phys=phys.loc[g.index]
        g=g[['donor','rule']].copy()
        g['localized_marker_count']=interior.sum(axis=1)
        g['callable_interior']=cov.n_interior_pixels>0
        for m in ['HLADR','PDPN']:
            old=ident['pos__'+m]
            revised=phys['whole_positive__'+m]
            g['positive_changed_'+m]=(old!=revised).where(old.notna()&revised.notna())
        rows.append(g.reset_index())
    pd.concat(rows).to_parquet(OUT/'conflict_marker_evidence.parquet',index=False)
if __name__=='__main__':run()
