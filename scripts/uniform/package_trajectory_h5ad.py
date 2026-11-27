"""Project legacy observation metadata to the reviewed population and the shared donor schema."""
import argparse
import re
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

OBJECT_FIELDS = {'islet_id','base_islet_id','combined_islet_id','match_key','object_class','region',
                 'imageid','case_id_str','total_cells','total_cells_core','total_cells_peri','excluded_cells_core',
                 'core_area_um2','in_composition_embedding','dpt_pseudotime','immune_ratio','cd8_to_macro_ratio',
                 'tcell_density_peri'}
MEASURE = re.compile(r'^(count_|prop_|peri_count_|peri_prop_|enrich_z_|min_dist_|immune_count_|immune_frac_|leiden_|protein_leiden_)')
ANALYSIS_RECORDS = {'case_to_imageid','composition_embedding','endocrine_labels','morphology_names','pca',
                    'phenotype_names','protein_embedding','reference_frequencies','neighbors','paga','umap','iroot'}


def package(source, target):
    data = ad.read_h5ad(source)
    schema = pd.read_csv(Path(__file__).resolve().parents[2]/'app/shiny_app/donor_fields.csv')
    ids = next((data.obs[k].astype(str) for k in ('combined_islet_id','islet_id','base_islet_id') if k in data.obs),
               pd.Series(data.obs_names,index=data.obs_names))
    from_id = ids.str.extract(r'(?:^|_)(Single|Cluster|Islet)_',expand=False).map(
        {'Single':'EndocrineSingle','Cluster':'EndocrineCluster','Islet':'Islet'})
    cls = data.obs.get('object_class', from_id).astype('string').str.strip().replace('',pd.NA).fillna(from_id)
    data.obs['object_class'] = pd.Categorical(cls.to_numpy(dtype=object))
    data = data[cls.isin(['Islet','EndocrineCluster']).to_numpy()].copy()
    keep = OBJECT_FIELDS | set(schema.field)
    data.obs = data.obs[[k for k in data.obs if k in keep or MEASURE.match(k)]].copy()
    for k in set(data.uns)-ANALYSIS_RECORDS:
        del data.uns[k]
    if 'HbA1c_percent' in data.obs:
        hb = pd.to_numeric(data.obs['HbA1c_percent'],errors='coerce')
        data.obs['HbA1c_percent'] = hb.where(hb>0,np.nan)
    if 'C_peptide_ng_mL' in data.obs:
        raw = data.obs['C_peptide_ng_mL'].astype(str).str.strip()
        flag = data.obs.get('C_peptide_censored',pd.Series(False,index=raw.index))
        data.obs['C_peptide_censored'] = flag.astype(str).str.lower().isin(['1','true']) | raw.str.startswith('<')
        data.obs['C_peptide_ng_mL'] = pd.to_numeric(raw.str.lstrip('<').str.strip(),errors='coerce')
    data.write_h5ad(target,compression='gzip')


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source',type=Path)
    parser.add_argument('output',type=Path)
    args = parser.parse_args()
    package(args.source,args.output)
