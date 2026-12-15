"""Validate the shipped figure/site vocabulary against its shared versioned contract."""
from functools import lru_cache
from pathlib import Path
import json
import sys
import pandas as pd
import numpy as np

import roots
OUT=roots.KI67/'deployment'
APP_SRC=OUT.parent/'release/app-src'
CONTRACT=roots.checkout_path(
    APP_SRC,
    'pubapp/config/v33_cell_labels.json',
    'app/shiny_app/config/v33_cell_labels.json',
)
sys.path.insert(0,str(roots.checkout_path(
    APP_SRC,
    'data/generation/uniform',
    'scripts/uniform',
)))
import public_cell_labels as canonical
# The label census is this checkout's (data/generation/uniform/verified_label_counts.py, which applies the run's image edge),
# not the older copy in the sealed app-src folder above.
_counts=roots.checkout_module('verified_label_counts')
bound_table,epithelial_decisions,registered_halo_review=_counts.bound_table,_counts.epithelial_decisions,_counts.registered_halo_review

@lru_cache
def reviewed_public_evidence(ready_path,manifest_hash):
    import hashlib
    assert hashlib.sha256(ready_path.read_bytes()).hexdigest()==manifest_hash
    ready=json.loads(ready_path.read_text())
    base=bound_table(ready,'broad_adjudication').set_index(['donor','object_id']).sort_index()
    assert base.index.is_unique
    updated=epithelial_decisions(ready)
    if updated is not None:
        assert updated.index.isin(base.index).all()
        for field in ['public_broad_class','subtype_status']:
            base.loc[updated.index,field]=updated[field].values
        source=bound_table(ready,'epithelial_source_ledger',['donor','object_id','generic_epithelial_evidence'])
        evidence_index=source.loc[source.generic_epithelial_evidence.eq(True)].set_index(['donor','object_id']).index
        assert set(evidence_index)==set(updated.index)
        base.loc[evidence_index,'generic_epithelial_evidence']=True
    for name in ['inherited_exocrine_adjudication','absence_adjudication','core_adjudication','supplemental_core_cell_adjudication']:
        if name+'_path' not in ready:continue
        decisions=bound_table(ready,name,['donor','object_id','public_broad_class','subtype_status']).set_index(['donor','object_id'])
        assert decisions.index.is_unique
        base=base.reindex(base.index.union(decisions.index))
        for field in ['public_broad_class','subtype_status']:
            base.loc[decisions.index,field]=decisions[field].values
    registered=registered_halo_review(ready)
    if registered is not None:
        removed,decisions,_=registered
        historical_removed=base.index.intersection(removed.index)
        base=base.drop(historical_removed)
        assert base.index.intersection(removed.index).empty
        # Retain historical generic epithelial evidence; this review provides current identity.
        base=base.reindex(base.index.union(decisions.index))
        for field in ['public_broad_class','subtype_status']:
            base.loc[decisions.index,field]=decisions[field].values
    base['generic_epithelial_evidence']=base.generic_epithelial_evidence.fillna(False).astype(bool)
    return base

@lru_cache
def vocabulary():
    schema=json.loads(CONTRACT.read_text())
    assert schema['schema']=='pancfloyd.public_cell_labels/1'
    mapping=schema['terminal_to_broad']
    assert set(mapping)==set(schema['terminal_to_native'])
    assert set(mapping.values())==set(schema['figure_classes'])
    return schema,mapping

def verified_labels(labels):
    schema,_=vocabulary()
    canonical.check_labels(set(labels),'phenotype','v33 release feature panels',canonical.vocabulary(CONTRACT))
    return schema

def validate_named_inventory(inv):
    schema,mapping=vocabulary()
    canonical.check_inventory(inv,'v33 release scientific inventory',canonical.vocabulary(CONTRACT))
    named=inv.phenotype.isin(schema['terminal_to_native'])
    expected=inv.loc[named,'phenotype'].map(schema['terminal_to_native'])
    assert inv.loc[named,'native_class'].eq(expected).all()
    return schema,mapping

def attach_public_classes(inv, broad_col=None, subtype_status_col=None):
    schema,mapping=validate_named_inventory(inv)
    public=inv.phenotype.map(mapping).astype('string')
    if broad_col is None and 'public_broad_class' in inv:broad_col='public_broad_class'
    if subtype_status_col is None:
        subtype_status_col=next((key for key in ['public_subtype_status','subtype_status'] if key in inv),None)
    if broad_col:
        supplied=inv[broad_col].astype('string')
        supplied=supplied.mask(supplied.eq(''))
        invalid=set(supplied.dropna().unique())-set(schema['figure_classes'])
        if invalid:raise ValueError('Invalid explicit public broad label(s): '+', '.join(sorted(invalid)))
        comparable=public.notna()&supplied.notna()
        assert public[comparable].eq(supplied[comparable]).all()
        public=public.fillna(supplied)
    status=pd.Series(pd.NA,index=inv.index,dtype='string')
    status.loc[inv.phenotype.isin(schema['terminal_to_native'])]='assigned'
    status.loc[inv.phenotype.map(mapping).isna()&public.notna()]='undetermined'
    if subtype_status_col:status.update(inv[subtype_status_col])
    assert set(status.dropna().unique())<={'assigned','undetermined','not_applicable'}
    inv['public_broad_class']=public
    inv['public_subtype_status']=status
    inv['public_display_label']=inv.phenotype.astype('string').mask(status.eq('undetermined').fillna(False)&public.notna(),public)
    return public

def broad_counts(objects, member, inv):
    schema,_=vocabulary()
    eligible=member[member.edge_adjusted_physical_eligible].join(inv[['public_broad_class','public_subtype_status']],on='cell_uuid',validate='many_to_one')
    for region in ['core','peri']:
        selected=eligible[eligible.region.eq(region)]
        for subgroup,segment in [('',selected),('_subtype_undetermined',selected[selected.public_subtype_status.eq('undetermined')])]:
            counts=pd.crosstab(segment.endocrine_object_uuid,segment.public_broad_class).reindex(index=objects.index,columns=schema['figure_classes'],fill_value=0)
            for label in schema['figure_classes']:
                objects[region+'_broad_count'+subgroup+'__'+label]=counts[label]
                if region=='peri':objects.loc[objects.new_class.eq('EndocrineSingle'),region+'_broad_count'+subgroup+'__'+label]=np.nan


def exclude_undetermined_from_named_counts(objects,member,inv):
    schema,_=vocabulary()
    specific=set(schema['terminal_to_native'])|set(schema['dispositions'])
    undetermined=inv.loc[inv.public_subtype_status.eq('undetermined')&inv.public_broad_class.notna()&inv.phenotype.isin(specific),'phenotype']
    eligible=member.loc[member.edge_adjusted_physical_eligible & member.cell_uuid.isin(undetermined.index)].copy()
    eligible['phenotype']=eligible.cell_uuid.map(undetermined)
    for (region,label),group in eligible.groupby(['region','phenotype']):
        key=region+'_count__'+label
        counts=group.endocrine_object_uuid.value_counts()
        objects.loc[counts.index,key]=objects.loc[counts.index,key]-counts
        if label in {'Alpha cell','Beta cell','Delta cell','CHGA+ hormone-negative'}:
            raise ValueError(f'An undetermined-subtype cell carries specific endocrine phenotype {label!r}.')
        if label in {'CD4 Tcell','CD8a Tcell','B cell','Macrophage_LGALS3+','Macrophage_LGALS3-'}:
            raise ValueError(f'An undetermined-subtype cell carries specific immune phenotype {label!r}.')
        assert objects.loc[counts.index,key].ge(0).all()
    objects['unresolved_core_cells']=objects['core_count__Unresolved identity']
    candidate=objects.new_class.ne('EndocrineSingle')&objects.corrected_core_complete.astype(bool)&objects.physical_peri.gt(0)
    broad_endo=set(inv.index[inv.public_broad_class.eq('Endocrine')&inv.public_subtype_status.eq('undetermined')])
    unknown_endocrine=member.loc[member.region.eq('core')&member.edge_adjusted_physical_eligible&member.cell_uuid.isin(broad_endo),'endocrine_object_uuid'].value_counts().reindex(objects.index,fill_value=0)
    objects['eligible_pair_possible_after_review']=candidate&(objects.core_known_endocrine+objects.unresolved_core_cells+unknown_endocrine).gt(0)
