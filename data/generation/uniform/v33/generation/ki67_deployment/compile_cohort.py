"""Combine and fit eligible v33 endocrine-object profiles for the PubApp, retaining the full anatomical inventory."""
import argparse
import importlib.util
import json
import os
import shutil
from pathlib import Path
import sys
import anndata as ad
import numpy as np
import pandas as pd
import roots
from assemble_pubapp_sources import SCI, STAGE, OUT, HOME, META, PROJECT, SUMMARY, MACRO, a, ENDO, IMMUNE, prepare_cohort
from build_scientific_inputs import digest,RETIREMENTS
from public_vocabulary import CONTRACT,verified_labels
from final_state_guard import final_state
from app_phenotype_rules import write_rules
from verified_reference_tables import rules_entry
from single_object_census import current_table_file, manifest_entry as single_manifest_entry
APP=OUT.parent/'release/app-src'
# Select the exact candidate version of the overlap builder and its PAGA phenotype parser.
uniform_source=roots.checkout_path(APP,'data/generation/uniform','scripts/uniform')
overlap_spec=importlib.util.spec_from_file_location(
    'v33_candidate_trajectory_overlaps',
    uniform_source/'build_trajectory_overlap_inputs.py',
)
overlap=importlib.util.module_from_spec(overlap_spec);overlap_spec.loader.exec_module(overlap)
augment=overlap.augment

SOURCE=uniform_source/'composition_embedding.py'
generation_scripts=roots.checkout_path(APP,'data/generation','scripts')
sys.path.insert(0,str(generation_scripts))
spec=importlib.util.spec_from_file_location('v33_composition_embedding',SOURCE)
composition=importlib.util.module_from_spec(spec)
spec.loader.exec_module(composition)
from build_protein_embedding import fit_embedding

def groovy(data, kind, frame, columns):
    data.uns['groovy_'+kind+'_columns']=np.asarray(columns,dtype=object)
    data.uns['groovy_'+kind+'_n_rows']=len(frame)
    for col in columns:
        value=frame[col]
        if pd.api.types.is_string_dtype(value.dtype) or value.dtype==object:
            data.uns['groovy_'+kind+'_'+col]=value.fillna('').astype(str).to_numpy(dtype=object)
        else:
            data.uns['groovy_'+kind+'_'+col]=pd.to_numeric(value).to_numpy(dtype=float)

def collect(shards,tags,key):
    return pd.concat([pd.read_parquet(shards/key/(tag+'.parquet')) for tag in tags],ignore_index=True,sort=False)

def combine(science,stage,shards,review_state):
    tags=sorted(p.stem for p in (science/'inventory').glob('*.parquet'))
    typing_signature=digest(OUT.parent/'typing/READY.json')
    science_ready=json.loads((science/'READY.json').read_text())
    shards_ready=json.loads((shards/'all_donors.json').read_text())
    assert science_ready['typing_ready_sha256']==typing_signature==shards_ready['typing_ready_sha256']
    assert set(tags)==set(shards_ready['donors'])==set(science_ready['donor_receipts']) and len(tags)==20
    assert science_ready['object_table_sha256']==digest(science/'features/core_peri_by_object.parquet')
    from verified_label_counts import census as final_census
    signed=OUT.parent/'typing/READY.json'
    independent_state=final_state(science,signed)
    signed_typing=json.loads(signed.read_text())
    verified=final_census(signed.parent/'inventory',signed)
    assert verified['manifest_sha256']==typing_signature and verified['policy_sha256']==digest(CONTRACT)
    checked=stage/'verified_cell_label_counts.json'
    checked.write_text(json.dumps(verified,indent=2,ensure_ascii=False)+'\n')
    labels,freq=prepare_cohort(science)
    schema=verified_labels(labels)
    reports=OUT/'embedding-audit';reports.mkdir(exist_ok=True)
    atlas=ad.concat([ad.read_h5ad(shards/(tag+'.h5ad')) for tag in tags],join='outer',merge='same')
    assert atlas.obs_names.is_unique
    atlas.obs.index.name=None
    atlas.uns['phenotype_names']=np.asarray(labels,dtype=object)
    atlas.uns['public_broad_classes']=np.asarray(schema['figure_classes'],dtype=object)
    atlas.uns['public_cell_label_schema']=schema['schema']
    atlas.uns['public_cell_label_schema_sha256']=digest(CONTRACT)
    atlas.uns['endocrine_labels']=np.asarray(ENDO,dtype=object)
    atlas.uns['endocrine_group_contract']='named_four/1'
    atlas.uns['morphology_names']=np.asarray(list(a.MORPHOLOGY),dtype=object)
    atlas.uns['case_to_imageid']={str(int(t.rsplit('_',1)[1])):int(t.rsplit('_',1)[1]) for t in tags}
    atlas.uns['reference_frequencies']=freq
    fit_mask=atlas.obs.eligible_pair_current.to_numpy(dtype=bool)
    phy_measured=np.isfinite(atlas.X).any(axis=1)
    assert phy_measured[fit_mask].all()
    fit,missing=a.protein_fit_input(atlas[fit_mask],True)
    fitted,info=fit_embedding(fit,donor_correction='harmony')
    atlas=a.restore_protein_inventory(atlas,fitted)
    (reports/'protein.json').write_text(json.dumps({'imputation':missing,'embedding':info},indent=2,default=float)+'\n')
    assert composition.MIN_CORE_CELLS==1
    atlas,info=composition.fit_composition_embedding(atlas,min_core_cells=1)
    assert np.array_equal(atlas.obs.in_composition_embedding.to_numpy(),atlas.obs.eligible_pair_current.to_numpy())
    (reports/'composition.json').write_text(json.dumps(info,indent=2,default=float)+'\n')
    atlas.uns['data_provenance']={'version':'v33','object_source':'QuPath native object and membership UUID readback','cell_source':'v33 physical and nuclear eligibility, current donor typing, corrected PDPN and halo-masked assays',
                                  'core_complete':'corrected_core_complete','builder_sha256':digest(Path(__file__)),'composition_builder_sha256':digest(SOURCE)}
    traj=atlas.copy()
    for name,folder,columns in [('composition','comp',a.COMP_COLS),('markers','markers',a.MARKER_COLS),('targets','targets',a.TARGET_COLS)]:
        groovy(atlas,name,collect(shards,tags,folder),columns)
    # Preserve the source H5AD's nullable strings for donor, object and antigen identifiers.
    with ad.settings.override(allow_write_nullable_strings=True):
        for data,name in [(atlas,'islet_explorer.h5ad'),(traj,'adata_ins_root.h5ad')]:
            path=stage/name
            temporary=path.with_suffix('.partial.h5ad')
            data.write_h5ad(temporary,compression='gzip')
            restored=ad.read_h5ad(temporary,backed='r')
            try:
                assert restored.shape==data.shape and restored.obs_names.equals(data.obs_names)
                assert restored.var_names.equals(data.var_names)
            finally:restored.file.close()
            temporary.replace(path)
    # Peri overlap features use the same physical cell rows saved to the object drilldown.
    frame=collect(shards,tags,'features')
    metadata=[c for c in frame if c.startswith(('core_','peri_')) and 'n_'+c not in frame]
    assert set(metadata)=={'core_area_um2','core_complete'}, metadata
    assert not set(metadata)&set(overlap.engine.composition_features(frame.columns))
    # Distinct approved broad-only labels are displayed and counted separately.
    # The object graph here retains the named phenotype coordinates used for the original refit.
    broad_only_fields=[prefix+label for label in schema.get('broad_only_to_native',{}) if label not in schema['terminal_to_native']
                       for prefix in ['core_','peri_'] if prefix+label in frame]
    fit_frame=frame.drop(columns=broad_only_fields)
    used_names,_=overlap.engine.phenotype_inputs(fit_frame)
    invalid_tokens=('unresolved','undetected','review_flag','review_reason','review_ref','qc','core_complete','area_um2')
    assert all(not any(bad in feature.lower() for bad in invalid_tokens) for feature in used_names), used_names
    assert {str(v) for v in atlas.uns['endocrine_labels']}==set(ENDO)
    (reports/'actual_trajectory_features.json').write_text(json.dumps({'composition':list(ENDO),'paga_phenotypes':used_names,
        'source':str(Path(overlap.engine.__file__).resolve()),'sha256':digest(Path(overlap.engine.__file__)),
        'excluded_display_and_eligibility_fields':metadata,'excluded_phenotypes':['Unresolved identity','Panel undetected']},indent=2)+'\n')
    feature=augment(fit_frame,shards/'trajectory_cells')
    eligible=frame.eligible_pair_current
    named=frame[[f'n_core_{label}' for label in ENDO]].sum(axis=1)
    inclusive=named+frame['n_core_Endocrine']
    assert frame.n_endocrine_core.eq(named).all() and frame['n_broad_core__Endocrine'].eq(inclusive).all()
    assert frame['n_broad_core__Immune'].eq(frame[[f'n_core_{label}' for label in [*IMMUNE,'Immune']]].sum(axis=1)).all()
    assert np.array_equal(eligible,(frame.core_complete & named.gt(0) & frame.total_cells_peri.gt(0)))
    for label in ['Stromal','Neural']:
        # Stromal broad totals also include fibroblasts with assigned subtype.
        extras=frame['n_core_Fibroblast'] if label=='Stromal' else 0
        assert frame['n_broad_core__'+label].eq(frame['n_core_'+label]+extras+frame['n_broad_subtype_undetermined_core__'+label]).all()
    lineage_audit={'objects_in_table':len(frame),'eligible_named_four_pairs':int(eligible.sum()),
      'core_plus_peri_measured_named_four_endocrine_core_cells':int(named.sum()),
      'endocrine_broad_only_core_cells':int(frame.n_core_Endocrine.sum()),
      'immune_broad_only_core_cells':int(frame.n_core_Immune.sum()),
      'broad_endocrine_core_cells':int(inclusive.sum()),'broad_immune_core_cells':int(frame['n_broad_core__Immune'].sum()),
      'documented_display_only_ratios':broad_only_fields,'public_policy_sha256':digest(CONTRACT),
      'actual_paga_inputs':used_names,'fit_denominator':'n_endocrine_core, sum of four assigned named endocrine phenotypes',
      'inclusive_count':'n_broad_core__Endocrine includes the four assigned named phenotypes plus cells assigned only to Endocrine'}
    (reports/'verified_broad_object_endpoints.json').write_text(json.dumps(lineage_audit,indent=2)+'\n')
    feature.to_csv(stage/'barlow_islet_features.csv',index=False)
    collect(shards,tags,'lookup').to_csv(stage/'islet_spatial_lookup.csv',index=False)
    for folder,name in [('distance','cell_distance'),('kde','signed_distance_kde')]:
        file=stage/(name+'.tmp'); final=stage/(name+'.csv')
        with file.open('w') as stream:
            for n,tag in enumerate(tags):
                pd.read_parquet(shards/folder/(tag+'.parquet')).to_csv(stream,index=False,header=n==0)
        file.replace(final)
    nbr=[c for c in atlas.obs if c.startswith(('peri_','immune_','enrich_z_','min_dist_','cd8_','tcell_','total_cells'))]
    atlas.obs[['islet_id','imageid','object_class',*nbr]].to_csv(stage/'neighborhood_metrics.csv',index=False)
    census=current_table_file(shards,stage,tags)
    shutil.copyfile(META,stage/'donor_metadata.csv')
    write_rules(PROJECT, stage, labels, schema)
    summary=dict(status=review_state,review_schema='uniform.terminal_typing/33',donors=len(tags),objects=atlas.n_obs,
                 labels=labels,label_groups={'endocrine':[*ENDO,'Endocrine'],'named_endocrine':ENDO,'immune':[*IMMUNE,'Immune'],'named_immune':IMMUNE,'macrophages':MACRO},public_label_schema=schema['schema'],
                 public_label_schema_sha256=digest(CONTRACT),figure_classes=schema['figure_classes'],
                 typing_ready_sha256=typing_signature,scientific_ready_sha256=digest(science/'READY.json'),
                 independent_final_state_sha256=independent_state,
                 verified_cell_label_counts_sha256=digest(checked),verified_cell_label_counts=verified,
                 epithelial_adjudication_sha256=signed_typing['epithelial_adjudication_sha256'],
                 epithelial_source_ledger_sha256=signed_typing['epithelial_source_ledger_sha256'],
                 eligible_pairs=int(fit_mask.sum()),singles_counted_not_analysed=int(census.singles.sum()),
                 structure_classes=['Capillary','CD34 sensitive','Collagen IV','Lymphatic','Nerve'],
                 marker_values='Despeckled REDSEA after the confirmed artifact corrections, scaled by donor threshold and 99.9th percentile of the physically eligible cell measurements; values clipped to [0,1].',
                 cell_states={'Ki67_pos':{'endpoint':'nuclear Ki67','callability':'edge_adjusted_nucleus_eligible and finite native Ki67 assay'}},
                 object_inventory='All endocrine objects with assigned native InstanSeg outlines, including anatomical Singles. Graphs require a complete islet or cluster with at least one measured, named intra endocrine cell and at least one measured peri cell.',
                 embedding_min_core_cells=1,embedding_objects=int(fit_mask.sum()),source_object_features=digest(science/'features/core_peri_by_object.parquet'))
    if (RETIREMENTS/'manifest.json').is_file():
        selected=json.loads((RETIREMENTS/'manifest.json').read_text())
        flagged=pd.read_csv(RETIREMENTS/'retained_uncertain_immune.csv')
        audit=dict(schema='uniform.endocrine_evidence/33',definition='same-cell CD45 plus a brighter competing immune marker',donors=len(selected['donors']),
                   evidence_retired=sum(r['retired']-r['new_artifact_objects'] for r in selected['donors']),retained_uncertain=flagged[['donor','object_id','object_name','review_reason','evidence_ref']].to_dict('records'),
                   ledger_sha256=selected['input_sha256'],source_audit_sha256=selected['receipt_sha256'])
        (stage/'endocrine_object_audit.json').write_text(json.dumps(audit,indent=2)+'\n')
        summary['endocrine_evidence']=dict(primary='immune-only',retired=audit['evidence_retired'],retained_uncertain=len(flagged),audit_sha256=digest(stage/'endocrine_object_audit.json'))
    registered=json.loads((RETIREMENTS/'manifest.json').read_text())
    quantitative=science/'measurements/verification.json'
    quantities=json.loads(quantitative.read_text())
    assert quantities['cohort_rows']==science_ready['cells'] and quantities['anatomy_manifest_sha256']==digest(RETIREMENTS/'manifest.json')
    summary['registered_artifact_review']=dict(cell_exclusions=sum(r['new_artifact_cells'] for r in registered['donors']),
        additional_object_exclusions=sum(r['new_artifact_objects'] for r in registered['donors']),
        revised_memberships=sum(r['membership_changes'] for r in registered['donors']),registered_source=registered['halo_registration_sha256'],
        content_sha256=registered['halo_exclusion_sha256'],anatomy_manifest_sha256=digest(RETIREMENTS/'manifest.json'),
        structural_replay_sha256=science_ready['registered_structure_replay_sha256'],quantitative_replay_sha256=digest(quantitative))
    assert digest(signed)==typing_signature
    assert final_state(science,signed)==independent_state
    from macrophage_reportability import build as macrophage_reportability
    summary['macrophage_intra_reportability']=macrophage_reportability(science,stage)
    summary['single_object_census']=single_manifest_entry(science,stage,census.singles.sum())
    summary['phenotype_rule_reference']=rules_entry(stage)
    manifest_path=stage/'uniform_release.json'
    staged_manifest=manifest_path.with_suffix('.partial.json')
    staged_manifest.write_text(json.dumps(summary,indent=2)+'\n')
    staged_manifest.replace(manifest_path)
    print('cohort',len(tags),atlas.n_obs,summary['eligible_pairs'],flush=True)

if __name__=='__main__':
    args=argparse.ArgumentParser();args.add_argument('--review-state',default='assembled_pending_scientific_acceptance');args.add_argument('--science',type=Path,default=SCI);args.add_argument('--stage',type=Path,default=STAGE);args.add_argument('--shards',type=Path,default=SUMMARY);params=args.parse_args()
    combine(params.science,params.stage,params.shards,params.review_state)
