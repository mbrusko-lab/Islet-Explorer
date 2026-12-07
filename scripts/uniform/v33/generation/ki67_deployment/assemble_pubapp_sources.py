"""Build app inputs by UUID from the v33 scientific (membership, typing and native measurement) release."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import argparse
import json
import os
import shutil
import sys

import anndata as ad
import numpy as np
import pandas as pd
import shapely

from prepare_assays import assembly as a, HOME
from build_scientific_inputs import CANDIDATE, SCI, OUT, PROJECT, SINGLES, digest, save, anatomy_path
from build_scientific_tables import ENDO,IMMUNE
from build_geometry_sources import LAYERS, valid_components
from public_vocabulary import vocabulary,verified_labels
from single_object_census import classify as single_object_categories, summarize as single_object_counts

STAGE=OUT/'analysis-source'
META=PROJECT/'tmp/v28-release/data-v28/donor_metadata.csv'
SUMMARY=OUT/'source-shards'
MACRO=['Macrophage_LGALS3+','Macrophage_LGALS3-']
FLAGS=['edge_adjusted_physical_eligible','edge_adjusted_nucleus_eligible']
CONTEXT={'blood_coverage_if_centered':'crossed_frac_vessel','lymphatic_coverage_if_centered':'crossed_frac_lymphatic','nerve_coverage_if_centered':'crossed_frac_nerve'}

def get_donor_meta():
    names=['imageid','age','gender','donor_status','GADA','ZnT8A','IA2A','mIAA']
    old=ad.read_h5ad(PROJECT/'data/development/protein-expanded-20261015-v3/islet_explorer.h5ad',backed='r')
    donors=old.obs.drop_duplicates('imageid')[names].copy()
    old.file.close()
    return a.apply_donor_metadata(donors,pd.read_csv(META,dtype={'case_id':str}))

def atomic_csv(df,path):
    target=path.with_suffix('.tmp')
    df.to_csv(target,index=False)
    target.replace(path)

def prepare_cohort(science):
    # Reference proportions use the fixed physical-cell denominator of the 20 donors.
    from public_vocabulary import attach_public_classes
    schema,_=vocabulary()
    counts=pd.Series(dtype=float);total=0
    for path in sorted((science/'inventory').glob('*.parquet')):
        data=pd.read_parquet(path)
        if 'public_subtype_status' not in data:attach_public_classes(data)
        eligible=data.loc[data.edge_adjusted_physical_eligible]
        total+=len(eligible)
        non_subtype=eligible.public_subtype_status.eq('undetermined').fillna(False)&eligible.public_broad_class.notna()&eligible.phenotype.isin(set(schema['terminal_to_native'])|set(schema['dispositions']))
        counts=counts.add(eligible.loc[~non_subtype,'phenotype'].value_counts(),fill_value=0)
    assert total and counts.sum()<=total
    labels=sorted(counts.index)
    verified_labels(labels)
    return labels,(counts/total).to_dict()


def setup_folder(stage):
    for folder in ['cells','donors','images','gson','cell_types']:
        (stage/folder).mkdir(parents=True,exist_ok=True)

def donor_source(tag,science,stage,shards,labels,freqs,donors):
    file=tag+'.parquet';case=int(tag.split('_')[1]);meta=a.donor_fields(donors,case)
    schema=verified_labels(labels)
    inv=pd.read_parquet(science/'inventory'/file)
    objects=pd.read_parquet(science/'objects'/file)
    current_names=set(str(case)+'_'+name for name in objects.loc[objects.new_class.isin(['Islet','EndocrineCluster']),'new_name'])
    signature=digest(OUT.parent/'typing/READY.json')
    for directory in [stage/'cells',shards/'trajectory_cells']:
        for old in directory.glob(str(case)+'_*.csv'):
            if old.stem in current_names:continue
            archive=OUT/'retired-source-outputs'/signature[:12]/directory.name
            archive.mkdir(exist_ok=True,parents=True)
            destination=archive/(old.stem+'-'+digest(old)[:14]+'.csv')
            os.replace(old,destination)
    geom=pd.read_parquet(anatomy_path(tag,'geometry')).loc[objects.index]
    sv=pd.read_parquet(science/'spatial_cells'/file)
    sv=sv.loc[inv.edge_adjusted_physical_eligible].copy()
    for src,key in CONTEXT.items():
        center=src.replace('_coverage_if_centered','_centroid')
        assert sv.loc[sv[center],src].notna().all()
        sv[key]=sv[src].fillna(0)
        assert sv[key].between(0,1).all()
    measured=pd.read_parquet(OUT/'assays'/file).loc[sv.index]
    scales=pd.read_csv(OUT/'assays'/(tag+'.scales.csv')).set_index('marker').level_raw
    memb=pd.read_parquet(science/'memberships'/file)
    member=memb[memb.edge_adjusted_physical_eligible].copy()
    sample=member[['endocrine_object_uuid','cell_uuid','region']].join(sv[['x_um','y_um','phenotype','public_broad_class','public_subtype_status','public_display_label','generic_epithelial_marker_evidence','Ki67_pos',*FLAGS,*a.OVERLAP_COLUMNS]],on='cell_uuid',validate='many_to_one').join(measured,on='cell_uuid',validate='many_to_one')
    groups=sample.groupby('endocrine_object_uuid',sort=False)
    empty=sample.iloc[:0]
    area=pd.read_parquet(anatomy_path(tag,'structure_coverage'))
    components=pd.read_parquet(OUT/'component_counts'/file).set_index(['object_id','region','structure_mask'])
    area=area.set_index(['object_id','region','structure_mask']).join(components,how='left',validate='one_to_one').sort_index()
    assert area.component_count.notna().all()
    structures={v:k for k,v in LAYERS.items()}
    assert valid_components(tag), tag+' geometry/structure generation mismatch'
    area_status=json.loads((OUT/'component_counts'/(tag+'.json')).read_text())
    obs,means,ccs,morphs,stats,targets,region_markers,barlow,lookup=[],[],[],[],[],[],[],[],[]
    for obj in objects.loc[objects.new_class.ne('EndocrineSingle')].itertuples():
        uid=obj.Index;name=obj.new_name;cl=obj.new_class;key=f'{case}_{name}'
        selected=groups.get_group(uid) if uid in groups.groups else empty
        core=selected[selected.region.eq('core')]
        peri=selected[selected.region.eq('peri')]
        nc,np_=len(core),len(peri)
        assert nc==obj.physical_core and np_==obj.physical_peri
        paired=bool(nc and np_)
        subtype_core=core.loc[~(core.public_subtype_status.eq('undetermined').fillna(False)&core.public_broad_class.notna()&core.phenotype.isin(set(schema['terminal_to_native'])|set(schema['dispositions'])))]
        subtype_peri=peri.loc[~(peri.public_subtype_status.eq('undetermined').fillna(False)&peri.public_broad_class.notna()&peri.phenotype.isin(set(schema['terminal_to_native'])|set(schema['dispositions'])))]
        ch=subtype_core.phenotype.value_counts().reindex(labels,fill_value=0)
        ph=subtype_peri.phenotype.value_counts().reindex(labels,fill_value=0)
        for label in schema['terminal_to_native']:
            if label in labels:
                for region, observed in [('core',ch[label]),('peri',ph[label])]:
                    column=region+'_count__'+label
                    assert observed==(objects.at[uid,column] if column in objects else 0)
        ec=int(ch.reindex(ENDO,fill_value=0).sum()); ic=int(ch.reindex(IMMUNE,fill_value=0).sum()); ip=int(ph.reindex(IMMUNE,fill_value=0).sum())
        assert ec==obj.core_known_endocrine and ic==obj.core_known_immune and ip==obj.peri_known_immune
        assert bool(obj.eligible_pair_current)==bool(obj.corrected_core_complete and ec and np_)
        axes={'qupath_object_id':uid,
              'nearest_islet_centroid_um':obj.nearest_islet_centroid_um,'nearest_islet_edge_um':obj.nearest_islet_edge_um,
              'nearest_centroid_islet_uuid':str(obj.nearest_centroid_islet_uuid) if pd.notna(obj.nearest_centroid_islet_uuid) else '',
              'nearest_edge_islet_uuid':str(obj.nearest_edge_islet_uuid) if pd.notna(obj.nearest_edge_islet_uuid) else '',
              'endocrine_evidence_review_flag':bool(getattr(obj,'endocrine_evidence_review_flag',False)),
              'endocrine_evidence_review_reason':str(obj.endocrine_evidence_review_reason) if pd.notna(getattr(obj,'endocrine_evidence_review_reason',None)) else '',
              'endocrine_evidence_review_ref':str(obj.endocrine_evidence_review_ref) if pd.notna(getattr(obj,'endocrine_evidence_review_ref',None)) else '',
              'assigned_instanseg_cells':obj.reviewed_core_cells_all,
              'core_complete':bool(obj.corrected_core_complete),'neighborhood_complete_20':bool(obj.neighborhood_complete_20),
              'eligible_pair_current':bool(obj.eligible_pair_current),'paired_regions_measured':paired}
        o=dict(islet_id=key,base_islet_id=name,combined_islet_id=key,match_key=f'{name}_{case}',
               object_class=cl,region='islet',donor_status=meta['Donor Status'],age=meta['Age'],gender=meta['Gender'],
               imageid=case,case_id_str=str(case),total_cells=nc,GADA=meta['AAb_GADA'],ZnT8A=meta['AAb_ZnT8A'],
               IA2A=meta['AAb_IA2A'],mIAA=meta['AAb_mIAA'],total_cells_core=nc,total_cells_peri=np_,
               excluded_cells_core=obj.reviewed_core_cells_all-nc,core_area_um2=obj.core_area_um2,
               n_endocrine_core=ec,core_callable_ki67=obj.core_callable_ki67,peri_callable_ki67=obj.peri_callable_ki67,
               core_positive_ki67=obj.core_positive_ki67,peri_positive_ki67=obj.peri_positive_ki67,**axes)
        xy=peri[['x_um','y_um']].to_numpy()
        dist=np.linalg.norm(xy-core[['x_um','y_um']].mean().to_numpy(),axis=1) if nc else np.full(np_,np.nan)
        ic=int(core.public_broad_class.eq('Immune').sum());ip=int(peri.public_broad_class.eq('Immune').sum())
        pi=peri.public_broad_class.eq('Immune').fillna(False).to_numpy(dtype=bool)
        pm=peri.phenotype.isin(MACRO).sum()
        o.update(immune_count_core=ic,immune_count_peri=ip,immune_frac_core=ic/nc if nc else np.nan,
                 immune_frac_peri=ip/np_ if np_ else np.nan,immune_ratio=(ip/np_)/(ic/nc) if ic and np_ else np.nan,
                 cd8_to_macro_ratio=ph.get('CD8a Tcell',0)/pm if pm else np.nan,
                 tcell_density_peri=100*(ph.get('CD4 Tcell',0)+ph.get('CD8a Tcell',0))/np_ if np_ else np.nan,
                 min_dist_immune_mean=float(dist[pi].min()) if pi.any() and nc else np.nan)
        b=dict(islet_id=key, case_id=case, donor_status=meta['Donor Status'],object_class=cl,
               total_cells_core=nc,total_cells_peri=np_,n_endocrine_core=ec,core_area_um2=obj.core_area_um2,**axes)
        for label in labels:
            n=int(ch[label]);p=int(ph[label]);lab=a.safe(label);e=freqs[label]*np_
            selected_peri=peri.index.isin(subtype_peri.index[subtype_peri.phenotype.eq(label)])
            o.update({f'count_{label}':n,f'prop_{label}':n/nc if nc else np.nan,
                      f'peri_count_{lab}':p,f'peri_prop_{lab}':p/np_ if np_ else np.nan,
                      f'enrich_z_{lab}':(p-e)/np.sqrt(e) if e else np.nan,
                      f'min_dist_{lab}':float(dist[selected_peri].min()) if p and nc else np.nan})
            b.update({f'n_core_{label}':n,f'n_peri_{label}':p,f'core_{label}':np.log1p(n/max(ec,1)),f'peri_{label}':np.log1p(p/max(ec,1))})
        for region in ['core','peri']:
            rows_for_region=core if region=='core' else peri
            broad_counts=rows_for_region.public_broad_class.value_counts()
            broad_only=rows_for_region.loc[rows_for_region.public_subtype_status.eq('undetermined'),'public_broad_class'].value_counts()
            for broad in schema['figure_classes']:
                count=int(broad_counts.get(broad,0));untyped=int(broad_only.get(broad,0))
                assert count==objects.at[uid,region+'_broad_count__'+broad] and untyped==objects.at[uid,region+'_broad_count_subtype_undetermined__'+broad]
                o['n_broad_'+region+'__'+broad]=count;o['n_broad_subtype_undetermined_'+region+'__'+broad]=untyped
                b['n_broad_'+region+'__'+broad]=count;b['n_broad_subtype_undetermined_'+region+'__'+broad]=untyped
        obs.append(o);barlow.append(b);ccs.append(ch.to_numpy())
        means.append(core[a.MARKERS].mean().to_numpy(dtype=float))
        morphs.append(core[list(a.MORPHOLOGY)].mean().to_numpy(dtype=float))
        cen=shapely.from_wkb(geom.at[uid,'core_wkb']).centroid
        lookup.append(dict(case_id=case,imageid=case,islet_key=name,combined_islet_id=key,object_class=cl,
                           centroid_x_um=cen.x*.3774,centroid_y_um=cen.y*.3774,area_um2=obj.core_area_um2,**axes))
        h=core[['INS_pos','GCG_pos','SST_pos']].dropna().astype(int).to_numpy()
        hn=h.sum(axis=1)
        rec=dict(meta,source_file='v33_native',islet_id=name,name=name,object_class=cl,cells_total=nc,
                 Multi_Pos=int((hn>1).sum()),Triple_Neg=int((hn==0).sum()))
        for idx,(m,pre) in enumerate(zip(['INS','GCG','SST'],['Ins','Glu','Stt'])):
            rec[pre+'_single']=int(((h[:,idx]==1)&(hn==1)).sum())
            rec[pre+'_any']=int(h[:,idx].sum());rec[pre+'_thr']=float(scales[m])
        stats.append(rec)
        for kind,rtype,suffix,records in [('core','islet_core','',core),('peri','islet_band','_exp20um',peri),('core_plus_peri','islet_union','_union',selected)]:
            region=name+suffix
            for layer,r in area.loc[(uid,kind)].iterrows():
                totals=dict(meta,source_file='v33_native',region=region,type=rtype,**{'class':structures[layer]},
                            area_um2=r.structure_area_um2,region_um2=r.region_area_um2,
                            area_density=r.structure_area_pct/100,count=int(r.component_count),_islet_name=name,_region_type=rtype)
                targets.append(totals)
            for marker in a.REGION_MARKERS:
                val=records[marker].dropna();gates=records[marker+'_pos'].dropna();n=len(val)
                assert n==len(gates)
                region_markers.append(dict(meta,source_file='v33_native',region=region,region_type=rtype,marker=marker,n_cells=n,
                    mean=val.mean(),SD=val.std(),k=np.nan,threshold=scales[marker],pos_count=gates.sum(),
                    pos_frac=gates.sum()/n if n else np.nan,_islet_name=name,_region_type=rtype))
        cell_fields=['cell_uuid','x_um','y_um','phenotype','public_broad_class','public_subtype_status','public_display_label','generic_epithelial_marker_evidence','region','Cell Area','Nucleus Area','Ki67_pos',*FLAGS,*a.OVERLAP_COLUMNS,*a.MARKERS]
        published=selected[cell_fields].rename(columns={'x_um':'X_centroid','y_um':'Y_centroid','region':'cell_region'})
        published.insert(1,'qupath_object_id',uid)
        atomic_csv(published,stage/'cells'/(key+'.csv'))
        graph_records=published.loc[published.public_subtype_status.eq('assigned').fillna(False)]
        graph_fields=['cell_region','phenotype','crossed_frac_nerve','crossed_frac_lymphatic','crossed_frac_vessel']
        graphfolder=shards/'trajectory_cells';graphfolder.mkdir(exist_ok=True,parents=True)
        atomic_csv(graph_records[graph_fields],graphfolder/(key+'.csv'))
    combined=ad.AnnData(np.array(means,dtype='float32'),obs=pd.DataFrame(obs).set_index('islet_id',drop=False),var=pd.DataFrame(index=a.MARKERS))
    combined.obsm['phenotype_counts']=np.array(ccs,dtype='float32')
    combined.obsm['phenotype_proportions']=combined.obsm['phenotype_counts']/combined.obs.total_cells.replace(0,np.nan).to_numpy()[:,None]
    combined.obsm['morphology']=np.array(morphs,dtype='float32')
    combined.obs.index.name=None;combined.write_h5ad(shards/(tag+'.h5ad'),compression='gzip')
    for folder,data in [('features',barlow),('lookup',lookup),('comp',stats),('targets',targets),('markers',region_markers)]:
        save(pd.DataFrame(data),shards/folder/file,False)
    status=meta['Donor Status']
    tissue=sv[['x_um','y_um','phenotype','public_broad_class','public_subtype_status','public_display_label','generic_epithelial_marker_evidence','display_region','display_name','assigned_core_uuid','Ki67_pos',*FLAGS,*a.OVERLAP_COLUMNS]].rename(columns={'x_um':'X_centroid','y_um':'Y_centroid','display_region':'cell_region','display_name':'islet_name'})
    tissue=tissue.rename_axis('cell_uuid').reset_index()
    atomic_csv(tissue,stage/'donors'/f'{case}.csv')
    distance=sv[['phenotype','public_broad_class','public_subtype_status','assigned_core_uuid','display_parent','display_name','display_region','native_parent_kind','signed_dist','signed_dist_islet','Ki67_pos',*FLAGS]].rename(columns={'display_region':'cell_region'}).join(measured[[m+'_pos' for m in a.POS_MARKERS]])
    for field in ['subtype_status','subtype','identity_resolution']:distance[field]=inv.loc[distance.index,field]
    distance.insert(0,'cell_uuid',distance.index)
    distance.insert(0,'case_id',case);distance.insert(1,'donor_status',status)
    save(distance,shards/'distance'/file,False)
    kde=distance.loc[distance.cell_region.ne('tissue'),['case_id','donor_status','cell_uuid','assigned_core_uuid','display_parent','display_name','native_parent_kind','cell_region','phenotype','public_broad_class','public_subtype_status','subtype_status','subtype','identity_resolution','signed_dist']].copy()
    kde['is_immune']=kde.public_broad_class.eq('Immune').fillna(False);kde['phenotype']=kde.phenotype.map(a.safe)
    save(kde,shards/'kde'/file,False)
    source_cells=inv.loc[sv.index,['phenotype','public_broad_class','public_subtype_status','public_display_label','generic_epithelial_marker_evidence','typing_route','rule_version','disposition']].join(sv[['display_parent','assigned_core_uuid','display_region','display_name','x_um','y_um','Ki67_pos',*FLAGS,*a.OVERLAP_COLUMNS]])
    save(source_cells.rename_axis('object_id').reset_index(),stage/'cell_types'/f'{case}.parquet',False)
    single_rows=single_object_categories(objects,memb,inv)
    census=dict(case_id=case,donor_status=status,tissue_area_mm2=area_status['tissue_area_mm2'],
                islets=int(objects.new_class.eq('Islet').sum()),clusters=int(objects.new_class.eq('EndocrineCluster').sum()),
                singles=len(single_rows),**single_object_counts(single_rows))
    for k in ['islets','clusters','singles']:census[k+'_per_mm2']=census[k]/census['tissue_area_mm2']
    (shards/(tag+'.json')).write_text(json.dumps(census,indent=2)+'\n')
    print(tag,len(obs),len(tissue),flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument('--donors',nargs='+');p.add_argument('--workers',type=int,default=4);p.add_argument('--science',type=Path,default=SCI);p.add_argument('--stage',type=Path,default=STAGE);p.add_argument('--shards',type=Path,default=SUMMARY)
    args=p.parse_args();args.shards.mkdir(parents=True,exist_ok=True);setup_folder(args.stage)
    labels,freq=prepare_cohort(args.science);donors=get_donor_meta()
    tags=args.donors or sorted(f.stem for f in (args.science/'inventory').glob('*.parquet'))
    assert args.donors or len(tags)==20
    with ProcessPoolExecutor(args.workers) as pool:
        jobs=[pool.submit(donor_source,tag,args.science,args.stage,args.shards,labels,freq,donors) for tag in tags]
        for job in jobs:job.result()
if __name__=='__main__':main()
