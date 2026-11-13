#!/usr/bin/env python3
"""Export the November analysis tables through the established native Prism writer."""
from pathlib import Path
import ast
import json
import re
import shutil
import numpy as np
import pandas as pd
from lxml import etree as ET

import app_hypotheses_prism_20261026 as tables


ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT/'output/app_hypotheses_20261104'
OUT = RUN/'prism'
GROUPS = tables.GROUPS


def split_paths(value):
    if isinstance(value,list):return value
    if value is None or pd.isna(value):return []
    text=str(value).strip()
    if not text:return []
    if text.startswith('['):return ast.literal_eval(text)
    return [item.strip() for item in text.split(';') if item.strip()]


def resolve(value,family):
    relative=Path(value)
    candidates = [relative] if relative.is_absolute() else [RUN/relative, family/relative, ROOT/relative]
    for candidate in candidates:
        path=candidate.resolve()
        if path.is_file() and path.is_relative_to(RUN):return path
    raise FileNotFoundError(f'Current manifest source {value!r} in {family}')


def figures():
    rows=[]
    for family in ['shared','h1_h4','h5','h6_h8','h9_h10']:
        directory=RUN/family
        csv=directory/'figure_manifest.csv'
        js=directory/'figure_manifest.json'
        if csv.is_file():
            records=pd.read_csv(csv).to_dict('records');manifest=csv
        elif js.is_file():
            obj=json.loads(js.read_text());records=obj['figures'] if isinstance(obj,dict) else obj;manifest=js
        else:raise FileNotFoundError(f'Final figure manifest for {family}')
        tables.SOURCES[str(manifest.relative_to(RUN))]=tables.sha(manifest)
        dest=OUT/'manifests'/family/manifest.name;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(manifest,dest)
        for record in records:
            stem=record['stem']
            image_path=record.get('png') or record.get('figure')
            others=record.get('figure_files',[])
            if not image_path and others:image_path=next(item for item in others if str(item).endswith('.png'))
            if not image_path:image_path='figures/'+stem+'.png'
            image=resolve(image_path,directory)
            legend=resolve(record.get('legend') or image.with_name(stem+'_legend.txt'),directory)
            values=record.get('plot_data',record.get('source_csv',record.get('data_csv',record.get('data',[]))))
            data=[resolve(path,directory) for path in split_paths(values)]
            statistics=[resolve(path,directory) for path in split_paths(record.get('statistics'))]
            assert data,stem
            rows.append({'family':family,'stem':stem,'image':image,'legend':legend,'data':data,'statistics':statistics})
    return rows


def add_native_donor_columns(path,frame):
    if not {'case_id','donor_status'}<=set(frame) or 'islet_id' in frame:return
    value=next((v for v in ['standardized_beta','difference_density_mm2','coverage_core_immune_slope','spatial_score_all20_display','value','estimate','occupancy_percent'] if v in frame),None)
    if value is None:return
    dims=[v for v in ['hypothesis','model','analysis','endpoint','feature','field','variable','metric','variant','cluster','width_um','region','compartment'] if v in frame]
    groups=frame.groupby(dims,dropna=False) if dims else [('all',frame)]
    for label,sub in groups:
        ids=pd.to_numeric(sub.case_id,errors='coerce')
        if len(sub) and ids.notna().all() and sub.case_id.is_unique and set(sub.donor_status)<=set(GROUPS):
            tables.group_table(path,sub,value,path.stem+' — '+str(label),str(label))


def add_h1_welch_tables(path, frame):
    if path.stem == 'h1_welch_group_means':
        ordered = frame.set_index('donor_status').loc[GROUPS].reset_index()
        values = pd.DataFrame({
            'Disease state': ordered.donor_status,
            'Group position': range(len(ordered)),
            'Mean donor coefficient': ordered['mean'],
            'Upper_95CI': ordered.upper,
            'Lower_95CI': ordered.lower,
        })
        tables.register('H1_Welch_group_means_CI', 'H1 mean donor coefficients by disease state',
            values, ['Mean donor coefficient','Upper_95CI','Lower_95CI'], path,
            'Each point is a disease-group mean of the independent donor coefficients. The accompanying limits are the individual two-sided 95% confidence interval for each group mean.',
            x='Group position', ci=True)
    elif path.stem == 'h1_welch_pairwise':
        labels = frame.group_1 + ' minus ' + frame.group_2
        values = pd.DataFrame({
            'Comparison': labels,
            'Comparison position': range(len(frame)),
            'Difference in group means': frame.mean_difference,
            'Upper_95CI': frame.upper,
            'Lower_95CI': frame.lower,
        })
        tables.register('H1_Welch_pair_differences_CI', 'H1 differences in mean donor coefficients',
            values, ['Difference in group means','Upper_95CI','Lower_95CI'], path,
            'Each difference subtracts the second named disease-group mean from the first. Limits are individual two-sided Welch 95% confidence intervals.',
            x='Comparison position', ci=True)
        columns = ['n_1','n_2','mean_difference','SE','df','t','lower','upper','p_value','p_BH']
        tests = frame[columns].copy()
        tests.insert(0, 'Comparison', labels)
        tables.register('H1_Welch_pairwise_tests', 'H1 pairwise Welch tests', tests, columns, path,
            'Rows name the first-minus-second contrasts. Columns retain their two-sided test statistics, degrees of freedom, individual confidence limits, raw p values and Benjamini–Hochberg p values for the three pairs.')
    elif path.stem == 'h1_welch_plot_coordinates':
        identifiers = frame.kind + ' | ' + frame.label
        is_donor = frame.case_id.notna()
        identifiers.loc[is_donor] += ' | ' + pd.to_numeric(frame.loc[is_donor,'case_id']).astype(int).astype(str)
        coordinates = frame[['x','y','lower','upper']].copy()
        coordinates.insert(0, 'Plotted mark', identifiers)
        tables.register('EXACT_'+str(path.relative_to(RUN)), 'H1 Welch figure coordinates', coordinates,
            ['x','y','lower','upper'], path,
            'Rows identify individual donors, group means or signed pairwise differences. The x and y columns retain the source display coordinates. Limits apply to the coefficient axis in each panel.')
        donors = frame.loc[frame.kind.eq('donor')]
        for group, points in donors.groupby('label'):
            xy = pd.DataFrame({
                'Donor ID': pd.to_numeric(points.case_id).astype(int).astype(str),
                'Plotted X': points.x,
                'Donor coefficient': points.y,
            })
            tables.register('H1_Welch_plotted_donors_'+group, 'Plotted H1 donor coefficients — '+group,
                xy, ['Donor coefficient'], path, 'Each row preserves the identified donor’s exact horizontal display position and adjusted coefficient.', x='Plotted X')
        means = frame.loc[frame.kind.eq('group mean')]
        xy = pd.DataFrame({'Group':means.label, 'Plotted X':means.x, 'Mean donor coefficient':means.y,
                           'Upper_95CI':means.upper, 'Lower_95CI':means.lower})
        tables.register('H1_Welch_plotted_group_means', 'Plotted H1 group means and intervals', xy,
            ['Mean donor coefficient','Upper_95CI','Lower_95CI'], path,
            'X values reproduce the positions of the plotted group means. Y is the mean donor coefficient with its individual 95% confidence limits.', x='Plotted X', ci=True)
        pairs = frame.loc[frame.kind.eq('pairwise difference')]
        for row in pairs.itertuples():
            xy = pd.DataFrame({'Point':['Lower limit','Difference','Upper limit'],
                               'Plotted X':[row.lower,row.x,row.upper], 'Plotted Y':[row.y]*3})
            tables.register('H1_Welch_horizontal_'+row.label, 'Horizontal H1 interval — '+row.label,
                xy, ['Plotted Y'], path,
                'The three X coordinates reproduce the lower confidence limit, signed difference and upper confidence limit at the same plotted Y position.', x='Plotted X')


def add_xy(path,frame):
    tag=str(path.relative_to(RUN))
    if {'x','y','donor_status'}<=set(frame):
        measurements={
            'h1_raw_scatter':('Core fraction of nearby immune cells','Core Beta cells/mm²'),
            'h2_raw_scatter':('ColIV coverage of nonvascular boundary (%)','Core immune cells/mm²'),
            'h4_raw_scatter':('Macrophages among LGALS3-positive source cells (%)','Core Beta cells/mm²'),
            'h1_core_immune_density':('Core immune cells/mm²','Core Beta cells/mm²'),
            'h1_peri_immune_density':('Peri immune cells/mm²','Core Beta cells/mm²'),
            'h1_outer_immune_density':('Outer-field immune cells/mm²','Core Beta cells/mm²'),
            'h6_raw_scatter':('Excess Beta–Alpha/Delta adjacency (percentage points)','Core Beta cells/mm²'),
            'h7_raw_scatter':('Peri nerve area within 20 µm of capillary (%)','Core Beta cells/mm²'),
            'h8_raw_scatter':('Immune cells/mm² valid tissue','Small Beta-bearing clusters/mm² valid tissue')}
        unit_x,unit_y=next((v for name,v in measurements.items() if path.stem.startswith(name)),('X','Y'))
        for group,d in frame.groupby('donor_status'):
            d=d.dropna(subset=['x','y']);ident=next(c for c in ['islet_id','tile_id','observation_id','object_id','case_id'] if c in d)
            z=d[[ident,'x','y']].rename(columns={ident:'Observation_ID','x':unit_x,'y':unit_y})
            tables.register('XY_RAW_'+tag+'_'+group,path.stem+' — '+group,z,[unit_y],path,
                f'Raw scatter values. X uses {unit_x} and Y uses {unit_y}. Row titles are persistent source {ident} values. Disease groups are distinct. The source CSV contains all identifiers and measurement names.',x=unit_x)
    if {'nonpositive_excess','positive_excess','case_id','donor_status'}<=set(frame):
        ident='paired_stratum_id' if 'paired_stratum_id' in frame else 'case_id'
        for group,d in frame.groupby('donor_status'):
            z=d[[ident,'nonpositive_excess','positive_excess']].rename(columns={ident:'Matched_ID'})
            tables.register('PAIRED_MATCHED_'+tag+'_'+group,path.stem+' — '+group,z,list(z)[1:],path,
                f'Each row preserves the source {ident} matching of nonpositive and positive excess adjacency. Values are mean core Beta-cell densities in cells/mm². The source CSV specifies donor, composition/size strata or donor-level aggregation and object counts.',paired=True)
    if {'mid','mean','feature','donor_status'}<=set(frame):
        for feature,d in frame.groupby('feature'):
            d=d.copy();cols=['donor_status','case_id'] if 'case_id' in d else ['donor_status']
            d['Series']=d[cols].astype(str).agg(' | '.join,axis=1)
            w=d.pivot(index='mid',columns='Series',values='mean').sort_index().reset_index();w.insert(0,'Rank_bin',np.arange(1,len(w)+1))
            tables.register('XY_DPT_'+tag+'_'+feature,path.stem+' — '+feature,w,list(w)[2:],path,
                'X is the original 20-bin rank-pseudotime midpoint. Y gives arithmetic means in the named donor or disease series. Missing bins remain blank. Counts and feature metadata are retained in the source CSV.',x='mid')
    if {'leiden_0.5','mean','feature','case_id','donor_status'}<=set(frame):
        clusters=sorted(pd.read_csv(RUN/'shared/app_states.csv')['leiden_0.5'].dropna().astype(int).unique())
        for feature,d in frame.groupby('feature'):
            matrix=d.groupby(['donor_status','leiden_0.5'])['mean'].mean().unstack().reindex(index=GROUPS,columns=clusters)
            matrix.columns=['Cluster '+str(c) for c in matrix.columns];matrix=matrix.reset_index()
            tables.register('HEATMAP_'+tag+'_'+feature,path.stem+' — '+feature,matrix,list(matrix)[1:],path,
                'Each disease/cluster cell is the arithmetic mean of the included donor means, as in the source heatmap. All 11 saved clusters are retained. A missing disease/cluster combination remains blank.')
    if {'kind','scope','group','ratio','lower','upper'}<=set(frame):
        for kind,d in frame.groupby('kind'):
            d=d.dropna(subset=['ratio','lower','upper']);label=d.scope.astype(str)+' | '+d.group.astype(str)
            z=pd.DataFrame({'Population':label,'X':np.arange(1,len(d)+1),'Ratio':d.ratio,
                'Upper_95CI':d.upper,'Lower_95CI':d.lower})
            tables.register('CI_RATIO_'+tag+'_'+kind,'Immune localization companion — '+kind,z,['Ratio','Upper_95CI','Lower_95CI'],path,
                'Points are the supplied ratio estimates with actual upper/lower 95% confidence limits. Row labels distinguish pooled, disease-interaction and independently fitted T1D models.',x='X',ci=True)
    if {'near_density_mm2','reference_density_mm2','case_id','donor_status'}<=set(frame):
        grouping=['donor_status','width_um'] if 'width_um' in frame else ['donor_status']
        for label,d in frame.groupby(grouping):
            if not d.case_id.is_unique:continue
            z=d[['case_id','near_density_mm2','reference_density_mm2']].rename(columns={'case_id':'Donor_ID'})
            tables.register('PAIRED_'+tag+'_'+str(label),path.stem+' — '+str(label),z,list(z)[1:],path,
                'Each row is one donor. Columns retain paired near-crossing and reference compartment densities in cells/mm².',paired=True)
    if {'value','lower','upper'}<=set(frame):
        d=frame.dropna(subset=['value','lower','upper'])
        if len(d):
            names=[c for c in ['hypothesis','variant','donor_status'] if c in d]
            labels=d[names].astype(str).agg(' | '.join,axis=1) if names else d.index.astype(str)
            z=pd.DataFrame({'Label':np.asarray(labels),'X':np.arange(1,len(d)+1),'Estimate':d.value.to_numpy(),
                'Upper_95CI':d.upper.to_numpy(),'Lower_95CI':d.lower.to_numpy()})
            tables.register('CI_VALUE_'+tag,path.stem+' — estimates and confidence intervals',z,['Estimate','Upper_95CI','Lower_95CI'],path,
                'The central value and supplied upper/lower 95% confidence limits are model estimates. Confidence limits use the numerical values directly.',x='X',ci=True)
    if path.stem=='all_h2_donor_core_peri_profiles':
        z=frame[['case_id','core_density','peri_density','outer_density']].rename(columns={'case_id':'Donor_ID'})
        tables.register('PAIRED_H9_densities','Core, peri and outer immune densities',z,list(z)[1:],path,
            'Columns pair arithmetic means of the object-specific immune densities for the same donor, in cells/mm².',paired=True)
    pairs={'donor_slopes':('tissue_beta_density_mm2','coverage_core_immune_slope'),
        'conditional_regression_lines':('tissue_beta_density_mm2','fitted_coefficient'),
        'all_h2_donor_core_peri_profiles':('boundary_coverage_percent','core_density')}
    if path.stem in pairs:
        x,y=pairs[path.stem]
        for group,d in frame.groupby('donor_status'):
            d=d.dropna(subset=[x,y]);z=d[[x,y]].copy()
            z.insert(0,'Source_ID',d.case_id if 'case_id' in d else np.arange(1,len(d)+1))
            tables.register('XY_DONOR_'+tag+'_'+group,path.stem+' — '+group,z,[y],path,
                f'X is {x}. Y is {y}. Donor IDs identify observations. Fitted lines retain their source grid locations.',x=x)
    if path.stem in ['fixed_score_and_clinical_measurements','clinical_input_points']:
        x='spatial_score_all20_display' if 'spatial_score_all20_display' in frame else 'tissue_beta_density_mm2'
        for group,d in frame.groupby('donor_status'):
            c=d.C_peptide_censored.astype(str).str.lower().eq('true')
            z=pd.DataFrame({'Donor_ID':d.case_id,x:d[x],'Measured_ng_mL':d.C_peptide_ng_mL.where(~c),
                            'Upper_bound_ng_mL':d.C_peptide_ng_mL.where(c)})
            tables.register('XY_CLINICAL_'+tag+'_'+group,path.stem+' — '+group,z,['Measured_ng_mL','Upper_bound_ng_mL'],path,
                'Each row is one donor. C-peptide observations and the below-limit upper bound use separate columns. Concentrations are in ng/mL.',x=x)
    if {'islet_id','umap_1','umap_2'}<=set(frame):
        d=frame.dropna(subset=['umap_1','umap_2']).copy()
        if not len(d):return
        ids=d.islet_id.astype(str)
        if 'case_id' in d:ids=d.case_id.astype(str)+' | '+ids
        y=['umap_2']+[c for c in ['pseudotime','pt_rank','leiden_0.5'] if c in d]
        z=d[['umap_1',*y]].copy();z.insert(0,'Object',ids)
        tables.register('UMAP_'+str(path.relative_to(RUN)),path.stem+' — map coordinates',z,y,path,
            'X is saved UMAP 1 and the first Y column is saved UMAP 2. State and pseudotime values are color metadata. Row titles retain donor/object identity.',x='umap_1')
    if {'observed','baseline_prediction','augmented_prediction','case_id','donor_status'}<=set(frame):
        for model in ['baseline','augmented']:
            y=model+'_prediction';z=frame[['observed',y]].copy()
            z.insert(0,'Donor',frame.donor_status+' | '+frame.case_id)
            tables.register(path.stem+'_'+model+'_prediction',path.stem+' — '+model,z,[y],path,
                'X is observed natural-log C-peptide and Y is the prediction for the held-out donor. All rows are measured donors. The below-limit case is retained in separate tables.',x='observed')
    if path.stem=='all_six_T1D_observations_and_predictions':
        c=frame.C_peptide_censored.astype(str).str.lower().eq('true')
        z=pd.DataFrame({'Donor_ID':frame.case_id,'Measured_C_peptide_ng_mL':frame.C_peptide_ng_mL.where(~c),
            'Censored_upper_bound_ng_mL':frame.C_peptide_ng_mL.where(c),'Baseline_predicted_median_ng_mL':frame.baseline_predicted_median_ng_mL,
            'Augmented_predicted_median_ng_mL':frame.augmented_predicted_median_ng_mL})
        tables.register('clinical_six_T1D','Recorded and predicted C-peptide in six T1D donors',z,list(z)[1:],path,
            'Each row is one T1D donor. Measured concentrations and the recorded upper bound use separate columns. Predicted values are medians in ng/mL.',paired=True)


def statistics_sources():
    files={RUN/'primary_statistics.csv'}
    for directory in ['h1_h4','h5','h6_h8','h9_h10']:
        area=RUN/directory
        files.update(p for p in area.glob('*.csv') if re.search(r'test|comparison|statistic|estimate|audit',p.stem,re.I))
        files.update((area/'statistics').rglob('*.csv'))
        files.update(p for p in (area/'models').glob('*.csv') if not re.search('objects|inputs|tiles_with_states',p.stem))
    clinical=RUN/'h9_h10/h10/data'
    files.update(p for p in clinical.glob('*.csv') if any(label in p.stem for label in ['model_metrics','coefficients','error_by_group','comparisons','diagnostics','independent_validation']))
    return files


def main():
    tables.RUN=RUN;tables.OUT=OUT;tables.SOURCES.clear();tables.REGISTERED.clear()
    writer=tables.writer;writer.OUT=OUT;writer.TABLES=[];writer.FIGURES=[];writer.INS_NOTICE=OUT/'.unused_historical_notice'
    for name in ['csv','txt','source_csv','statistics','plots','legends','support','manifests']:(OUT/name).mkdir(parents=True,exist_ok=True)
    shutil.copy2(ROOT/'output/prism_export_20261026/support/Prism8XMLSchema.xsd',OUT/'support/Prism8XMLSchema.xsd')
    manifest=figures()
    source_files={p for row in manifest for p in row['data']+row['statistics']}
    statistics=statistics_sources()|{p for row in manifest for p in row['statistics']}
    all_paths=sorted(source_files | statistics)
    for path in sorted(source_files):
        if path.suffix!='.csv':continue
        frame=tables.read(path);add_native_donor_columns(path,frame);add_h1_welch_tables(path,frame);add_xy(path,frame)
    tables.representation_tables([path for path in all_paths if path.suffix=='.csv' and path.stem!='h8_census_with_states'])
    # The Welch coordinate table above assigns identities to both donor rows and summary marks.
    tables.exact_tables([path for path in all_paths if path.suffix=='.csv' and path.stem!='h1_welch_plot_coordinates'])
    for path in statistics:
        dest=OUT/'statistics'/path.relative_to(RUN);dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(path,dest)
    index=[]
    for row in manifest:
        key=tables.key(row['family']+'_'+row['stem'])
        writer.figure(key,row['image'],row['legend'])
        for path in [row['image'],row['legend']]:tables.SOURCES[str(path.relative_to(RUN))]=tables.sha(path)
        sources=[str(path.relative_to(RUN)) for path in row['data']]
        test_sources=[str(path.relative_to(RUN)) for path in row['statistics']]
        native=[spec['key'] for spec in writer.TABLES if str(Path(spec['source']).relative_to(RUN.relative_to(ROOT))) in sources]
        native_tests=[spec['key'] for spec in writer.TABLES if str(Path(spec['source']).relative_to(RUN.relative_to(ROOT))) in test_sources]
        index.append({'figure':key,'image':str(row['image'].relative_to(RUN)),'legend':str(row['legend'].relative_to(RUN)),
            'source_csv':sources,'native_tables':native,'statistics_csv':test_sources,'native_statistics_tables':native_tests})
    validation=writer.prism_file()
    original=OUT/'Islet_Explorer_plot_data.pzfx';target=OUT/'App_Hypotheses_plot_data.pzfx'
    doc=ET.parse(str(original));notes=doc.find('.//{'+writer.NS+'}Info/{'+writer.NS+'}Notes')
    version=doc.find('.//{'+writer.NS+'}Created/{'+writer.NS+'}OriginalVersion')
    version.set('CreatedByVersion','2026.11.04')
    doc.find('.//{'+writer.NS+'}Info/{'+writer.NS+'}Title').text='Islet Explorer component-v2 hypothesis data'
    for element,spec in zip(doc.xpath('//p:Table',namespaces={'p':writer.NS}),writer.TABLES):
        if spec['ci'] and spec['numeric'][0] in ['Ratio','Mean donor coefficient','Difference in group means']:
            element.find('{'+writer.NS+'}YColumn/{'+writer.NS+'}Title').text=spec['numeric'][0]
    notes.text='November 4 component-v2 H1–H10 donor, object and clinical data. Scan figure_index.csv for each graph and its source tables. Disease groups contain independent donors. C-peptide upper bounds are stored separately from measured concentrations. Confidence intervals use estimate, upper and lower limits. Plot images and legends accompany the native tables.'
    doc.write(str(target),xml_declaration=True,encoding='UTF-8',pretty_print=True)
    ET.XMLSchema(ET.parse(str(OUT/'support/Prism8XMLSchema_plain_cells.xsd'))).assertValid(ET.parse(str(target)))
    original.unlink()
    pd.DataFrame(index).to_csv(OUT/'figure_index.csv',index=False)
    pd.DataFrame([{k:v for k,v in entry.items() if k!='frame'}|{'rows':len(entry['frame'])} for entry in writer.TABLES]).to_csv(OUT/'table_index.csv',index=False)
    assert all(tables.sha(RUN/k)==v for k,v in tables.SOURCES.items()),'Current sources changed during export'
    slots=pd.read_csv(RUN/'primary_statistics.csv').hypothesis.tolist()
    assert set(slots)=={f'H{i}' for i in range(1,11)} and len(slots)==10
    validation.update(component_release='uniform-20donor-20261102-component-app-v2',source_hashes_match=True,
        n_source_files=len(tables.SOURCES),figures=len(manifest),hypothesis_slots=slots,
        graph_sources_with_native_tables=sum(bool(row['native_tables']) for row in index),
        quantitative_INS_endpoints=0,exporter_sha256=tables.sha(__file__),prism_sha256=tables.sha(target))
    (OUT/'source_hashes.json').write_text(json.dumps(tables.SOURCES,indent=2)+'\n')
    (OUT/'validation.json').write_text(json.dumps(validation,indent=2)+'\n')
    (OUT/'README.md').write_text('# November component-v2 figures in Prism\n\nOpen `App_Hypotheses_plot_data.pzfx` in GraphPad Prism. `figure_index.csv` maps each figure to its source CSV files and native tables. Donor group tables, matched measurements, estimates with confidence intervals and XY coordinates preserve their source units. Complete source files retain categorical fields and identifiers. Statistics are also supplied in `statistics`.\n\nThe existing native writer verifies every numeric cell, row identity and the GraphPad plain-cell schema. Validation is recorded in `validation.json`. Desktop Prism opening was not available in this environment.\n')
    print(json.dumps(validation),flush=True)


if __name__=='__main__':main()
