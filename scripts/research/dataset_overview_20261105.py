#!/usr/bin/env python3
"""Full-cohort dataset overview using the app's accepted cells and display vocabulary."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib
import json
import subprocess
import textwrap
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

ROOT=Path(__file__).resolve().parents[2]
APP=ROOT/'data/development/uniform-20donor-20261102-component-app-v2'
OUT=ROOT/'output/h1_multipanel_20261105/dataset_overview'
DATA=OUT/'data';FIG=OUT/'figures'
GROUPS=['ND','Aab+','T1D']
STATUS_COLORS={'ND':'#3778a8','Aab+':'#c26736','T1D':'#34854f'}
ORDER=['Endocrine','Immune','Exocrine','Stromal','Endothelial','Neural','Unclassified']
DISPLAY={name:name for name in ORDER}
# Existing High Contrast parent colors; unresolved assignments use its Unknown color.
BROAD_COLORS={'Endocrine':'#8D6E63','Immune':'#283593','Exocrine':'#00ACC1',
              'Stromal':'#A6A000','Endothelial':'#FF7043','Neural':'#AB47BC',
              'Unclassified':'#BDBDBD'}


def sha(path):
    with Path(path).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def count_donor(path):
    cells=pd.read_parquet(path,columns=['object_id','phenotype','cell_region'])
    assert cells.object_id.is_unique and cells.phenotype.notna().all()
    assert cells.phenotype.astype(str).str.len().gt(0).all()
    counts=cells.phenotype.value_counts().rename_axis('raw_phenotype').reset_index(name='cells')
    counts['case_id']=path.stem
    regions=cells.groupby(['cell_region','phenotype'],observed=True).size().reset_index(name='cells')
    regions=regions.rename(columns={'phenotype':'raw_phenotype'});regions['case_id']=path.stem
    return counts,regions,dict(case_id=path.stem,cells=len(cells),cell_types_sha256=sha(path))


def app_mapping(raw_labels):
    # Execute only the actual app's label projection and palette resolver; do not source the app.
    raw_path=DATA/'raw_labels.csv'
    pd.DataFrame({'raw_phenotype':raw_labels}).to_csv(raw_path,index=False)
    code=r'''
args <- commandArgs(trailingOnly=TRUE)
root <- args[1]; source <- args[2]; destination <- args[3]
load_assignment <- function(path, name) {
  parsed <- parse(path)
  for (ex in parsed) {
    if (is.call(ex) && identical(ex[[1]], as.name("<-")) &&
        identical(ex[[2]], as.name(name))) {eval(ex, envir=.GlobalEnv); return(invisible(NULL))}
  }
  stop(paste("Assignment not found",name))
}
globals <- file.path(root,"app/shiny_app/R/00_globals.R")
for (nm in c("MACROPHAGE_LABELS","MACROPHAGE_LABEL_PATTERN","MACROPHAGE_MARKERS",
             "MACROPHAGE_KEY_PATTERN","is_macrophage_label","macrophage_profile","macrophage_collapse",
             "UNCLASSIFIED_KEYS","UNCLASSIFIED_PARENT","UNCLASSIFIED_RAW_TO_KEY",
             "unclassified_collapse","phenotype_collapse")) load_assignment(globals,nm)
palette_path <- file.path(root,"app/shiny_app/R/drilldown_helpers.R")
for (nm in c("PHENOTYPE_COLORS_HIGH_CONTRAST","with_unclassified_family","phenotype_palette_for"))
  load_assignment(palette_path,nm)
palette <- with_unclassified_family(PHENOTYPE_COLORS_HIGH_CONTRAST)
d <- read.csv(source,stringsAsFactors=FALSE)
d$app_category <- phenotype_collapse(d$raw_phenotype,markers=character(0))
categories <- unique(d$app_category[!startsWith(d$app_category,"Conflict ")])
colors <- phenotype_palette_for(categories,palette)
d$app_color <- unname(colors[d$app_category])
write.csv(d,destination,row.names=FALSE,na="")
'''
    helper=DATA/'read_app_display_mapping.R'
    helper.write_text(code)
    dest=DATA/'app_display_mapping.csv'
    subprocess.run(['Rscript',str(helper),str(ROOT),str(raw_path),str(dest)],check=True)
    mapping=pd.read_csv(dest)
    groups=json.loads((APP/'uniform_release.json').read_text())['label_groups']
    def broad(label):
        if label in groups['endocrine']:return 'Endocrine'
        if label in groups['immune']:return 'Immune'
        if label in ['Endothelium Blood Vessel','Endothelium Lymphatic']:return 'Endothelial'
        if label in ['Exocrine','Stromal','Neural']:return label
        return 'Unclassified'
    mapping['category']=mapping.raw_phenotype.map(broad)
    conflict=mapping.raw_phenotype.str.startswith('Conflict ')
    mapping['color']=mapping.category.map(BROAD_COLORS)
    mapping['figure_label']=mapping.category.map(DISPLAY)
    mapping['presentation_aggregation']='Broad cell-type grouping for the dataset overview; source identities unchanged'
    assert mapping.color.notna().all() and mapping.figure_label.notna().all()
    assert set(mapping.category)==set(ORDER) and conflict.sum()==14
    return mapping


def main():
    DATA.mkdir(parents=True,exist_ok=True);FIG.mkdir(exist_ok=True)
    paths=sorted((APP/'cell_types').glob('*.parquet'))
    assert len(paths)==20
    with ThreadPoolExecutor(5) as executor:results=list(executor.map(count_donor,paths))
    raw=pd.concat([x[0] for x in results],ignore_index=True)
    raw_regions=pd.concat([x[1] for x in results],ignore_index=True)
    hashes=pd.DataFrame([x[2] for x in results])
    assert hashes.cells.sum()==3199606 and raw.cells.sum()==3199606
    assert raw.raw_phenotype.nunique()==44
    source_audit=pd.read_csv(ROOT/'output/app_hypotheses_20261104/shared/donor_source_audit.csv',dtype={'case_id':str})
    merged=hashes.merge(source_audit,on='case_id',validate='one_to_one',suffixes=('_now','_prior'))
    assert (merged.cell_types_sha256_now==merged.cell_types_sha256_prior).all()
    assert (merged.cells==merged.accepted_cells).all()
    assert merged.edge_source_vs_served_tissue_difference_um2.eq(0).all()
    census=pd.read_csv(APP/'census.csv',dtype={'case_id':str})
    objects=pd.read_csv(APP/'endocrine_objects_by_donor.csv',dtype={'case_id':str})
    metadata=pd.read_csv(APP/'donor_metadata.csv',dtype={'case_id':str})
    donor=objects[['case_id','donor_status','tissue_area_mm2','islets','clusters','singles']].merge(
        hashes[['case_id','cells']],on='case_id',validate='one_to_one').merge(
        metadata[['case_id','npod_case_id','age_years_npod','sex','t1d_duration_years']],
        on='case_id',validate='one_to_one')
    q=donor.merge(census[['case_id','analysed','tissue_area_mm2','islets','clusters','singles']],
                  on='case_id',validate='one_to_one',suffixes=('','_census'))
    assert (q.cells==q.analysed).all()
    for field in ['tissue_area_mm2','islets','clusters','singles']:
        assert np.allclose(q[field],q[field+'_census'],atol=1e-10)
    q=donor.merge(source_audit[['case_id','tissue_area_mm2']],on='case_id',validate='one_to_one',suffixes=('','_audit'))
    assert np.allclose(q.tissue_area_mm2,q.tissue_area_mm2_audit,atol=1e-10)
    donor['disease_order']=donor.donor_status.map(dict(zip(GROUPS,range(3))))
    donor['numeric_case']=pd.to_numeric(donor.case_id)
    donor=donor.sort_values(['disease_order','numeric_case']).drop(columns=['disease_order','numeric_case'])
    assert donor.groupby('donor_status').size().to_dict()=={'ND':7,'Aab+':7,'T1D':6}
    donor.to_csv(DATA/'donor_details.csv',index=False)
    raw=raw.merge(donor[['case_id','donor_status','cells']],on='case_id',validate='many_to_one',suffixes=('','_total'))
    # Complete all 44 phenotype × 20 donor combinations, including zero counts.
    labels=sorted(raw.raw_phenotype.unique())
    full=pd.MultiIndex.from_product([donor.case_id,labels],names=['case_id','raw_phenotype']).to_frame(index=False)
    raw=full.merge(raw[['case_id','raw_phenotype','cells']],how='left',on=['case_id','raw_phenotype'],validate='one_to_one')
    raw['cells']=raw.cells.fillna(0).astype(int)
    raw=raw.merge(donor[['case_id','donor_status','cells']],on='case_id',validate='many_to_one',suffixes=('','_total'))
    raw=raw.rename(columns={'cells_total':'total_cells'})
    raw['proportion']=raw.cells/raw.total_cells
    raw.to_csv(DATA/'raw_phenotype_composition_by_donor.csv',index=False)
    raw_regions=raw_regions.merge(donor[['case_id','donor_status']],on='case_id',validate='many_to_one')
    raw_regions.to_csv(DATA/'raw_cell_counts_by_region.csv',index=False)
    mapping=app_mapping(labels)
    totals=raw.groupby('raw_phenotype').cells.sum()
    mapping['total_cells']=mapping.raw_phenotype.map(totals)
    mapping.to_csv(DATA/'category_mapping.csv',index=False)
    assert mapping.loc[mapping.raw_phenotype.str.startswith('Conflict '),'total_cells'].sum()==9213
    displayed=raw.merge(mapping[['raw_phenotype','category']],on='raw_phenotype',validate='many_to_one')
    displayed=displayed.groupby(['case_id','donor_status','category'],sort=False).agg(
        cells=('cells','sum'),total_cells=('total_cells','first')).reset_index()
    assert len(displayed)==len(donor)*len(ORDER)
    displayed['proportion']=displayed.cells/displayed.total_cells
    displayed['percent']=displayed.proportion*100
    assert np.allclose(displayed.groupby('case_id').proportion.sum(),1,atol=1e-12)
    displayed.to_csv(DATA/'donor_composition.csv',index=False)
    disease=displayed.groupby(['donor_status','category'],sort=False).agg(
        n_donors=('case_id','nunique'),equal_donor_mean_proportion=('proportion','mean'),
        pooled_cell_count=('cells','sum'),total_disease_cells=('total_cells','sum')).reset_index()
    disease['equal_donor_mean_percent']=disease.equal_donor_mean_proportion*100
    disease['pooled_cell_proportion_reference_only']=disease.pooled_cell_count/disease.total_disease_cells
    assert len(disease)==len(GROUPS)*len(ORDER) and np.allclose(disease.groupby('donor_status').equal_donor_mean_proportion.sum(),1,atol=1e-12)
    disease.to_csv(DATA/'disease_composition.csv',index=False)
    raw_disease=raw.groupby(['donor_status','raw_phenotype'],sort=False).agg(
        n_donors=('case_id','nunique'),equal_donor_mean_proportion=('proportion','mean'),
        pooled_cell_count=('cells','sum'),total_disease_cells=('total_cells','sum')).reset_index()
    raw_disease.to_csv(DATA/'raw_phenotype_composition_by_disease.csv',index=False)
    summary=donor.groupby('donor_status',sort=False).agg(
        donors=('case_id','nunique'),cells=('cells','sum'),tissue_area_mm2=('tissue_area_mm2','sum'),
        islets=('islets','sum'),clusters=('clusters','sum'),singles=('singles','sum')).reset_index()
    total={'donor_status':'Total',**{c:summary[c].sum() for c in summary if c!='donor_status'}}
    summary=pd.concat([summary,pd.DataFrame([total])],ignore_index=True)
    assert int(total['islets'])==1468 and int(total['clusters'])==3385 and int(total['singles'])==5227
    assert abs(total['tissue_area_mm2']-288.826050256923)<1e-8
    summary.to_csv(DATA/'cohort_summary.csv',index=False)
    palette=mapping.drop_duplicates('category').set_index('category').color.to_dict()
    render(summary,donor,displayed,disease,palette)
    source_files=[APP/'uniform_release.json',APP/'census.csv',APP/'endocrine_objects_by_donor.csv',APP/'donor_metadata.csv',
                  ROOT/'app/shiny_app/R/00_globals.R',ROOT/'app/shiny_app/R/drilldown_helpers.R',
                  ROOT/'app/shiny_app/R/donor_composition.R',
                  ROOT/'docs/evidence/category_counts_by_disease_status_20261103.json']
    validation={'status':'passed','accepted_cells':3199606,'donors':20,'raw_labels':44,'figure_categories':len(ORDER),
                'donor_category_rows':len(displayed),'raw_donor_phenotype_rows':880,'disease_category_rows':len(disease),
                'conflict_cells_retained':9213,'tissue_area_mm2':float(total['tissue_area_mm2']),
                'islets':1468,'endocrine_clusters':3385,'endocrine_singles':5227,
                'donor_proportion_sum_max_error':float(abs(displayed.groupby('case_id').proportion.sum()-1).max()),
                'disease_proportion_sum_max_error':float(abs(disease.groupby('donor_status').equal_donor_mean_proportion.sum()-1).max()),
                'cell_table_hashes_match_current_analysis':20,'new_tests':0,'prism_exports':0,
                'source_files_sha256':{str(p):sha(p) for p in source_files},
                'cell_tables':hashes.to_dict('records'),
                'mapping':'Broad endocrine/immune unions from the current release; blood-vessel and lymphatic endothelium combined; unresolved and conflicting identities retained as Unclassified. Existing High Contrast parent colors.',
                'denominator':'All accepted unique cells in core, peri and remaining tissue. No category exclusions or selected-category renormalization.',
                'disease_means':'Arithmetic mean of each donor proportion; ND7, Aab+7, T1D6; not pooled cell proportions.'}
    (OUT/'validation.json').write_text(json.dumps(validation,indent=2)+'\n')
    print(summary.to_string(index=False))


def render(summary,donor,composition,disease,palette):
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.titlesize':12,'axes.labelsize':11})
    fig=plt.figure(figsize=(13.5,8.6),facecolor='white')
    fig.suptitle('Twenty-donor pancreatic CODEX dataset',fontsize=17,y=.977)
    axA=fig.add_axes([.055,.725,.90,.17]);axA.axis('off')
    axA.text(-.035,1.13,'A',transform=axA.transAxes,fontweight='bold',fontsize=15)
    axA.text(0,1.13,'Cohort and tissue inventory',transform=axA.transAxes,fontweight='bold',fontsize=12)
    cell_text=[]
    for r in summary.itertuples():
        cell_text.append([r.donor_status,f'{int(r.donors)}',f'{int(r.cells):,}',f'{r.tissue_area_mm2:.2f}',
                          f'{int(r.islets):,}',f'{int(r.clusters):,}',f'{int(r.singles):,}'])
    columns=['Disease group','Donors','Tissue cells','Tissue area (mm²)','Islets','Endocrine clusters','Endocrine singles']
    table=axA.table(cellText=cell_text,colLabels=columns,cellLoc='center',colLoc='center',
                    colWidths=[.13,.08,.18,.17,.12,.16,.16],bbox=[0,0,1,1])
    table.auto_set_font_size(False);table.set_fontsize(10.3)
    for (row,col),cell in table.get_celld().items():
        cell.set_edgecolor('#dbe0e5');cell.set_linewidth(.6)
        if row==0:cell.set_facecolor('#edf1f4');cell.set_text_props(fontweight='bold')
        elif row==4:cell.set_facecolor('#f5f7f8');cell.set_text_props(fontweight='bold')
        if col==0 and 0<row<4:cell.set_text_props(color=STATUS_COLORS[GROUPS[row-1]],fontweight='bold')
    axB=fig.add_axes([.07,.22,.635,.395]);axC=fig.add_axes([.775,.22,.18,.395])
    axB.text(-.08,1.17,'B',transform=axB.transAxes,fontweight='bold',fontsize=15)
    axB.text(0,1.17,'Broad cell-type proportions by donor',transform=axB.transAxes,fontweight='bold',fontsize=12)
    axC.text(-.22,1.17,'C',transform=axC.transAxes,fontweight='bold',fontsize=15)
    axC.text(0,1.17,'By disease group',transform=axC.transAxes,fontweight='bold',fontsize=12)
    ids=donor.case_id.tolist()
    matrix=composition.pivot(index='case_id',columns='category',values='percent').reindex(index=ids,columns=ORDER)
    group_matrix=disease.pivot(index='donor_status',columns='category',values='equal_donor_mean_percent').reindex(index=GROUPS,columns=ORDER)
    bottom=np.zeros(20);group_bottom=np.zeros(3)
    for category in ORDER:
        values=matrix[category].to_numpy();group_values=group_matrix[category].to_numpy()
        axB.bar(np.arange(20),values,bottom=bottom,color=palette[category],width=.82,linewidth=0)
        axC.bar(np.arange(3),group_values,bottom=group_bottom,color=palette[category],width=.68,linewidth=0)
        bottom+=values;group_bottom+=group_values
    for ax in [axB,axC]:
        ax.set_ylim(0,108);ax.set_yticks([0,25,50,75,100]);ax.spines[['top','right']].set_visible(False)
        ax.tick_params(axis='both',length=3)
    axB.set(xlim=(-.7,19.7),ylabel='All tissue cells (%)',xticks=range(20),xticklabels=ids,xlabel='Donor ID')
    axB.tick_params(axis='x',labelrotation=90,labelsize=9)
    for low,high,g in [(0,6,'ND'),(7,13,'Aab+'),(14,19,'T1D')]:
        axB.plot([low-.4,high+.4],[104,104],color=STATUS_COLORS[g],lw=4,solid_capstyle='butt',clip_on=False)
        axB.text((low+high)/2,109,g,ha='center',va='bottom',color=STATUS_COLORS[g],fontweight='bold',fontsize=10)
    for x in [6.5,13.5]:axB.axvline(x,color='white',lw=2.1)
    axC.set(xlim=(-.6,2.6),xticks=range(3),xticklabels=['ND\n7 donors','Aab+\n7 donors','T1D\n6 donors'])
    axC.tick_params(axis='x',labelsize=9)
    axC.set_ylabel('Mean donor proportion (%)',labelpad=4)
    axL=fig.add_axes([.07,.065,.90,.06]);axL.axis('off')
    # A single short key lists only broad cell types.
    for j,category in enumerate(ORDER):
        x=j/len(ORDER)
        axL.add_patch(Rectangle((x,.40),.018,.22,transform=axL.transAxes,facecolor=palette[category],edgecolor='none'))
        axL.text(x+.025,.51,DISPLAY[category],transform=axL.transAxes,va='center',fontsize=10)
    fig.text(.07,.025,'Disease-group bars are equal-donor means. All source categories remain in the denominator.',fontsize=10,color='#444444')
    fig.savefig(FIG/'dataset_overview.png',dpi=200,bbox_inches='tight',facecolor='white')
    plt.close(fig)
    legend=('Dataset overview for the current 20-donor component app data. (A) The cohort contains '
            '3,199,606 accepted unique cells across 288.83 mm² of tissue. Whole-cohort geometry contains '
            '1,468 islets, 3,385 endocrine clusters and 5,227 endocrine singles. These are full dataset '
            'inventory counts, before hypothesis-specific eligibility. Tissue areas agree with the '
            'accepted outline/source audit. (B) Every stacked bar contains all accepted cells for one '
            'donor, including core, peri and remaining tissue cells, counted once from cell_types tables. '
            'Donors are ordered by disease group and numeric case ID. (C) Each disease bar is the '
            'arithmetic mean of its donor proportions, with equal weights for 7 ND, 7 Aab+ and 6 T1D '
            'donors; it is not a pooled-cell proportion. Panels B and C use the same category order '
            'and colors, with seven broad display categories. Endocrine combines the four accepted '
            'endocrine labels. Immune combines the accepted immune labels, including unsubtyped '
            'CD45+ cells, T and B cells, and Gal3-positive and Gal3-negative macrophages. Endothelial combines blood-vessel '
            'and lymphatic endothelial cells. Exocrine, Stromal and Neural retain their source '
            'identities. Unclassified combines remaining unresolved or ambiguous identities, including '
            'Hematopoietic CD45−, Tissue, Unclassified, suspected doublets and all 9,213 conflicting '
            'assignments. These are display groupings of the original labels; no cells are retyped '
            'or excluded. Existing app High Contrast parent colors are used. All bars sum to 100% '
            'of accepted cells. Exact 44-label source counts, broad-group mapping, donor metadata '
            'and source hashes accompany the figure. No statistical tests were performed.')
    (FIG/'dataset_overview_legend.txt').write_text(legend+'\n')


if __name__=='__main__':main()
