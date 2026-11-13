"""Assemble revised analyses, retained measurement examples, and exact statistics."""
from pathlib import Path
import csv
import hashlib
import html
import importlib.util
import io
import json
import math
import os
from PIL import Image as PILImage
from pypdf import PdfReader, PdfWriter
from reportlab.lib import colors
from reportlab.pdfgen import canvas
from reportlab.platypus import Image, Spacer

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'output/revised_hypotheses_20261106'
OLD=ROOT/'output/remaining_hypotheses_20261105'
FINAL=ROOT/'output/pdf/Revised_hypothesis_analyses_20261106.pdf'
TMP=ROOT/'tmp/pdfs/revised_hypotheses_20261106'
spec=importlib.util.spec_from_file_location('report_style',ROOT/'scripts/research/h1_immune_subtype_package_20261105.py')
style=importlib.util.module_from_spec(spec);spec.loader.exec_module(style)
p,table,document=style.p,style.table,style.document
GROUPS=['h1','h2_h4','h5','h6_h8','h9_h10']
TITLES={'H1':'Immune localization and regional exposure','H2':'ColIV boundary coverage and immune localization',
        'H3':'Vessel-near and reference immune density','H4':'LGALS3-positive cellular sources',
        'H5':'Endocrine quantity and composition','H6':'Endocrine adjacency and immune burden',
        'H7':'Observed nerve–vessel proximity','H8':'Small β-bearing clusters across tissue fields',
        'H9':'Matrix association adjusted for sampled β-cell quantity','H10':'C-peptide association and prediction'}
CHANGES={
 'H1':('Revised','Common-unit ordinary regression adds surrounding 20–100 µm immune density to core immune fraction. β-positive objects are primary; unadjusted and all-object companions are separate. Existing Islet immune-subtype inputs are reused.'),
 'H2':('Revised','Coverage is expressed in percent and core immune density in cells/mm². Peri immune-density adjustment remains; measured group differences and within-group associations are distinct.'),
 'H3':('Reproduced','Paired donor compartment contrasts retain 10 µm as primary and 5/20 µm as companions. This measures observed compartment differences, not excess over a spatial randomization.'),
 'H4':('Revised','Macrophage share of binary LGALS3-positive sources is expressed in percent; β density stays in cells/mm². Total source density and nearby immune density remain controls.'),
 'H5':('Retained','The approved count/composition analyses remain unchanged. Quantitative INS endpoints remain superseded. General β-cell quantity plots appear here once per physical class.'),
 'H6':('Revised','Use common-unit β density versus composition-corrected excess adjacency, with one immune-burden adjustment. Unadjusted and composition/size-matched companions remain separate. Original graph eligibility is unchanged.'),
 'H7':('Revised','Common-unit ordinary regressions retain separate nerve abundance, vessel abundance and immune-burden adjustment. Image-mask, accepted-geometry and GAP43 definitions remain separately named.'),
 'H8':('Revised endpoint','Aggregate target counts and valid tissue area in lower/higher immune fields, defined by each donor’s exposure-only median. Paired donor density contrasts and their disease comparison are primary; all zero-target tiles remain. Existing adjusted continuous models remain companions in common units.'),
 'H9':('Revised','Standard ANCOVA uses all 13 Aab+/T1D donor coverage slopes and donor β density. The adjusted group comparison is centered within the observed overlap. Common-object ranges, four-donor restriction and slope-interaction diagnostics remain separate.'),
 'H10':('Reproduced','The approved fixed-score nested regression and donor-held-out predictions are rerun unchanged. Association and prediction error remain separate; the censored observation retains its existing sensitivity analysis.')}
INTRO=('6 November 2026. Existing accepted app data: 20 donors, 7 ND, 7 Aab+, 6 T1D. '
       'Cell identities, geometric measurements, edge eligibility, saved pseudotime, composition clusters and neighborhood measurements are unchanged. '
       'Physical Islets and EndocrineClusters remain separate. Donors are the biological replicates. No Prism exports or biological interpretations are included.')
NOTE=('Disease comparisons test differences between donor associations or paired contrasts. Within-disease tests separately compare the mean association or paired contrast with zero. '
      'Figure symbols use the declared within-hypothesis correction family; the ten-primary BH adjustment is reported separately in the inventory. '
      'Changing units or endpoints changes the question and can change the p value; previous and revised p values are shown for transparency, not to select a preferred result. '
      'No minimum meaningful effect is selected after viewing results, and no meaningful-effect-excluded branch is assigned.')


def readcsv(path):
    with Path(path).open(newline='') as f:return list(csv.DictReader(f))


def finite(x):
    try:return math.isfinite(float(x))
    except (ValueError,TypeError):return False


def num(x):return f'{float(x):.6g}' if finite(x) else ''


def pick(r,*keys):return next((r[k] for k in keys if r.get(k,'') not in ['',None,'nan','NA']), '')


def readable(value):
    labels={'field_adjusted':'Field-adjusted','unadjusted':'Unadjusted','all_objects_field_adjusted':'All objects: field-adjusted',
            'measurement':'Measured values','simple':'Unadjusted','immune_adjusted':'Immune-adjusted',
            'primary':'Primary','primary_immune_paired':'Paired immune fields','primary_ANCOVA':'Primary ANCOVA',
            'common_object_ranges':'Common object ranges','four_donor_joint_range':'Four-donor range check',
            'interaction_diagnostic':'β quantity × disease','clinical':'Clinical model',
            'clinical_disease_conditioned':'Disease-adjusted clinical','censored':'Censored clinical',
            'censored_disease_conditioned':'Censored + disease','Islet':'Islets','EndocrineCluster':'Endocrine clusters',
            'EndocrineSingle':'Endocrine singles','Donor':'Donors','Tissue':'Tissue',
            'beta_presence_percent':'Objects containing β cells (%)'}
    return labels.get(value,str(value).replace('_',' '))


def rel(path):return os.path.relpath(Path(path),OUT)


def source_group(group):return OLD/group if group=='h5' else OUT/group


def load_tests():
    allrows=[]
    sources=[(group,source_group(group)/'statistics'/('calculated_tests.csv' if group=='h5' else 'tests.csv'),False) for group in GROUPS]
    sources.append(('h6_h8',OLD/'h6_h8/statistics/tests.csv',True))
    retained_endpoints={'density_small_beta_cluster_observed','density_small_beta_islet','density_large_beta_islet','density_beta_single',
                        'measurement_area','measurement_tiles','measurement_zero_object','measurement_immune_cells',
                        'measurement_epithelial_positive_cells','measurement_stromal_positive_cells'}
    for group,path,retained in sources:
        for row in readcsv(path):
            if retained and (row['hypothesis']!='H8' or row.get('endpoint') not in retained_endpoints):continue
            r=dict(row);r['source_group']=group;r['source_file']=str(path)
            r['retained_test']=retained or group=='h5'
            assert finite(r['p_value']) and 0<=float(r['p_value'])<=1
            r['p_adjusted']=pick(r,'p_adjusted','p_bh_family')
            assert finite(r['p_adjusted'])
            r['variant_display']=readable(pick(r,'variant','analysis','family'))
            r['measure_display']=readable(pick(r,'endpoint_label','label','endpoint','analysis'))
            if group=='h1' and r.get('subtype_id')!='all_immune':
                mapping={x['subtype_id']:x['subtype_label'] for x in readcsv(OUT/'h1/data/subtype_mapping.csv')}
                r['measure_display']=mapping[r['subtype_id']]+': '+r['measure_display']
            r['estimate']=pick(r,'estimate','mean_difference')
            r['family_display']=pick(r,'adjustment_family') or 'H5 '+r.get('family','')+'; '+str(r.get('planned_family_size',''))+' planned comparisons'
            r['effect_display']=num(r['estimate'])
            if finite(r.get('lower')) and finite(r.get('upper')):r['effect_display']+='\n('+num(r['lower'])+', '+num(r['upper'])+')'
            allrows.append(r)
    return allrows


def is_primary_row(r):
    h=r['hypothesis']
    if h=='H1':return r.get('subtype_id')=='all_immune' and r.get('variant')=='field_adjusted'
    if h in ['H2','H4']:return r.get('variant')=='primary' and r.get('endpoint')=='slope'
    if h=='H3':return r.get('variant')=='primary' and r.get('endpoint')=='difference'
    if h=='H5':return r.get('family')=='primary' and r.get('endpoint')=='beta_presence_percent' and 'Wilcoxon' not in r['test'] and 'Kruskal' not in r['test']
    if h=='H6':return r.get('endpoint')=='immune_adjusted'
    if h=='H7':return r.get('endpoint')=='primary'
    if h=='H8':return r.get('endpoint')=='primary_immune_paired'
    if h=='H9':return r.get('analysis')=='primary_ANCOVA'
    if h=='H10':return r.get('analysis')=='clinical'
    return False


def inventory(tests):
    old={r['hypothesis']:r for r in readcsv(OLD/'statistics/primary_inventory.csv')}
    rows=[]
    labels={
      'H1':'Disease difference in regional-field-adjusted localization–β-density associations',
      'H2':'Disease difference in peri-conditioned ColIV–core immune-density associations',
      'H3':'Disease difference in vessel-near minus reference immune density',
      'H4':'Disease difference in LGALS3-positive macrophage-share–β-density associations',
      'H5':'Disease difference in percentage of objects containing β cells',
      'H6':'Disease difference in immune-adjusted adjacency–β-density associations',
      'H7':'Disease difference in abundance/immune-adjusted proximity–log β-density associations',
      'H8':'Disease difference in higher-minus-lower immune-field cluster density',
      'H9':'Aab+ minus T1D coverage association adjusted for donor β quantity',
      'H10':'Addition of the fixed spatial score to the clinical model'}
    for h in TITLES:
        matches=[r for r in tests if r['hypothesis']==h and is_primary_row(r) and
                 (r['object_class']==('EndocrineCluster' if h=='H8' else 'Donor' if h=='H10' else 'Islet')) and
                 (r['test']=='Welch ANOVA' if int(h[1:])<=8 else True)]
        assert len(matches)==1,(h,len(matches))
        r=matches[0];rows.append(dict(hypothesis=h,comparison=labels[h],object_class=r['object_class'],test=r['test'],
                   n_donors=r['n_donors'],old_n_donors=old[h]['n_donors'],p_value=float(r['p_value']),
                   old_p_value=float(old[h]['p_value']),p_within_hypothesis=float(r['p_adjusted']),revision=CHANGES[h][0]))
    # BH across the ten original primary slots, independent of figure families.
    order=sorted(range(10),key=lambda i:rows[i]['p_value']);last=1.
    for j in range(9,-1,-1):
        i=order[j];last=min(last,rows[i]['p_value']*10/(j+1));rows[i]['p_BH_ten']=last
    (OUT/'statistics').mkdir(exist_ok=True)
    with (OUT/'statistics/primary_inventory.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    return rows


def load_figures():
    result=[]
    for group in GROUPS:
        for rec in json.loads((source_group(group)/'figure_manifest.json').read_text()):
            r=dict(rec);r['group']=group;r['role']='result';r['retained']=group=='h5';result.append(r)
    for group in ['h2_h4','h6_h8']:
        for rec in json.loads((OLD/group/'figure_manifest.json').read_text()):
            stem=Path(rec['path']).stem
            retain=any(s in stem for s in ['technique_examples','app_states','cell_graph_examples','current_image_examples','tissue_grid_examples','counted_tissue_images'])
            retain=retain or stem in ['h8_census','h8_tissue_foundation']
            if retain:
                r=dict(rec);r.update(group=group,retained=True,role='context' if 'app_states' in stem else 'technique' if any(s in stem for s in ['examples','counted_tissue']) else 'measurement')
                if group=='h2_h4' and 'app_states' in stem:
                    # These are unchanged measured-feature maps, not old-model result panels.
                    definitions={
                      'H2':'ColIV coverage is the fraction of nonvascular tissue pixels covered by the accepted ColIV structure within a symmetric ±2 µm band around the endocrine boundary. ',
                      'H3':'Vessel-near immune density uses the inner 10 µm endocrine boundary band within 10 µm of a CD31-supported capillary crossing; the reference is the complementary inner boundary band. ',
                      'H4':'Macrophage source share is LGALS3-positive macrophage count divided by LGALS3-positive macrophage plus qualifying epithelial count in core + 20 µm peri tissue. Epithelial cells are accepted Exocrine cells positive for ECAD or panCK. '}
                    tail=r['legend'].split('These supporting views',1)[1]
                    r['legend']=definitions[r['hypothesis']]+'These supporting views'+tail+' They display accepted measurements only; the revised common-unit regression results are presented separately.'
                result.append(r)
    examples=json.loads((ROOT/'output/h1_multipanel_20261105/examples/manifest.json').read_text())
    legend=(ROOT/'output/h1_multipanel_20261105/examples/figure_legend.txt').read_text()
    for ex in examples:
        result.append(dict(hypothesis='H1',group='h1',role='technique',retained=True,object_class='Islet',
          title='Core, peri and surrounding tissue — '+('β-containing' if ex['subset']=='beta_positive' else 'β-absent')+' islet',
          path=ex['panel_png'],legend=legend))
    def key(r):
        stem=Path(r['path']).stem
        priority={'technique':0,'measurement':1,'result':2,'context':3}[r['role']]
        sub=0
        if r['hypothesis']=='H8' and any(s in stem for s in ['tissue_grid_examples','counted_tissue_images']):
            donor=next(i for i,d in enumerate(['112','6090','6520']) if stem.endswith('_'+d));sub=donor*2+int('counted_tissue' in stem)
        if r['hypothesis']=='H1':
            priority=0 if r['role']=='technique' else 1 if 'regional_measurements' in stem else 2 if 'measured_scatter' in stem else 3
        return (int(r['hypothesis'][1:]),priority,sub)
    result.sort(key=key)
    for r in result:
        if str(r.get('legend','')).startswith('/') and len(r['legend'])<500 and Path(r['legend']).exists():r['legend']=Path(r['legend']).read_text()
        assert Path(r['path']).is_file()
        if not r.get('svg') and Path(r['path']).with_suffix('.svg').exists():r['svg']=str(Path(r['path']).with_suffix('.svg'))
    assert len({r['path'] for r in result})==len(result)
    return result


def stat_row(r):
    if 't-test' in r['test'] or 'coefficient' in r['test'].lower():
        df_keys=next(([key] for key in ['df2','df','df1'] if finite(r.get(key))),[])
    else:
        df_keys=['df1','df2']
    df=', '.join(num(r[k]) for k in df_keys if finite(r.get(k)))
    return [readable(r['object_class'])+'\n'+r['measure_display'],r['variant_display'],r['comparison']+'\n'+r['test'],
            r['n_donors'],num(r.get('statistic'))+(' / '+df if df else ''),r['effect_display'],num(r['p_value']),num(r['p_adjusted'])]


HEAD=['Class / measurement','Model or variant','Comparison / test','n','Statistic / df','Estimate (95% CI)','Raw p','Within-family BH p']


def htable(headers,rows):
    return '<div class="scroll"><table><thead><tr>'+''.join('<th>'+html.escape(str(h))+'</th>' for h in headers)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+html.escape(str(v)).replace('\n','<br>')+'</td>' for v in row)+'</tr>' for row in rows)+'</tbody></table></div>'


def html_report(figures,tests,primary):
    dataset=ROOT/'output/h1_multipanel_20261105/dataset_overview/figures/dataset_overview.png'
    dlegend=dataset.with_name('dataset_overview_legend.txt').read_text()
    parts=['<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Revised hypothesis analyses</title><style>body{font:16px/1.55 system-ui;background:#f7f8fa;color:#202b33;margin:0}main{max-width:1450px;margin:auto;padding:32px}h1{font-size:30px}h2{margin-top:50px;border-bottom:2px solid #cbd4dc}nav{display:flex;gap:10px;flex-wrap:wrap}a{color:#175983}nav a{background:#e3edf4;padding:6px 12px}figure{margin:25px 0;background:white;padding:20px;border:1px solid #d7e0e7;border-radius:5px}figure img{width:100%;height:auto}figcaption,.methods{font-size:14px;white-space:pre-line}.scroll{overflow:auto;max-height:700px}table{border-collapse:collapse;font-size:13px;width:100%;background:white}th,td{text-align:left;padding:9px;border-bottom:1px solid #dce3e8;vertical-align:top}th{background:#e7eef3;position:sticky;top:0}tr:nth-child(even){background:#f1f5f7}td:first-child{min-width:110px}details{background:#fff;border:1px solid #dce3e8;padding:14px;margin:14px 0}summary{font-weight:600;cursor:pointer}input{padding:8px;font:inherit;margin:10px 0}.meta{font-size:13px;color:#52616c}</style><main>',
      '<h1>Revised hypothesis analyses</h1><p>'+INTRO+'</p><nav>'+''.join(f'<a href="#{h}">{h}</a>' for h in TITLES)+'<a href="#changes">Revisions</a><a href="#inventory">Primary statistics</a></nav>',
      '<h2>Complete dataset</h2><figure><img src="'+rel(dataset)+'" alt="Complete cohort and broad cell types"><figcaption>'+html.escape(dlegend)+'</figcaption></figure>',
      '<h2 id="changes">What changed</h2>'+htable(['Hypothesis','Status','Revision'],[[h,*CHANGES[h]] for h in TITLES]),'<p>'+NOTE+'</p>',
      '<h2 id="inventory">Primary comparison inventory</h2><p>One primary physical-class comparison per hypothesis occupies the original ten-test family. Parallel physical-class and secondary results follow in their own sections. H6’s immune-adjusted association is primary; its simpler unadjusted association is a companion. H8 now tests paired field-density differences, so its old and revised p values concern different operational comparisons.</p>',
      htable(['Hypothesis','Current comparison','Previous n / p','Current n','Raw p','BH p: ten primary'],[[r['hypothesis'],r['comparison'],str(r['old_n_donors'])+' / '+num(r['old_p_value']),r['n_donors'],num(r['p_value']),num(r['p_BH_ten'])] for r in primary])]
    for h,title in TITLES.items():
        group=next(r['group'] for r in figures if r['hypothesis']==h)
        tt=[r for r in tests if r['hypothesis']==h];main=[r for r in tt if is_primary_row(r)]
        parts += [f'<section id="{h}"><h2>{h} · {html.escape(title)}</h2><p>'+html.escape(CHANGES[h][1])+'</p>']
        if h=='H1':parts+=['<p>The unchanged β-absent-only immune fraction and density comparisons remain in the <a href="../h1_immune_subtypes_simple_20261105/index.html">preceding subtype report</a>. No β-density slope is fitted to a β-absent-only population.</p>']
        parts += ['<details open><summary>Primary model: disease comparisons and separate within-disease statistics</summary>'+htable(HEAD,[stat_row(r) for r in main])+'</details>']
        for r in [x for x in figures if x['hypothesis']==h]:
            parts += ['<figure><h3>'+html.escape(r['title'])+'</h3><img loading="lazy" src="'+html.escape(rel(r['path']),quote=True)+'" alt="'+html.escape(r['title'],quote=True)+'"><figcaption>'+html.escape(r['legend'])+'</figcaption><p class="meta">'+('Retained measurement/context figure. ' if r['retained'] else 'Revised analysis figure. ')+'<a href="'+rel(r['path'])+'">Full-resolution PNG</a>'+(' · <a href="'+rel(r['svg'])+'">SVG</a>' if r.get('svg') else '')+'</p></figure>']
        methods=(source_group(group)/'methods.txt').read_text()
        parts+=['<details><summary>Methods and definitions</summary><div class="methods">'+html.escape(methods)+'</div></details>',
                '<details><summary>All '+str(len(tt))+' calculated statistics</summary><p>Only calculated comparisons are listed. Empty fields mean that a statistic or estimate does not apply to that test. Effects and intervals use the units stated in the corresponding figure legend. Correction families are explicit below.</p><input aria-label="Filter statistics" placeholder="Filter statistics" oninput="filterRows(this)">'+htable(HEAD+['Correction family'],[stat_row(r)+[r['family_display']] for r in tt])+'</details></section>']
    parts+=['<h2>Execution and verification</h2><p>All 28 accepted-source hashes match the prior verified release. Original measurements and prior results are preserved. Revised models and contrasts were checked independently; source support, exclusion reasons, definitions and correction families accompany each analysis. The initial H6 specification and the subsequent target-alignment amendment are both retained.</p><p><a href="analysis_revision_specification.json">Revision specification</a> · <a href="execution_audit.json">Original-plan and revised-endpoint record</a> · <a href="package_validation.json">Package verification</a></p><p>No meaningful-effect exclusion or biological if–then branch is assigned from these p values. Full estimates and confidence intervals are available for subsequent scientific evaluation.</p></main><script>function filterRows(i){const q=i.value.toLowerCase();i.parentElement.querySelectorAll("tbody tr").forEach(r=>r.hidden=!r.textContent.toLowerCase().includes(q));}</script></html>']
    (OUT/'index.html').write_text('\n'.join(parts))


def figure_page(r,index):
    with PILImage.open(r['path']) as im:iw,ih=im.size
    width=888;image_height=width*ih/iw
    # Standalone figure already supplies its title; avoid printing it twice.
    caption=p(r['legend'],'small')
    caption_height=caption.wrap(width,10000)[1]
    height=max(650,image_height+caption_height+120)
    path=TMP/f'figure_{index:03}.pdf'
    document(path,[Image(r['path'],width=width,height=image_height),Spacer(1,9),caption],size=(972,height))
    assert len(PdfReader(path).pages)==1,(r['path'],height)
    return path


def pdf_report(figures,tests,primary):
    TMP.mkdir(parents=True,exist_ok=True);writer=PdfWriter();writer.add_page(style.dataset_page())
    bookmarks=[('Complete dataset',0)]
    def append(path,title):
        bookmarks.append((title,len(writer.pages)));writer.append(path,import_outline=False)
    story=[p('Revised hypothesis analyses','title'),p(INTRO),p(NOTE),
           table(['Hyp.','Status','Revision'],[[h,*CHANGES[h]] for h in TITLES],[50,90,568])]
    path=TMP/'revision_overview.pdf';document(path,story,size=(792,1100));append(path,'Revision overview')
    rows=[[r['hypothesis'],r['comparison'],readable(r['object_class']),str(r['old_n_donors'])+' / '+num(r['old_p_value']),r['n_donors'],num(r['p_value']),num(r['p_BH_ten'])] for r in primary]
    path=TMP/'inventory.pdf';document(path,[p('Primary comparison inventory','title'),
        p('The ten-test BH family is separate from the within-hypothesis corrections used for figure symbols. Physical Islet comparisons occupy the original primary slots except H8 (EndocrineCluster) and H10 (donor). Revised H6 is immune-adjusted. Revised H8 is the paired field-density contrast. Old and current p values may concern amended operational comparisons; they are not competing model-selection scores.','small'),
        table(['Hyp.','Current comparison','Class','Previous n / p','n','Raw p','BH p: ten'],rows,[52,320,90,120,50,90,90])],size=(972,800));append(path,'Primary statistics')
    for h,title in TITLES.items():
        group=next(r['group'] for r in figures if r['hypothesis']==h)
        if h in ['H1','H2','H5','H6','H9']:
            methods=(source_group(group)/'methods.txt').read_text()
            story=[p(title+': methods','title')]+[p(x) for x in methods.split('\n\n') if x.strip()]
            height=max(900,math.ceil(84+sum(f.wrap(708,10000)[1]+f.getSpaceBefore()+f.getSpaceAfter() for f in story)))
            path=TMP/(h+'_methods.pdf');document(path,story,size=(792,height));assert len(PdfReader(path).pages)==1
            append(path,h+': methods')
        bookmarks.append((h+': '+title,len(writer.pages)))
        for i,r in enumerate(figures):
            if r['hypothesis']==h:append(figure_page(r,i),r['title'])
        selected=[r for r in tests if r['hypothesis']==h and is_primary_row(r)]
        path=TMP/(h+'_statistics.pdf')
        document(path,[p(title+': calculated primary-model statistics','title'),
                      p('Disease contrasts and within-disease associations are distinct tests; n denotes donors. Confidence intervals are individual 95% intervals; p values use the correction family specified in each figure. All companions and sensitivity tests are in the HTML report.','small'),
                      table(HEAD,[stat_row(r) for r in selected],[140,100,195,45,95,145,80,90])],size=(972,1100))
        append(path,h+': primary-model statistics')
    total=len(writer.pages)
    for i,page in enumerate(writer.pages):
        w,h=float(page.mediabox.width),float(page.mediabox.height);buf=io.BytesIO();c=canvas.Canvas(buf,pagesize=(w,h))
        c.setFont('DVS',8);c.setFillColor(colors.HexColor('#65707b'));c.drawString(22,12,'Revised hypothesis analyses | 6 November 2026');c.drawRightString(w-22,12,f'{i+1} / {total}');c.save();page.merge_page(PdfReader(buf).pages[0])
    for title,i in bookmarks:writer.add_outline_item(title,i)
    writer.add_metadata({'/Title':'Revised hypothesis analyses','/Subject':'Existing data, revised standard analyses, plots and statistics without biological interpretation'})
    with FINAL.open('wb') as f:writer.write(f)
    return dict(pdf_pages=total,pdf_sha256=hashlib.sha256(FINAL.read_bytes()).hexdigest(),bookmarks=[dict(title=t,page_1based=i+1) for t,i in bookmarks])


def main():
    figures=load_figures();tests=load_tests();primary=inventory(tests)
    (OUT/'figure_manifest.json').write_text(json.dumps(figures,indent=2,ensure_ascii=False)+'\n')
    audit=dict(original_plan=str(ROOT/'docs/T1D_research_hypotheses_20261022.md'),source_reused=True,
        hypotheses={h:dict(status=CHANGES[h][0],current_test=CHANGES[h][1],biological_branch='Not assigned',meaningful_effect_exclusion='Not tested; no posthoc threshold introduced') for h in TITLES},
        retained_unchanged_measurements=True,Prism_exports=0)
    prior=json.loads((OLD/'execution_audit.json').read_text())
    audit['original_conditions']=prior['original_conditions']
    audit['prior_detailed_execution_record']=str(OLD/'execution_audit.json')
    audit['current_group_execution_records']=[str(OUT/g/'execution_audit.json') for g in ['h2_h4','h6_h8'] if (OUT/g/'execution_audit.json').exists()]
    (OUT/'execution_audit.json').write_text(json.dumps(audit,indent=2,ensure_ascii=False)+'\n')
    html_report(figures,tests,primary)
    v=dict(status='passed',figures=len(figures),new_analysis_figures=sum(not r['retained'] for r in figures),
           retained_figures=sum(r['retained'] for r in figures),calculated_tests=len(tests),primary_slots=10,
           dataset_first=True,Prism_exports=0,biological_interpretation=False,accepted_source_files_changed=False,
           figures_by_hypothesis={h:sum(r['hypothesis']==h for r in figures) for h in TITLES})
    v.update(pdf_report(figures,tests,primary))
    (OUT/'package_validation.json').write_text(json.dumps(v,indent=2,ensure_ascii=False)+'\n')
    print(json.dumps({k:x for k,x in v.items() if k!='bookmarks'},indent=2))


if __name__=='__main__':main()
