#!/usr/bin/env python3
"""Package validated figures and existing results; no measurements or tests are calculated."""
from pathlib import Path
import base64
import csv
import hashlib
import html
import io
import json
import os
import subprocess
import sys

from PIL import Image as PILImage
from pypdf import PdfReader, PdfWriter, Transformation
from pypdf._page import PageObject
from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas
from reportlab.platypus import Image, KeepTogether, PageBreak, Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'output/h1_multipanel_20261105'
OV=OUT/'dataset_overview'
TMP=ROOT/'tmp/pdfs/h1_package_20261105'
FINAL=ROOT/'output/pdf/Dataset_and_H1_figures_20261105.pdf'
SCI='/home/smith6jt/miniconda3/envs/scvi-env/bin/python'
TESTS=OUT/'data/h1_reused_tests_for_legend.csv'
RECEIPT=ROOT/'docs/evidence/pubapps_live_20261104_ui_corrections.json'
ENDPOINTS=[('adjusted_beta_density_slope','G. Adjusted beta-density association in beta-containing islets','17 donor slopes: ND 7, Aab+ 7, T1D 3'),
           ('immune_localization_fraction','H. Core immune fraction in beta-absent islets','18 donor means: ND 5, Aab+ 7, T1D 6'),
           ('immune_density_core_mm2','I. Core immune density in beta-absent islets','18 donor means: ND 5, Aab+ 7, T1D 6')]
PROVENANCE=('Data provenance: local source uniform-20donor-20261102-component-app-v2, bound to the '
            'production receipt recorded 4 November 2026 for release pubapps-2026-11-ui-corrections-22bb011. '
            'The 20 local cell-table hashes match the source audit used for these analyses. The live '
            'application was not independently rechecked on 5 November 2026. This package presents '
            'existing measurements and tests without biological interpretation.')
ABBREVIATIONS='ND, nondiabetic; Aab+, autoantibody-positive; T1D, type 1 diabetes.'


def readcsv(path):
    with Path(path).open(newline='') as f:return list(csv.DictReader(f))


def sha(path):
    with Path(path).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def clean(text):
    return str(text).replace('\u2011','-').replace('\u2013','-').replace('\u2014','-').replace('\u2212','-')


def p(text,style='body'):
    return Paragraph(html.escape(clean(text)).replace('\n','<br/>'),STYLES[style])


def init_styles():
    fontdir=Path('/usr/share/fonts/truetype/dejavu')
    for name,file in [('DVS','DejaVuSans.ttf'),('DVS-Bold','DejaVuSans-Bold.ttf')]:
        pdfmetrics.registerFont(TTFont(name,str(fontdir/file)))
    pdfmetrics.registerFontFamily('DVS',normal='DVS',bold='DVS-Bold')
    return {
        'body':ParagraphStyle('body',fontName='DVS',fontSize=10.2,leading=14.7,spaceAfter=7,textColor=colors.HexColor('#20262d')),
        'compact':ParagraphStyle('compact',fontName='DVS',fontSize=9.3,leading=12.5,spaceAfter=6,textColor=colors.HexColor('#20262d')),
        'small':ParagraphStyle('small',fontName='DVS',fontSize=8.2,leading=11.2,spaceAfter=5,textColor=colors.HexColor('#49515c')),
        'title':ParagraphStyle('title',fontName='DVS-Bold',fontSize=15,leading=19,spaceAfter=13),
        'heading':ParagraphStyle('heading',fontName='DVS-Bold',fontSize=10.5,leading=14.5,spaceAfter=5,spaceBefore=7),
        'table':ParagraphStyle('table',fontName='DVS',fontSize=9.4,leading=12.2,alignment=TA_LEFT),
        'tablehead':ParagraphStyle('tablehead',fontName='DVS-Bold',fontSize=8.4,leading=10.4),
    }


STYLES=init_styles()


def document(path,story,size=A4,margins=38):
    doc=SimpleDocTemplate(str(path),pagesize=size,leftMargin=margins,rightMargin=margins,
                          topMargin=38,bottomMargin=38,title='Dataset and islet immune-localization figures',author='')
    doc.build(story)


def figure1_vector():
    helper=TMP/'render_overview_vector.py'
    helper.write_text("""import importlib.util
from pathlib import Path
import pandas as pd
from matplotlib.figure import Figure
root=Path(__file__).resolve().parents[3]
spec=importlib.util.spec_from_file_location('overview',root/'scripts/research/dataset_overview_20261105.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
d=m.DATA
original=Figure.savefig
def save_vector(self,*args,**kwargs):
    kwargs.pop('dpi',None)
    original(self,root/'tmp/pdfs/h1_package_20261105/figure1_vector.pdf',**kwargs)
Figure.savefig=save_vector
mapping=pd.read_csv(d/'category_mapping.csv')
palette=mapping.drop_duplicates('category').set_index('category').color.to_dict()
m.render(pd.read_csv(d/'cohort_summary.csv'),pd.read_csv(d/'donor_details.csv',dtype={'case_id':str}),
         pd.read_csv(d/'donor_composition.csv',dtype={'case_id':str}),pd.read_csv(d/'disease_composition.csv'),palette)
""")
    env=dict(os.environ,MPLCONFIGDIR='/tmp/islet_nov_mpl',OPENBLAS_NUM_THREADS='1')
    subprocess.run([SCI,str(helper)],check=True,env=env,capture_output=True,text=True)
    return TMP/'figure1_vector.pdf'


def donor_inventory(rows):
    headers=['Donor','Group','Age (y)','Sex','T1D duration\n(y)','Tissue\n(mm²)','Cells','Islets','Clusters','Singles']
    data=[[p(x,'tablehead') for x in headers]]
    for r in rows:
        vals=[r['case_id'],r['donor_status'],f"{float(r['age_years_npod']):g}",r['sex'][0],
              f"{float(r['t1d_duration_years']):g}" if r['t1d_duration_years'] else '-',
              f"{float(r['tissue_area_mm2']):.2f}",f"{int(r['cells']):,}",r['islets'],r['clusters'],r['singles']]
        data.append(vals)
    widths=[50,66,58,44,85,72,85,60,70,70]
    t=Table(data,colWidths=widths,repeatRows=1)
    cmds=[('FONTNAME',(0,0),(-1,-1),'DVS'),('FONTSIZE',(0,1),(-1,-1),9.2),
          ('VALIGN',(0,0),(-1,-1),'MIDDLE'),('ALIGN',(2,1),(-1,-1),'RIGHT'),
          ('ALIGN',(3,1),(3,-1),'CENTER'),('BACKGROUND',(0,0),(-1,0),colors.HexColor('#eaf0f3')),
          ('TOPPADDING',(0,0),(-1,0),5),('BOTTOMPADDING',(0,0),(-1,0),5),
          ('TOPPADDING',(0,1),(-1,-1),3),('BOTTOMPADDING',(0,1),(-1,-1),3),
          ('LINEBELOW',(0,0),(-1,0),.5,colors.HexColor('#bcc8d0'))]
    for row in range(1,len(data)):
        if row%2==0:cmds.append(('BACKGROUND',(0,row),(-1,row),colors.HexColor('#f7f9fa')))
    for row in [8,15]:cmds.append(('LINEABOVE',(0,row),(-1,row),.6,colors.HexColor('#bcc8d0')))
    t.setStyle(TableStyle(cmds));return t


def format_numeric(value,kind='p'):
    if value=='':return '-'
    x=float(value)
    return f'{x:.8g}' if kind=='p' else f'{x:.4f}'.rstrip('0').rstrip('.')


def statistical_rows(rows,endpoint):
    result=[]
    for r in rows:
        if r['endpoint']!=endpoint:continue
        test=r['test'];statname={'Welch one-way ANOVA':'F','Kruskal-Wallis':'H','Welch t-test':'t','Wilcoxon rank-sum':'W'}[test]
        df=(format_numeric(r['df_num'],'df')+', '+format_numeric(r['df_den'],'df')) if r['df_num'] else format_numeric(r['df'],'df')
        result.append([test,r['comparison'],statname+' = '+format_numeric(r['statistic'],'stat'),df,
                       format_numeric(r['p_value']),format_numeric(r['p_BH'])])
    assert len(result)==8
    return result


def statistics_table(rows,endpoint):
    values=[['Test','Comparison','Statistic','Degrees of freedom','p','BH-adjusted p'],*statistical_rows(rows,endpoint)]
    data=[[p(x,'tablehead' if i==0 else 'table') for x in row] for i,row in enumerate(values)]
    t=Table(data,colWidths=[185,165,125,140,125,125],repeatRows=1)
    t.setStyle(TableStyle([('VALIGN',(0,0),(-1,-1),'MIDDLE'),
        ('BACKGROUND',(0,0),(-1,0),colors.HexColor('#eaf0f3')),('LINEBELOW',(0,0),(-1,0),.5,colors.HexColor('#b7c4ce')),
        ('ROWBACKGROUNDS',(0,1),(-1,-1),[colors.white,colors.HexColor('#f7f9fa')]),
        ('TOPPADDING',(0,0),(-1,-1),4),('BOTTOMPADDING',(0,0),(-1,-1),4)]))
    return t


def build_components(rows,donors,legend2):
    legend1=(OV/'figures/dataset_overview_legend.txt').read_text().strip()
    story=[p('Figure 1. Complete dataset overview','title'),p(legend1,'compact'),
           p('Donor inventory','heading'),donor_inventory(donors),Spacer(1,6),
           p(ABBREVIATIONS+' F, female; M, male; y, years. A dash denotes not applicable. Durations are the values supplied in the donor metadata; recorded zeros are retained. Inventory counts precede hypothesis-specific eligibility.','small'),
           KeepTogether([p(PROVENANCE,'small')])]
    document(TMP/'figure1_details.pdf',story,size=(11*72,11.5*72),margins=36)
    story=[]
    for i,(heading,body) in enumerate(legend2):
        if i==4:story.append(PageBreak())
        story.extend([p(heading,'title' if i==0 else 'heading'),p(body)])
    document(TMP/'figure2_legend.pdf',story)
    story=[p('Existing statistical results','title'),
           p('All 24 results below are copied from the preceding approved analyses. The donor is the unit of the disease comparison. Figure 2 significance symbols use the Welch results.','compact')]
    for endpoint,title,coverage in ENDPOINTS:
        story.append(KeepTogether([p(title,'heading'),p(coverage,'small'),statistics_table(rows,endpoint),Spacer(1,7)]))
    story.append(p('BH = Benjamini-Hochberg adjustment across the three pairwise disease comparisons, separately within each endpoint and test family. Omnibus p values are unadjusted. A dash means no corresponding value. p values are displayed to eight significant digits; statistics and degrees of freedom to four decimal places. Full supplied precision is preserved in the accompanying CSV.','small'))
    document(TMP/'statistics.pdf',story,size=(13.5*72,12.4*72),margins=40)
    cov=OUT/'figures/h1_model_covariates.png'
    w,h=PILImage.open(cov).size
    story=[p('Companion figure. Adjustment variables','title'),Image(str(cov),width=900,height=900*h/w),
           Spacer(1,15),p((OUT/'figures/h1_model_covariates_legend.txt').read_text().strip()),
           Spacer(1,10),p('The source donor values and plotting coordinates are included with the review files.','small')]
    document(TMP/'covariates.pdf',story,size=(13.5*72,8.6*72),margins=36)


def padded_vector(path,label):
    source=PdfReader(path).pages[0];w=float(source.mediabox.width);h=float(source.mediabox.height)
    page=PageObject.create_blank_page(width=w,height=h+50)
    page.merge_transformed_page(source,Transformation().translate(tx=0,ty=24))
    buf=io.BytesIO();c=canvas.Canvas(buf,pagesize=(w,h+50));c.setFont('DVS-Bold',10)
    c.setFillColor(colors.HexColor('#37414c'));c.drawString(22,h+34,label);c.save()
    page.merge_page(PdfReader(buf).pages[0]);return page


def assemble(f1):
    writer=PdfWriter();bookmarks=[]
    def add(path,label):
        bookmarks.append((label,len(writer.pages)))
        for page in PdfReader(path).pages:writer.add_page(page)
    bookmarks.append(('Figure 1 - Complete dataset',0));writer.add_page(padded_vector(f1,'Figure 1'))
    add(TMP/'figure1_details.pdf','Figure 1 legend and donor inventory')
    bookmarks.append(('Figure 2 - Islet immune localization',len(writer.pages)))
    writer.add_page(padded_vector(OUT/'.review/Figure_2_vector.pdf','Figure 2'))
    add(TMP/'figure2_legend.pdf','Figure 2 legend')
    add(TMP/'statistics.pdf','Existing statistical results')
    add(TMP/'covariates.pdf','Companion adjustment variables')
    n=len(writer.pages)
    for i,page in enumerate(writer.pages):
        w=float(page.mediabox.width);h=float(page.mediabox.height);buf=io.BytesIO()
        c=canvas.Canvas(buf,pagesize=(w,h));c.setFont('DVS',8);c.setFillColor(colors.HexColor('#6b7480'))
        c.drawString(22,12,'Dataset and islet immune localization | 5 November 2026')
        c.drawRightString(w-22,12,f'{i+1} / {n}');c.save();page.merge_page(PdfReader(buf).pages[0])
    for title,page in bookmarks:writer.add_outline_item(title,page)
    writer.add_metadata({'/Title':'Dataset overview and islet immune-localization figures','/Subject':'Figures, methods and existing statistics; no biological interpretation','/Author':''})
    with FINAL.open('wb') as f:writer.write(f)
    return bookmarks


def html_table(headers,rows):
    return '<table><thead><tr>'+''.join('<th>'+html.escape(clean(x)).replace('\n','<br>')+'</th>' for x in headers)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+html.escape(clean(v))+'</td>' for v in row)+'</tr>' for row in rows)+'</tbody></table>'


def image_tag(path,alt):
    encoded=base64.b64encode(Path(path).read_bytes()).decode()
    return f'<img src="data:image/png;base64,{encoded}" alt="{html.escape(alt)}">'


def link(path,label):
    return f'<a href="{html.escape(os.path.relpath(path,OUT))}">{html.escape(label)}</a>'


def build_html(rows,donors,legend2):
    parts=['''<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Dataset and islet immune-localization figures</title>
<style>body{margin:0;background:#f2f4f6;color:#20262d;font:16px/1.55 system-ui,sans-serif}main{max-width:1300px;margin:auto;padding:24px}header,section{background:white;padding:30px;margin:0 0 24px;border-radius:8px}h1{font-size:28px;line-height:1.2;margin:0 0 12px}h2{font-size:23px}h3{font-size:18px;margin-bottom:4px}p{max-width:1050px}nav{display:flex;gap:20px;flex-wrap:wrap}a{color:#215b83}img{display:block;width:100%;height:auto;border:1px solid #e3e7eb}.legend{max-width:1050px;margin:20px auto}.provenance,.note{color:#515b66;font-size:14px}table{border-collapse:collapse;width:100%;font-size:14px;margin:12px 0 24px}th{background:#eaf0f3;text-align:left}th,td{padding:8px;border-bottom:1px solid #d9e0e5;vertical-align:top}tbody tr:nth-child(even){background:#f7f9fa}.scroll{overflow:auto}.links{columns:2}li{margin-bottom:8px}@media(max-width:700px){main{padding:8px}header,section{padding:16px}.links{columns:1}}@media print{body{background:white}header,section{padding:0;break-inside:avoid}nav{display:none}a{color:inherit}}</style></head><body><main><header><h1>Dataset overview and islet immune localization</h1><p>Figures, measurement definitions and existing statistical results. Prepared 5 November 2026.</p><nav><a href="#figure1">Dataset overview</a><a href="#figure2">Islet figure</a><a href="#statistics">Statistics</a><a href="#covariates">Adjustment variables</a><a href="#data">Source tables</a></nav>''',
           '<p>'+link(FINAL,'Download the complete figure PDF')+'</p><p class="provenance">'+html.escape(PROVENANCE)+'</p></header>',
           '<section id="figure1"><h2>Figure 1. Complete dataset overview</h2>',image_tag(OV/'figures/dataset_overview.png','Twenty-donor dataset inventory and all-tissue cell-type proportions'),
           '<div class="legend"><p>'+html.escape((OV/'figures/dataset_overview_legend.txt').read_text().strip())+'</p></div><h3>Donor inventory</h3><div class="scroll">']
    dr=[]
    for r in donors:
        dr.append([r['case_id'],r['donor_status'],f"{float(r['age_years_npod']):g}",r['sex'],
                   f"{float(r['t1d_duration_years']):g}" if r['t1d_duration_years'] else '-',
                   f"{float(r['tissue_area_mm2']):.2f}",f"{int(r['cells']):,}",r['islets'],r['clusters'],r['singles']])
    parts.extend([html_table(['Donor','Disease','Age (years)','Sex','T1D duration (years)','Tissue (mm²)','Cells','Islets','Clusters','Singles'],dr),
                  '</div><p class="note">'+ABBREVIATIONS+' Durations are supplied metadata values; recorded zeros are retained. A dash denotes not applicable. Inventory precedes hypothesis-specific eligibility.</p></section>',
                  '<section id="figure2"><h2>Figure 2. Immune localization in islets with and without beta cells</h2>',
                  image_tag(OUT/'figures/Figure_2_immune_localization.png','Image examples, cohort, regional densities and existing disease comparisons'),'<div class="legend">'])
    for heading,body in legend2:parts.extend(['<h3>'+html.escape(heading)+'</h3><p>'+html.escape(body)+'</p>'])
    parts.append('</div></section><section id="statistics"><h2>Existing statistical results</h2><p>All 24 tests are reused. Disease comparisons use donor-level values; Figure 2 symbols use the Welch results.</p>')
    for endpoint,title,coverage in ENDPOINTS:
        parts.extend(['<h3>'+html.escape(title)+'</h3><p class="note">'+coverage+'</p><div class="scroll">',
                      html_table(['Test','Comparison','Statistic','Degrees of freedom','p','BH-adjusted p'],statistical_rows(rows,endpoint)),'</div>'])
    parts.append('<p class="note">BH adjustment is applied across the three pairwise comparisons separately for each endpoint and test family. Omnibus p values are unadjusted. Displayed p values have eight significant digits; the CSV preserves full supplied precision. A dash denotes no corresponding value.</p></section>')
    parts.extend(['<section id="covariates"><h2>Companion figure. Adjustment variables</h2>',image_tag(OUT/'figures/h1_model_covariates.png','Donor means of core area, peri to core area ratio and nearby immune-cell count'),
                  '<div class="legend"><p>'+html.escape((OUT/'figures/h1_model_covariates_legend.txt').read_text().strip())+'</p></div></section>',
                  '<section id="data"><h2>Source tables and provenance</h2><p>These are the internal data and audit tables for the figures. No new Prism export or statistical analysis was performed.</p><ul class="links">'])
    files=[(OV/'data/donor_details.csv','Donor inventory'),(OV/'data/cohort_summary.csv','Cohort totals'),
           (OV/'data/donor_composition.csv','Donor cell-type proportions'),(OV/'data/disease_composition.csv','Equal-donor disease proportions'),
           (OV/'data/raw_phenotype_composition_by_donor.csv','All 44 raw phenotypes by donor'),(OV/'data/raw_phenotype_composition_by_disease.csv','All raw phenotypes by disease'),
           (OV/'data/category_mapping.csv','Source-to-display category mapping'),(OUT/'data/h1_islet_objects.csv','All 1,219 eligible islet measurements'),
           (OUT/'data/h1_subset_counts_by_donor.csv','Beta-status subset counts and missing combinations'),(OUT/'data/h1_beta_presence_by_donor.csv','Donor beta-containing-islet fractions'),
           (OUT/'data/h1_region_density_by_donor.csv','Donor regional immune densities'),(OUT/'data/h1_region_count_area_audit.csv','Regional counts and areas'),
           (OUT/'data/h1_measurements_by_donor.csv','Donor endpoint measurements'),(OUT/'data/h1_covariates_by_donor.csv','Donor covariate measurements'),
           (OUT/'data/main_figure_coordinates.csv','Main figure plotted values'),(TESTS,'All 24 supplied statistical results'),
           (OUT/'data/statistics_bindings.json','Original test file bindings and hashes'),(OUT/'examples/figure_legend.txt','Image-example methods'),
           (OUT/'examples/provenance.json','Image and geometry provenance'),(OV/'validation.json','Dataset validation'),
           (OUT/'data/validation.json','Islet data validation'),(RECEIPT,'4 November production receipt')]
    for path,label in files:
        assert path.exists();parts.append('<li>'+link(path,label)+'</li>')
    parts.append('</ul></section></main></body></html>')
    (OUT/'index.html').write_text(''.join(parts))


def main():
    TMP.mkdir(parents=True,exist_ok=True);FINAL.parent.mkdir(parents=True,exist_ok=True)
    rows=readcsv(TESTS);assert len(rows)==24
    for r in rows:assert sha(r['source_path'])==r['source_sha256']
    donors=readcsv(OV/'data/donor_details.csv');assert len(donors)==20
    legend2=json.loads((OUT/'Figure_2_legend.json').read_text())
    f1=figure1_vector();build_components(rows,donors,legend2);bookmarks=assemble(f1)
    build_html(rows,donors,legend2)
    reader=PdfReader(FINAL);text='\n'.join(x.extract_text() or '' for x in reader.pages)
    assert '3,199,606' in text and '0.037226026' in text and '0.005698825' in text
    assert text.count('Kruskal-Wallis')==3
    validation={'status':'passed','pdf_pages':len(reader.pages),'statistics_rows':24,'statistics_source_hashes_verified':len(set(r['source_path'] for r in rows)),
        'donor_inventory_rows':20,'figure1_vector':True,'figure2_vector':True,'html_images_embedded':3,
        'new_tests':0,'prism_exports':0,'bookmarks':[{'label':a,'page_1based':b+1} for a,b in bookmarks],
        'pdf_sha256':sha(FINAL),'html_sha256':sha(OUT/'index.html'),
        'source_figure2_vector_sha256':sha(OUT/'.review/Figure_2_vector.pdf'),
        'page_sizes_points':[[float(p.mediabox.width),float(p.mediabox.height)] for p in reader.pages]}
    (OUT/'package_validation.json').write_text(json.dumps(validation,indent=2)+'\n')
    print(json.dumps(validation,indent=2))


if __name__=='__main__':main()
