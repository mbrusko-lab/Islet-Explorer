"""Assemble the residual/influence review without altering previous analyses."""
from pathlib import Path
import csv, hashlib, html, importlib.util, io, json, math, os
from PIL import Image as PILImage
from pypdf import PdfReader,PdfWriter
from reportlab.pdfgen import canvas
from reportlab.lib import colors
from reportlab.platypus import Image,Spacer

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'output/residual_influence_20261106'
OLD=ROOT/'output/revised_hypotheses_20261106'
FINAL=ROOT/'output/pdf/Residual_and_influence_checks_20261106.pdf'
TMP=ROOT/'tmp/pdfs/residual_influence_20261106'
sp=importlib.util.spec_from_file_location('style',ROOT/'scripts/research/h1_immune_subtype_package_20261105.py')
style=importlib.util.module_from_spec(sp);sp.loader.exec_module(style)
p,table,document=style.p,style.table,style.document
GROUPS=['h1_h5','h2_h4','h6_h8','h9_h10']
TITLES={'H1':'Immune localization','H2':'Boundary coverage','H3':'Vessel-associated immune localization',
        'H4':'LGALS3-positive sources','H5':'Endocrine quantity','H6':'Endocrine adjacency',
        'H7':'Nerve-vessel proximity','H8':'Small clusters and tissue fields','H9':'Matrix association adjusted for β quantity','H10':'C-peptide association and prediction'}
INTRO=('6 November 2026. Residual, influence and distribution checks use the accepted 20-donor measurements and the existing model definitions. '
       'No cell types, tissue areas, memberships, source images or app states were rebuilt. All valid donors and observations remain in the full-data results. '
       'Physical islets and endocrine clusters remain separate. No Prism exports were created.')
METHOD=('Ordinary Welch/t results are shown beside uniformly calculated Kruskal-Wallis, Mann-Whitney and exact Wilcoxon signed-rank companions. '
        'Rank tests assess distributions or signed ranks; they do not test the identical arithmetic-mean hypothesis. '
        'HC3 corrects coefficient uncertainty for unequal residual variance where it is estimable; it does not change OLS coefficients, rescue an uninformative design, or correct a wrong mean relationship. '
        'Residual-versus-fitted and Q-Q plots, leverage, Cook distance, and observation/donor omissions assess fit and influence. '
        'Diagnostic thresholds are references, not deletion rules. A Shapiro-Wilk nonrejection does not establish normality. '
        'Constant-response coefficients are explicitly labeled algebraic zeros, with no inferential SE, interval or p value; full-population summaries are preserved and varying-response checks are separate.')
NOTES={
'H1':'The original donor coefficients and full-population tests reproduce. Rank disease comparisons differ from the mean comparisons. Two T1D islet fits have four objects and one residual degree of freedom. In T1D cluster donor 6550, the only nonzero core immune fraction belongs to one object: deleting it removes exposure variation, and HC3 is undefined. No such object or donor is silently excluded.',
'H2':'All current donor coefficients reproduce. Residual diagnostics and HC3 intervals are reported for each fitted model. Existing raw-density and log-density variants remain separate. Ordinary and rank disease comparisons and each donor omission are shown without selecting the smallest p value.',
'H3':'The primary outcome is the observed donor vessel-near minus reference density. Donor distribution, rank comparisons and donor omissions are applicable; an object-level regression residual is not invented for this paired compartment contrast. Existing width and lymphatic companions remain distinct.',
'H4':'The constant-zero β-response donor remains in full-population summaries; zero-width inferential coefficient intervals are not assigned. A separate varying-response sensitivity is recorded. Sparse fits and source definitions remain visible; none is deleted based on Cook distance.',
'H5':'The existing count-based disease comparisons are reproduced with their original per-class correction families. Donor distribution and omission checks are supplied. No additional within-group tests against zero are introduced, and the general β-quantity plots are not duplicated.',
'H6':'The full immune-adjusted regression and its eligible cohort are retained. The two four-islet T1D fits have highly uncertain individual coefficients. One-observation omissions with zero remaining residual df supply a coefficient only, without an inferential interval or p value. Ordinary and rank comparisons are both retained. The earlier post-fit primary-designation amendment remains disclosed in the preceding report.',
'H7':'The original abundance/immune-adjusted model is unchanged. The zero-response donor is explicitly flagged; a varying-response-only sensitivity remains separate. Primary image-based and geometry-based exposures are not pooled. HC3 addresses residual variance, not interchangeability of nerve definitions.',
'H8':'All original lower/higher field assignments, cutoffs, target counts, zero-target tiles and areas are retained. Donor-omission and fixed-assignment tile-omission checks are diagnostic only. Rank companions compare the same paired differences. Epithelial, stromal, grid-size and continuous-regression companions remain named separately.',
'H9':'Ordinary ANCOVA and HC3 estimates use the same 13 donors and covariates. Coefficients do not change; their intervals and p values can. Shared β-density support remains limited. All donor omissions are displayed as sensitivities, with the remaining support recorded.',
'H10':'The fixed score, measured/censored populations and original predictions are unchanged. HC3 added-score t tests (equivalent one-term Wald F tests) are distinguished from ordinary nested-model partial F tests. Reduced-cohort prediction checks re-fit every training-only transformation and model; they do not merely remove one saved prediction error.'}

def read(path):
    with Path(path).open(newline='') as f:return list(csv.DictReader(f))
def finite(v):
    try:return math.isfinite(float(v))
    except (ValueError,TypeError):return False
def fmt(v):return f'{float(v):.5g}' if finite(v) else ''
def norm(s):return str(s).replace('–','-').replace('—','-')
def rel(path):return os.path.relpath(Path(path),OUT)
def cls(s):return {'Islet':'Islets','EndocrineCluster':'Endocrine clusters','Donor':'Donors'}.get(s,s)
def bh(values):
    ordered=sorted(enumerate(values),key=lambda a:a[1]);answer=[None]*len(values);previous=1.
    for rank,(idx,value) in reversed(list(enumerate(ordered,1))):
        previous=min(previous,float(value)*len(values)/rank);answer[idx]=previous
    return answer
def writecsv(path,rows):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    fields=list(dict.fromkeys(k for r in rows for k in r))
    with path.open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)

def collect_tests():
    allrows=[];primary=[]
    sources=[('h1_h5','statistics/h1_tests.csv'),('h1_h5','statistics/h5_primary_tests.csv'),
             ('h2_h4','statistics/donor_comparisons.csv'),('h6_h8','statistics/tests.csv')]
    for group,file in sources:
        for r in read(OUT/group/file):
            r['test']=norm(r['test']);r['source_file']=str(OUT/group/file);r['group']=group
            allrows.append(r);h=r['hypothesis']
            if h=='H1':keep=r['subtype_id']=='all_immune' and r['variant']=='field_adjusted'
            elif h=='H5':keep=True
            elif h in ['H2','H3','H4']:keep=r['variant']=='primary' and r['endpoint'] in ['slope','difference'] and r['population']=='All fitted donors'
            else:keep=r['analysis']=='full_population' and r['endpoint']=={'H6':'immune_adjusted','H7':'primary','H8':'primary_immune_paired'}[h]
            if keep:primary.append(r)
    return allrows,primary

def comparisons(primary):
    rows=[];within=[]
    for h in list(TITLES)[:8]:
        for cl in ['Islet','EndocrineCluster']:
            tt=[r for r in primary if r['hypothesis']==h and r['object_class']==cl]
            a=next((r for r in tt if r['test']=='Welch ANOVA'),None)
            b=next((r for r in tt if r['test']=='Kruskal-Wallis'),None)
            if a and b:rows.append(dict(hypothesis=h,object_class=cl,n_donors=a['n_donors'],comparison=a['comparison'],ordinary_test=a['test'],ordinary_p=a['p_value'],ordinary_q=a['p_adjusted'],check_test=b['test'],check_p=b['p_value'],check_q=b['p_adjusted'],correction_family=b.get('adjustment_family',b.get('family',''))))
            a=next((r for r in tt if r['test'] in ['One-sample t-test','Paired t-test'] and r['comparison']=='T1D versus zero'),None)
            b=next((r for r in tt if r['test']=='Wilcoxon signed-rank' and r['comparison']=='T1D versus zero'),None)
            if a and b:within.append(dict(hypothesis=h,object_class=cl,n_donors=a['n_donors'],estimate=a.get('estimate'),lower=a.get('lower'),upper=a.get('upper'),ordinary_p=a['p_value'],ordinary_q=a['p_adjusted'],rank_p=b['p_value'],rank_q=b['p_adjusted']))
    robust=read(OUT/'h9_h10/statistics/ordinary_and_HC3_comparisons.csv')
    for r in robust:
        if r['analysis'] not in ['primary_ANCOVA','clinical']:continue
        rows.append(dict(hypothesis=r['hypothesis'],object_class=r['object_class'],n_donors=r['n_donors'],comparison=r['comparison'],ordinary_test='ANCOVA t-test' if r['hypothesis']=='H9' else 'Nested partial F',ordinary_p=r['ordinary_p'],ordinary_q=r['ordinary_p_adjusted'],check_test='HC3 coefficient t-test',check_p=r['p_value'],check_q=r['p_adjusted'],estimate=r['estimate'],lower=r['lower'],upper=r['upper'],correction_family=r['adjustment_family']))
    ten=[]
    previous={r['hypothesis']:r for r in read(OLD/'statistics/primary_inventory.csv')}
    for h in TITLES:
        cl='EndocrineCluster' if h=='H8' else 'Donor' if h=='H10' else 'Islet'
        r=next(x for x in rows if x['hypothesis']==h and x['object_class']==cl).copy()
        r['ordinary_ten_BH']=previous[h]['p_BH_ten'];ten.append(r)
    for r,q in zip(ten,bh([float(r['check_p']) for r in ten])):r['check_ten_BH']=q
    writecsv(OUT/'statistics/primary_method_comparison.csv',rows)
    writecsv(OUT/'statistics/ten_primary_method_comparison.csv',ten)
    writecsv(OUT/'statistics/T1D_method_comparison.csv',within)
    return rows,within,ten,robust

def figures():
    result=[]
    for group in GROUPS:
        for r in json.loads((OUT/group/'figure_manifest.json').read_text()):
            r['group']=group;assert Path(r['path']).is_file();result.append(r)
    result.sort(key=lambda r:int(r['hypothesis'][1:]))
    assert len({r['path'] for r in result})==len(result)
    return result

def htable(headers,rows):
    return '<div class="scroll"><table><thead><tr>'+''.join('<th>'+html.escape(str(x))+'</th>' for x in headers)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+html.escape(str(x)).replace('\n','<br>')+'</td>' for x in row)+'</tr>' for row in rows)+'</tbody></table></div>'

COMPARE_HEAD=['Hypothesis / class','Donors','Ordinary p\n(within-family BH)','Check','Check p\n(within-family BH)']
def compare_rows(rows):return [[r['hypothesis']+' / '+cls(r['object_class']),r['n_donors'],fmt(r['ordinary_p'])+'\n('+fmt(r['ordinary_q'])+')',r['check_test'],fmt(r['check_p'])+'\n('+fmt(r['check_q'])+')'] for r in rows]
TEN_HEAD=['Hyp.','Ordinary raw p','Ordinary ten-test BH','Companion method','Companion raw p','Companion ten-test BH']
def ten_rows(rows):return [[r['hypothesis'],fmt(r['ordinary_p']),fmt(r['ordinary_ten_BH']),r['check_test'],fmt(r['check_p']),fmt(r['check_ten_BH'])] for r in rows]
T1D_HEAD=['Hypothesis / class','Donors','Mean (95% CI)','t-test p\n(within-family BH)','Signed-rank p\n(within-family BH)']
def t1d_rows(rows):return [[r['hypothesis']+' / '+cls(r['object_class']),r['n_donors'],fmt(r['estimate'])+'\n('+fmt(r['lower'])+', '+fmt(r['upper'])+')',fmt(r['ordinary_p'])+'\n('+fmt(r['ordinary_q'])+')',fmt(r['rank_p'])+'\n('+fmt(r['rank_q'])+')'] for r in rows]
T1D_NOTE=('H1/H4/H6 coefficients are β cells/mm² per percentage point of the stated exposure; H2 is core immune cells/mm² per percentage point boundary coverage; H3 is the paired immune cells/mm² difference; H7 is ln(1+β density) per percentage point proximity; H8 is clusters/mm² higher-minus-lower immune fields. '
          'Intervals remain mean-based 95% t intervals, not rank-test confidence intervals. With five nonzero donor values, the smallest possible two-sided exact signed-rank p is 0.0625. All-six-donor and varying-response-only results remain separate.')
MULTIPLICITY=('Within-hypothesis BH corrections follow the existing declared physical-class and comparison families. '
              'A separate, uniformly assembled ten-comparison companion family uses Kruskal-Wallis for H1-H8, HC3 for H9-H10, and the same primary physical-class slots as the previous inventory. '
              'It is displayed alongside the ordinary ten-comparison family, not selected in place of it according to significance. '
              'Secondary field comparisons and sensitivity omissions do not occupy extra primary slots. Each omission scenario retains its complete planned within-hypothesis family; the minimum p across omissions is not a new hypothesis test.')

def html_report(figs,alltests,comparison,within,ten,robust):
    dataset=ROOT/'output/h1_multipanel_20261105/dataset_overview/figures/dataset_overview.png'
    legend=dataset.with_name('dataset_overview_legend.txt').read_text()
    parts=['<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Residual and influence checks</title><style>body{font:16px/1.55 system-ui;background:#f6f8fa;color:#202a34;margin:0}main{max-width:1400px;margin:auto;padding:28px}h1{font-size:30px}h2{margin-top:42px;border-bottom:2px solid #ccd5dd}nav{display:flex;flex-wrap:wrap;gap:10px}a{color:#175983}nav a{padding:5px 10px;background:#e5edf3}figure{background:white;border:1px solid #d5dce4;padding:18px;margin:22px 0}figure img{width:100%;height:auto}figcaption{font-size:14px;white-space:pre-line}table{border-collapse:collapse;background:white;width:100%;font-size:13px}th,td{text-align:left;padding:9px;border-bottom:1px solid #d9e0e6;vertical-align:top}th{background:#e6eef3;position:sticky;top:0}tr:nth-child(even){background:#f0f4f7}.scroll{overflow:auto;max-height:650px}details{background:white;border:1px solid #d5dce4;padding:12px;margin:12px 0}summary{font-weight:600;cursor:pointer}.methods{white-space:pre-line;font-size:14px}</style><main>',
           '<h1>Residual and influence checks</h1><p>'+INTRO+'</p><p><a href="../revised_hypotheses_20261106/index.html">Previous full hypothesis report and tissue measurement examples</a></p><nav>'+''.join(f'<a href="#{h}">{h}</a>' for h in TITLES)+'<a href="#comparison">Changed statistics</a><a href="#T1D">T1D checks</a></nav>',
           '<h2>Complete dataset</h2><figure><img src="'+rel(dataset)+'"><figcaption>'+html.escape(legend)+'</figcaption></figure>',
           '<h2>Methods and corrections</h2><p>'+METHOD+'</p><p>'+MULTIPLICITY+'</p>',
           '<h2 id="comparison">Primary comparisons: ordinary and companion methods</h2>'+htable(TEN_HEAD,ten_rows(ten)),
           '<p>H1-H8 compare diseases; H9 compares Aab+ with T1D after β-quantity adjustment; H10 tests the added fixed score. These are not T1D-only p values.</p>',
           '<details open><summary>Both physical classes and within-hypothesis corrections</summary>'+htable(COMPARE_HEAD,compare_rows(comparison))+'</details>',
           '<h2 id="T1D">T1D associations and paired differences</h2><p>'+T1D_NOTE+'</p>'+htable(T1D_HEAD,t1d_rows(within))]
    for h,title in TITLES.items():
        group='h1_h5' if h in ['H1','H5'] else 'h2_h4' if h in ['H2','H3','H4'] else 'h6_h8' if h in ['H6','H7','H8'] else 'h9_h10'
        parts += [f'<section id="{h}"><h2>{h} · {html.escape(title)}</h2><p>'+html.escape(NOTES[h])+'</p>']
        tt=[r for r in alltests if r['hypothesis']==h]
        if tt:
            columns=['object_class','variant','endpoint','population','analysis','test','comparison','n_donors','estimate','lower','upper','p_value','p_adjusted']
            columns=[c for c in columns if any(r.get(c,'') not in ['',None] for r in tt)]
            parts+=['<details><summary>All calculated full-data and rank-companion statistics</summary>'+htable([c.replace('_',' ') for c in columns],[[fmt(r.get(c)) if c in ['estimate','lower','upper','p_value','p_adjusted'] else r.get(c,'') for c in columns] for r in tt])+'</details>']
        if h in ['H9','H10']:
            rr=[r for r in robust if r['hypothesis']==h]
            parts += [htable(['Model','Class','Estimate','Ordinary 95% CI','HC3 or retained 95% CI','Ordinary p','Check p','Check BH p'],[[r['analysis'],cls(r['object_class']),fmt(r['estimate']),fmt(r['ordinary_lower'])+' to '+fmt(r['ordinary_upper']),fmt(r['lower'])+' to '+fmt(r['upper']),fmt(r['ordinary_p']),fmt(r['p_value']),fmt(r['p_adjusted'])] for r in rr])]
        for r in [x for x in figs if x['hypothesis']==h]:
            parts+=['<figure><img loading="lazy" src="'+rel(r['path'])+'" alt="'+html.escape(r['title'],quote=True)+'"><figcaption>'+html.escape(r['legend'])+'</figcaption><p><a href="'+rel(r['path'])+'">Full-resolution figure</a> · <a href="'+rel(r['svg'])+'">SVG</a></p></figure>']
        if group=='h6_h8':
            full=json.loads((OUT/group/'diagnostic_figure_manifest_all.json').read_text())
            used={r['path'] for r in figs}
            extra=[r for r in full if r['hypothesis']==h and r['path'] not in used]
            if extra:
                parts+=['<details><summary>Additional residual, influence and uncertainty plots</summary>']
                for r in extra:parts+=['<figure><img loading="lazy" src="'+rel(r['path'])+'" alt="'+html.escape(r['title'],quote=True)+'"><figcaption>'+html.escape(r['legend'])+'</figcaption><p><a href="'+rel(r['path'])+'">Full-resolution figure</a></p></figure>']
                parts+=['</details>']
        meth=OUT/group/'methods.txt'
        if meth.exists():parts+=['<details><summary>Methods and diagnostic definitions</summary><div class="methods">'+html.escape(meth.read_text())+'</div></details>']
        tables=sorted((OUT/group/'statistics').glob('*.csv'))
        parts+=['<details><summary>Diagnostic and influence calculation tables</summary><ul>'+''.join('<li><a href="'+rel(x)+'">'+html.escape(x.stem.replace('_',' '))+'</a></li>' for x in tables)+'</ul></details></section>']
    parts+=['<h2>Verification</h2><p>Source hashes, reproduction checks, independent covariance/test calculations and figure reviews accompany this report. Full valid cohorts remain unchanged. No biological if-then branch or equivalence claim is assigned.</p><p><a href="analysis_specification_before_checks.json">Analysis specification and authorization</a> · <a href="package_validation.json">Final verification</a></p></main></html>']
    (OUT/'index.html').write_text('\n'.join(parts))

def figpage(r,i):
    width=888
    with PILImage.open(r['path']) as im:w,h=im.size
    ih=width*h/w;caption=p(r['legend'],'small');height=max(650,ih+caption.wrap(width,20000)[1]+125)
    path=TMP/f'figure_{i:03}.pdf';document(path,[Image(r['path'],width=width,height=ih),Spacer(1,9),caption],size=(972,height))
    assert len(PdfReader(path).pages)==1
    return path

def pdf_report(figs,comparison,within,ten,robust):
    TMP.mkdir(parents=True,exist_ok=True);writer=PdfWriter();writer.add_page(style.dataset_page());bookmarks=[('Dataset overview',1)]
    def add(path,title):bookmarks.append((title,len(writer.pages)+1));writer.append(path,import_outline=False)
    path=TMP/'methods.pdf';document(path,[p('Residual and influence checks','title'),p(INTRO),p(METHOD),p(MULTIPLICITY),
        p('The preceding full report supplies unchanged tissue examples, app pseudotime/composition views and measured outcome foundations. This supplement shows the requested diagnostics and method comparisons without duplicating the general β-quantity figures.')],size=(792,950));add(path,'Methods and corrections')
    path=TMP/'ten_primary.pdf';document(path,[p('Primary comparison methods','title'),p('Ordinary and uniform companion tests use separate ten-comparison BH families. Rank-based comparisons and HC3 uncertainty corrections are different checks; they are not selected by significance.','small'),table(TEN_HEAD,ten_rows(ten),[65,120,140,240,125,150])],size=(972,850));add(path,'Ten primary comparisons')
    path=TMP/'class_comparisons.pdf';document(path,[p('Separate physical classes','title'),p('Values in parentheses are within-hypothesis BH-adjusted p values. H1-H8 are disease comparisons; H9 is the adjusted Aab+-T1D contrast; H10 is the added-score comparison.','small'),table(COMPARE_HEAD,compare_rows(comparison),[230,65,190,200,155])],size=(972,1100));add(path,'Physical-class comparison statistics')
    path=TMP/'T1D.pdf';document(path,[p('T1D associations and paired differences','title'),p(T1D_NOTE,'small'),table(T1D_HEAD,t1d_rows(within),[220,60,250,155,155])],size=(972,1100));add(path,'T1D comparison statistics')
    path=TMP/'HC3.pdf'
    headers=['Model / class','n','Estimate','Ordinary 95% CI','HC3 or retained 95% CI','Ordinary p','Check p','Check BH p']
    rr=[[r['hypothesis']+' '+r['analysis'].replace('_',' ')+'\n'+cls(r['object_class']),r['n_donors'],fmt(r['estimate']),fmt(r['ordinary_lower'])+' to '+fmt(r['ordinary_upper']),fmt(r['lower'])+' to '+fmt(r['upper']),fmt(r['ordinary_p']),fmt(r['p_value']),fmt(r['p_adjusted'])] for r in robust]
    document(path,[p('Coefficient uncertainty corrections','title'),p('HC3 retains each ordinary point estimate and changes its standard error, interval and test. Censored likelihood rows are retained unchanged; their sensitivity-family BH values are recalculated with the HC3 disease-conditioned score test. H10 HC3 score tests are t tests or equivalent one-term Wald F tests, not ordinary nested partial F tests.','small'),table(headers,rr,[165,40,70,175,175,70,70,75])],size=(972,1000));add(path,'HC3 coefficient uncertainty')
    path=TMP/'scope_notes.pdf';document(path,[p('What the checks cover','title'),table(['Hyp.','Diagnostic scope and retained limitations'],[[h,NOTES[h]] for h in TITLES],[65,775])],size=(972,1150));add(path,'Diagnostic scope and corrections')
    for h,title in TITLES.items():
        group='h1_h5' if h in ['H1','H5'] else 'h2_h4' if h in ['H2','H3','H4'] else 'h6_h8' if h in ['H6','H7','H8'] else 'h9_h10'
        selected=[(i,r) for i,r in enumerate(figs) if r['hypothesis']==h]
        if not selected:
            path=TMP/(h+'_note.pdf');document(path,[p(title,'title'),p(NOTES[h]),table(COMPARE_HEAD,compare_rows([r for r in comparison if r['hypothesis']==h]),[230,65,190,200,155])],size=(972,650));add(path,h+': retained results')
        for i,r in selected:add(figpage(r,i),h+': '+r['title'])
    total=len(writer.pages)
    for i,page in enumerate(writer.pages):
        w,h=float(page.mediabox.width),float(page.mediabox.height);buf=io.BytesIO();c=canvas.Canvas(buf,pagesize=(w,h));c.setFont('DVS',8);c.setFillColor(colors.HexColor('#65707b'));c.drawString(22,12,'Residual and influence checks | 6 November 2026');c.drawRightString(w-22,12,f'{i+1} / {total}');c.save();page.merge_page(PdfReader(buf).pages[0])
    for title,num in bookmarks:writer.add_outline_item(title,num-1)
    writer.add_metadata({'/Title':'Residual and influence checks','/Subject':'Existing accepted data, standard diagnostics and explicit method comparisons'})
    with FINAL.open('wb') as f:writer.write(f)
    return dict(pdf_pages=total,pdf_sha256=hashlib.sha256(FINAL.read_bytes()).hexdigest(),bookmarks=[dict(title=t,page_1based=n) for t,n in bookmarks])

def main():
    (OUT/'statistics').mkdir(exist_ok=True)
    alltests,primary=collect_tests();comparison,within,ten,robust=comparisons(primary);figs=figures()
    (OUT/'figure_manifest.json').write_text(json.dumps(figs,indent=2,ensure_ascii=False)+'\n')
    html_report(figs,alltests,comparison,within,ten,robust)
    validation=dict(figures=len(figs),calculated_full_data_tests=len(alltests),primary_comparison_rows=len(comparison),T1D_rows=len(within),source_measurements_changed=False,Prism_exports=0,visual_review='pending')
    validation.update(pdf_report(figs,comparison,within,ten,robust));(OUT/'package_validation.json').write_text(json.dumps(validation,indent=2,ensure_ascii=False)+'\n')
    print(json.dumps({k:v for k,v in validation.items() if k!='bookmarks'},indent=2))

if __name__=='__main__':main()
