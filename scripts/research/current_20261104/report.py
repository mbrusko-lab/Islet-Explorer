"""Assemble the measured endpoints, exact tests, and vector figures."""
from pathlib import Path
import hashlib, html, io, json, re
import pandas as pd
from pypdf import PdfReader, PdfWriter, Transformation
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import Paragraph
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib import colors
from xml.sax.saxutils import escape
from primary_table import collect,ROOT,OUT,MEASURES

W,H=842,595
COLORS={"ink":"#182532","gray":"#485765","blue":"#245777","line":"#b8c9d2","tint":"#f0f4f6"}
TITLES={
 "h1_raw_scatter":"Core immune fraction and β-cell density",
 "h1_welch_donor_slopes":"Mean donor slopes for core immune fraction and β-cell density",
 "h1_companion_estimates":"β-cell presence, positive-object density and reciprocal immune localization",
 "h2_sensitivities":"ColIV boundary widths and core immune density",
 "h3_sensitivities":"Immune density across capillary-crossing distances",
 "h4_sensitivities":"LGALS3-positive source-cell definitions and β-cell density",
 "h6_raw_scatter":"Observed excess endocrine adjacency and core β-cell density",
 "h7_raw_scatter":"Observed nerve–capillary proximity and core β-cell density",
 "h8_raw_scatter":"Immune-cell density and small β-bearing Cluster density in tissue tiles",
 "h1_core_immune_density":"Core immune-cell density and β-cell density",
 "h1_peri_immune_density":"Peri immune-cell density and core β-cell density",
 "h1_outer_immune_density":"Outer-field immune-cell density and core β-cell density",
 "h2_raw_scatter":"Nonvascular ColIV coverage and core immune-cell density",
 "h3_paired_donor_densities":"Immune density near capillary crossings and in reference tissue",
 "h4_raw_scatter":"LGALS3-positive source-cell allocation and β-cell density",
 "direct_disease_comparisons":"Adjusted associations across disease groups",
 "cell_quantity":"β-cell presence and endocrine-cell densities",
 "endocrine_composition":"Endocrine-cell composition",
 "cluster_occupancy":"Composition-cluster occupancy by donor",
 "cluster_occupancy_disease":"Composition-cluster occupancy by disease group",
 "h6_beta_density_by_disease":"Endocrine adjacency and β-cell density",
 "h7_beta_density_by_disease":"Nerve–capillary proximity and β-cell density",
 "h8_tissue_fields_by_disease":"Local tissue fields and small β-bearing Cluster density",
 "composition_map":"Composition map and app pseudotime",
 "clinical_held_out_prediction":"Held-out C-peptide predictions",
 "clinical_disease_conditioned_held_out_prediction":"Disease-adjusted C-peptide predictions",
 "coverage_association_and_beta_quantity":"ColIV association across the shared β-density range",
 "individual_T1D_predictions":"Individual T1D observations and predictions",
 "censored_score_coefficients":"Spatial-score coefficients in censored C-peptide models",
}
PROTOCOL={
 "H1":"Core immune cells divided by core plus 0–20 µm peri immune cells, versus core β-cell density. The 20–100 µm outer immune field is a model adjustment. The separate regional plots show actual core, peri and outer densities.",
 "H2":"Accepted Collagen IV occupancy of the nonvascular ±2 µm endocrine boundary band, versus core immune density. The 5 µm band is a supporting analysis.",
 "H3":"Immune density near capillary crossings minus immune density in the remaining inner boundary band, aggregated by donor. The primary width is 10 µm.",
 "H4":"Macrophage share of LGALS3-positive macrophage and epithelial source cells, versus core β-cell density. The numerator and denominator are cell counts obtained from accepted binary marker states.",
 "H5":"Percentage of complete paired objects per donor containing at least one β cell. Secondary endpoints include cell fractions, absolute densities and occupancy of all 11 current composition clusters.",
 "H6":"Observed excess β–α/δ adjacency relative to composition-preserving label permutations, versus core β-cell density.",
 "H7":"Fraction of accepted peri Nerve area within 20 µm of Capillary geometry, versus core β-cell density. Zero-β objects are included when proximity is defined.",
 "H8":"Small β-bearing Cluster density versus the local immune field on 200 µm tissue tiles. Epithelial and stromal context uses marker-positive cell densities. Zero-object tiles are retained.",
 "H9":"Aab+–T1D comparison of donor ColIV association coefficients within the shared tissue β-density range, adjusted for β-cell density.",
 "H10":"Nested C-peptide regressions with and without the fixed spatial score. Held-out donor prediction error and the censored-observation sensitivity are reported separately.",
}
def title(stem):
    if stem.endswith("_app_profiles"):
        return MEASURES[stem.split("_")[0].upper()]+" across app states"
    if stem in TITLES:return TITLES[stem]
    s=re.sub(r"^h[0-9]+_","",stem).replace("_"," ").replace("beta","β-cell").replace("c peptide","C-peptide")
    return s[0].upper()+s[1:]
def hypothesis(path):
    stem=path.stem
    if stem.startswith("h") and re.match(r"h\d+_",stem):return stem.split("_")[0].upper()
    if "h1_h4" in path.parts:return "H1–H4"
    if "h5" in path.parts:return "H5"
    if "h9" in path.parts:return "H9"
    if "h10" in path.parts:return "H10"
    return "App"
def figures():
    records=[]
    sources={}
    def relative(p,base=OUT):
        path=Path(p)
        if not path.is_absolute():path=(ROOT/path if path.parts[0]=='output' else base/path)
        if not path.is_file():raise FileNotFoundError(path)
        return str(path.relative_to(OUT))
    for name in ['shared','h5','h1_h4']:
        for row in pd.read_csv(OUT/name/'figure_manifest.csv').fillna('').to_dict('records'):
            fields=[row.get(k,'') for k in ['source_csv','plot_data','statistics']]
            sources[row['stem']]=[relative(p) for field in fields for p in field.split(';') if p]
    for row in json.loads((OUT/'h6_h8/figure_manifest.json').read_text())['figures']:
        sources[row['stem']]=[relative(p) for p in row['data_csv']]
    for row in json.loads((OUT/'h9_h10/figure_manifest.json').read_text()):
        sources[row['stem']]=[relative(p,OUT/'h9_h10') for p in row['source_csv']]
    for folder in ["h1_h4","h5","h6_h8","h9_h10","shared"]:
        for p in sorted((OUT/folder).rglob("figures/*.png")):
            legend=p.with_name(p.stem+"_legend.txt")
            assert all(x.is_file() for x in (legend,p.with_suffix(".pdf"),p.with_suffix(".svg"))),p
            records.append(dict(stem=p.stem,hypothesis=hypothesis(p),title=title(p.stem),png=str(p.relative_to(OUT)),pdf=str(p.with_suffix(".pdf").relative_to(OUT)),svg=str(p.with_suffix(".svg").relative_to(OUT)),legend=str(legend.relative_to(OUT))))
    priority=["h1_raw_scatter","h1_core_immune_density","h1_peri_immune_density","h1_outer_immune_density","direct_disease_comparisons","h2_raw_scatter","h3_paired_donor_densities","h4_raw_scatter","cell_quantity","h6_raw_scatter","h6_beta_density_by_disease","h7_raw_scatter","h7_beta_density_by_disease","h8_raw_scatter","h8_tissue_fields_by_disease","coverage_association_and_beta_quantity","clinical_held_out_prediction"]
    priority.insert(1, "h1_welch_donor_slopes")
    groups=["H1","H1–H4","H2","H3","H4","H5","H6","H7","H8","H9","H10","App"]
    records.sort(key=lambda r:(groups.index(r["hypothesis"]),priority.index(r["stem"]) if r["stem"] in priority else 100, r["stem"].endswith("_app_profiles"),r["stem"]))
    for i,r in enumerate(records,1):
        r["figure"]=i
        r["source_tables"]=";".join(sources[r["stem"]])
    pd.DataFrame(records).to_csv(OUT/"figure_index.csv",index=False)
    return records
def body(c,text,x,top,width,fs=10,leading=14):
    para=Paragraph(escape(text).replace("\n","<br/>"),ParagraphStyle("p",fontName="DV",fontSize=fs,leading=leading,textColor=colors.HexColor(COLORS["ink"])))
    _,height=para.wrap(width,H*3)
    para.drawOn(c,x,top-height)
    return top-height
def base(c,p,name):
    c.setFont("DV",8);c.setFillColor(COLORS["blue"]);c.drawString(30,H-24,name)
    c.setStrokeColor(COLORS["line"]);c.line(30,32,W-30,32)
    c.setFillColor(COLORS["gray"]);c.drawString(30,19,"Islet Explorer  /  4 November 2026");c.drawRightString(W-30,19,str(p))
def heading(c,text):
    c.setFont("DVB",19);c.setFillColor(COLORS["ink"]);c.drawString(30,H-57,text)
def additional_h1(records):
    match=next((r for r in records if r['stem']=='h1_welch_donor_slopes'),None)
    if match is None:return ''
    r=pd.read_csv(OUT/"h1_h4/statistics/h1_welch_omnibus.csv").iloc[0]
    return (f"Additional H1 mean comparison (Figure {match['figure']}). Welch’s one-way ANOVA on the "
            f"{int(r.n_donors)} donor slopes gives F({r.df_num:g}, {r.df_den:.3f}) = {r.F:.4f}, p = {r.p_value:.5f}. "
            "Figure data include the three pairwise Welch t-tests and BH-adjusted pairwise p-values.")
def single(c):
    c.showPage();c.save()
def make_pdf(test,records):
    for key,font in [("DV","DejaVuSans"),("DVB","DejaVuSans-Bold")]:
        pdfmetrics.registerFont(TTFont(key,f"/usr/share/fonts/truetype/dejavu/{font}.ttf"))
    writer=PdfWriter()
    def new():
        buf=io.BytesIO();return buf,canvas.Canvas(buf,pagesize=(W,H))
    def seal(buf,c):
        single(c);buf.seek(0);return PdfReader(buf).pages[0]
    b,c=new();base(c,1,"HYPOTHESIS TESTS   /   CURRENT PRODUCTION DATA");heading(c,"Pancreatic tissue measurements by disease group")
    top=body(c,"20 donors   ·   7 ND, 7 Aab+, 6 T1D   ·   3,199,606 eligible cells   ·   4,848 paired endocrine objects",30,H-72,W-60,11,14)
    top=body(c,"November component-v2 release. The analysis uses accepted tissue and cell geometry, binary marker states, cell identities, and physical neighborhoods. Donors are the biological replicates.",30,top-8,W-60,10,14)
    xs=[31,78,450,515,650,735]
    y=top-36;c.setFillColor(COLORS["tint"]);c.rect(28,y-5,W-56,23,stroke=0,fill=1)
    for col,x in zip(["Test","Primary comparison","Donors","Objects or tiles","p","BH q"],xs):
        c.setFont("DVB",9);c.setFillColor(COLORS["ink"]);c.drawString(x,y+2,col)
    for i,row in enumerate(test.itertuples(),1):
        y-=25
        if i%2==0:c.setFillColor("#f6f8f9");c.rect(28,y-6,W-56,24,stroke=0,fill=1)
        cells=[row.hypothesis,MEASURES[row.hypothesis],str(row.n_donors),f"{int(row.n_objects):,}" if pd.notna(row.n_objects) else "—",f"{row.p_value:.5g}",f"{row.p_bh_ten_slots:.5g}"]
        for val,x in zip(cells,xs):
            c.setFont("DV",9.5);c.setFillColor(COLORS["ink"]);c.drawString(x,y+2,val)
    end=body(c,"BH q applies to the ten current primary tests. H8 observations are tissue tiles. H9 has four donors, two per group, and one residual degree of freedom. H10 uses the 19 measured C-peptide observations for the primary test. Within-disease estimates, supporting tests and their separate adjustment families accompany the figure data.",30,y-20,W-60,9.5,13)
    if additional_h1(records):
        assert body(c,additional_h1(records),30,end-8,W-60,9.5,13)>35
    writer.add_page(seal(b,c))
    b,c=new();base(c,2,"MEASUREMENT DEFINITIONS");heading(c,"What each primary comparison measures")
    top=H-77
    for k,txt in PROTOCOL.items():
        c.setFont("DVB",10);c.setFillColor(COLORS["blue"]);c.drawString(31,top-11,k)
        top=body(c,txt,76,top,W-110,9.4,12.7)-10
    assert top>31,top
    writer.add_page(seal(b,c))
    for r in records:
        b,c=new();page=r["figure"]+2;base(c,page,f"FIGURE {r['figure']:02d}   /   {r['hypothesis']}")
        c.setFont("DVB",13);c.setFillColor(COLORS["ink"]);c.drawString(30,H-49,r["title"])
        txt=(OUT/r["legend"]).read_text().strip()
        if r['stem']=='h3_paired_donor_densities':
            tests=pd.read_csv(OUT/'h1_h4/statistics/h3_paired_tests.csv').query('width_um == 10')
            txt=txt.split('Exact paired Wilcoxon')[0].strip()+' Paired two-sided Wilcoxon signed-rank tests at the plotted width are adjusted across the pooled and three within-disease comparisons. '
            txt+=' '.join(f'{v.donor_status} (n={v.donors} donors): p={v.p_value:.4g}, adjusted p={v.p_BH:.4g}.' for v in tests.itertuples())
        par=Paragraph(escape(txt).replace("\n","<br/>"),ParagraphStyle("leg",fontName="DV",fontSize=9,leading=11.8))
        _,ch=par.wrap(W-60,H*6)
        long=ch>136
        if not long:par.drawOn(c,30,44)
        else:body(c,"See the full figure legend and exact statistics in the companion gallery and text file.",30,60,W-60,9,12)
        top=H-65;floor=62 if long else 52+ch;source=PdfReader(OUT/r["pdf"]).pages[0]
        x0,y0=float(source.mediabox.left),float(source.mediabox.bottom)
        w,h=float(source.mediabox.width),float(source.mediabox.height)
        k=min((W-58)/w,(top-floor)/h)
        position=Transformation().translate(-x0,-y0).scale(k).translate((W-w*k)/2,floor+(top-floor-h*k)/2)
        target=seal(b,c);target.merge_transformed_page(source,position)
        writer.add_page(target);writer.add_outline_item(f"{r['hypothesis']}  {r['title']}",page-1)
    pdf=OUT/"H1-H10_figures_and_statistics.pdf"
    writer.add_metadata({"/Title":"Pancreatic tissue measurements by disease group · November 2026"})
    with pdf.open("wb") as out:writer.write(out)
    return pdf

def gallery(test,records):
    doc=['<!doctype html><meta charset="utf-8"><title>H1–H10 figures and statistics</title><style>body{font:16px/1.5 system-ui;max-width:1200px;padding:24px;margin:auto;color:#182532}nav{display:flex;gap:1em;flex-wrap:wrap;background:#eaf2f6;padding:10px}td,th{padding:.4em .7em;text-align:left;border-bottom:1px solid #ccd9df}img{max-width:100%;height:auto}figcaption{max-width:1050px}figure{margin:1em 0 4em}a{color:#245777}pre{white-space:pre-wrap;font:inherit}</style><h1>H1–H10 figures and statistics</h1><p>Current component-v2 app data · 4 November 2026 · 20 donors</p><p><a href="H1-H10_figures_and_statistics.pdf">Figure book</a> · <a href="primary_statistics.csv">Primary tests</a> · <a href="prism/App_Hypotheses_plot_data.pzfx">Prism data</a></p>']
    doc.append('<nav>'+ ' '.join(f'<a href="#g{k}">{k}</a>' for k in dict.fromkeys(r["hypothesis"] for r in records))+'</nav>')
    pretty=test[["hypothesis","measures","n_donors","n_objects","p_value","p_bh_ten_slots"]].copy()
    doc.append(pretty.to_html(index=False,na_rep="—"))
    if additional_h1(records):
        doc.append('<p>'+html.escape(additional_h1(records))+' <a href="#h1_welch_donor_slopes">Figure and tables</a></p>')
    last=None
    for r in records:
        g=r["hypothesis"]
        if g!=last:doc.append(f'<h2 id="g{g}">{g}</h2>');last=g
        links=' · '.join(f'<a href="{html.escape(p)}">{html.escape(Path(p).stem)}</a>' for p in r['source_tables'].split(';'))
        doc.append(f'<figure id="{r["stem"]}"><h3>Figure {r["figure"]}. {html.escape(r["title"])}</h3><img loading="lazy" src="{r["png"]}" alt="{html.escape(r["title"])}"><figcaption>{html.escape((OUT/r["legend"]).read_text()).replace(chr(10),"<br>")}<br><a href="{r["pdf"]}">Vector PDF</a> · <a href="{r["svg"]}">SVG</a><br>Tables: {links}</figcaption></figure>')
    (OUT/"index.html").write_text("\n".join(doc))
def main():
    t=collect();r=figures();pdf=make_pdf(t,r);gallery(t,r)
    print(json.dumps({"figure_sets":len(r),"pages":len(PdfReader(pdf).pages),"sha256":hashlib.sha256(pdf.read_bytes()).hexdigest()},indent=2))
if __name__=="__main__":
    main()
