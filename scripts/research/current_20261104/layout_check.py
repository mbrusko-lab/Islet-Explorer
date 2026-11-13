"""Render the delivered figure book and check all figures and text bounds."""
import hashlib,json,subprocess,xml.etree.ElementTree as ET
from pathlib import Path
from PIL import Image,ImageDraw
from pypdf import PdfReader
import pandas as pd
from primary_table import OUT

pdf=OUT/'H1-H10_figures_and_statistics.pdf';review=OUT/'.review'
pages=review/'pages';pages.mkdir(exist_ok=True)
subprocess.run(['pdftoppm','-r','74','-png',str(pdf),str(pages/'page')],check=True)
subprocess.run(['pdftotext','-bbox',str(pdf),str(review/'words.html')],check=True)
reader=PdfReader(pdf);figures=pd.read_csv(OUT/'figure_index.csv');counts=len(reader.pages)
pngs=sorted(pages.glob('page-*.png'))
assert counts==len(figures)+2==len(pngs)
for r in figures.itertuples():
    text=reader.pages[int(r.figure)+1].extract_text()
    assert f'FIGURE {r.figure:02d}' in text,(r.figure,r.stem)
ns={'h':'http://www.w3.org/1999/xhtml'};bad=[]
for n,page in enumerate(ET.parse(review/'words.html').findall('.//h:page',ns),1):
    w=float(page.attrib['width']);h=float(page.attrib['height'])
    for word in page.findall('h:word',ns):
        if any((float(word.attrib['xMin'])<0,float(word.attrib['xMax'])>w,float(word.attrib['yMin'])<0,float(word.attrib['yMax'])>h)):bad.append((n,word.text))
for s in range(0,len(pngs),12):
    sheet=Image.new('RGB',(1280,735),'#d8dee4');d=ImageDraw.Draw(sheet)
    for j,path in enumerate(pngs[s:s+12]):
        im=Image.open(path);im.thumbnail((310,218));x=j%4*320;y=j//4*245
        sheet.paste(im,(x+(320-im.width)//2,y+19));d.text((x+5,y+2),path.stem,fill='black')
    sheet.save(review/f'contact-{1+s//12}.png')
summary={'pdf_sha256':hashlib.file_digest(pdf.open('rb'),'sha256').hexdigest(),'rendered_pages':len(pngs),'figure_pages':len(figures),'all_figure_headings_present':True,'outside_words':bad}
(OUT/'pdf_layout_validation.json').write_text(json.dumps(summary,indent=2)+'\n')
print(summary);assert not bad,bad[:10]
