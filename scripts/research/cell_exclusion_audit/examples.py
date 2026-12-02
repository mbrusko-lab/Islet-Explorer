"""Select outcome-stratified image illustrations using opaque ID ordering."""
import pandas as pd
from PIL import Image,ImageDraw,ImageFont
from native import OUT

def run():
    d=pd.read_parquet(OUT/'review_key.parquet').merge(pd.read_csv(OUT/'image_test.csv'),on='review_id')
    rows=[]
    sheet=Image.new('RGB',(900,5*200),'white')
    for i,group in enumerate(['analyzed','marker conflict','cell_area_below_min','nucleus_fills_cell','missing_nucleus_geometry']):
        for j,match in enumerate([True,False]):
            sub=d[(d.reason_set==group)&(d['sample']=='probability')&~d.clipped&(d['matches_0.85'].eq(1)==match)]
            r=sub.sort_values('review_id').iloc[0]
            rows.append(r)
            im=Image.open(OUT/'detector_views'/(r.review_id+'.png'))
            sheet.paste(im.resize((320,160)),(j*450,i*200+22))
            ImageDraw.Draw(sheet).text((j*450+2,i*200+2),group+'  '+r.donor+'  '+r.review_id, fill='black')
    sheet.save(OUT/'examples_preview.png')
    pd.DataFrame(rows).to_csv(OUT/'image_examples.csv',index=False)
if __name__=='__main__':run()
