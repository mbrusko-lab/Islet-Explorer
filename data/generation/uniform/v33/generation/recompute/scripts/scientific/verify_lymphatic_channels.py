"""Read native recorded planes and the registered app stack at the signed physical channel positions."""
from cohort import *
from concurrent.futures import ThreadPoolExecutor
import tifffile,cv2
A=REPO/'output/ji_fig1d_pdpn_native_audit_20261203/acquisition'
sys.path.insert(0,str(roots.CODE/'marker_refit'))
from check_native_channel_planes import read_patches
cv2.setNumThreads(1)
source=pd.read_csv(A/'acquisition_and_classifier_by_donor.csv');fields=pd.read_csv(A/'independent_native_fields.csv')
images=DEP/'analysis-source/images';layout=jd(images/'channel_names.json')
def sample(row):
    pos=list(fields.loc[fields.case_id.eq(row.case_id),['y','x']].itertuples(index=False,name=None))
    raw=Path(row.quantification_image);display=images/(row.tag+'.ome.tiff');desc=layout[display.name]
    assert row.cycle4_ch3 in ['Podoplanin','PDPN'] and row.cycle4_ch4=='HLADR'
    assert desc['names'][desc['PDPN']]=='PDPN' and desc['names'][desc['HLADR']]=='HLADR'
    assert row.native8_vs_acquired_PDPN_r>.99 and row.native9_vs_acquired_HLADR_r>.99
    with tifffile.TiffFile(raw) as q,tifffile.TiffFile(display) as p:
        for name,plane in [('PDPN',8),('HLADR',9)]:
            native=read_patches(q,raw,plane,pos);viewer=read_patches(p,display,desc[name],pos)
            np.testing.assert_array_equal(native,viewer)
    return {'donor':row.tag,'independent_fields':len(pos),'pixels_per_marker':int(native.size),'PDPN_native_plane_zero_based':8,'HLA_DR_native_plane_zero_based':9,'PDPN_viewer_plane_zero_based':int(desc['PDPN']),'HLA_DR_viewer_plane_zero_based':int(desc['HLADR']),'mismatched_pixels':0,'pdpn_mask_sha256':STRUCT[row.tag]['masks'][0]['corrected_sha256']}
with ThreadPoolExecutor(2) as pool: rows=list(pool.map(sample,source.itertuples()))
def full(case):
    row=source.set_index('case_id').loc[case]
    raw=Path(row.quantification_image)
    approved=jd(Path(row.v33_approved_input))
    digests={}
    with tifffile.TiffFile(raw) as native:
        level=native.series[0].levels[0]
        flat=len(level.pages)==1 and len(level.shape)==3
        image=tifffile.memmap(raw,series=0,level=0,mode='r') if flat else None
        for plane in (8,9):
            values=image[plane] if flat else level.pages[plane].asarray(maxworkers=1)
            filtered=cv2.medianBlur(np.ascontiguousarray(values,dtype=np.uint16),3)
            digests[plane]=hashlib.sha256(filtered.astype('<u2',copy=False)).hexdigest()
            del values,filtered
    assert approved['filtered_sha256']==digests[8]
    return dict(case_id=case,donor=row.tag,source=raw,current_reference_filter_sha256=approved['filtered_sha256'],recomputed_plane8_sha256=digests[8],recomputed_plane9_sha256=digests[9])
five=[6356,6450,6505,6516,6563]
with ThreadPoolExecutor(2) as pool: full_read=list(pool.map(full,five))
prior=pd.read_csv(A/'whole_image_classifier_sha256_five_donors.csv').set_index('case_id')
for v in full_read:
    for k in ['current_reference_filter_sha256','recomputed_plane8_sha256','recomputed_plane9_sha256']:
        assert v[k]==prior.at[v['case_id'],k]
    assert v['current_reference_filter_sha256']==v['recomputed_plane8_sha256'] and v['recomputed_plane8_sha256']!=v['recomputed_plane9_sha256']
    v['source']=str(v['source'])
assert len(rows)==20 and len(full_read)==5
writej(NEW/'lymphatic_channel_readback.json',{'pass':True,'scientific_ready_sha256':sha(NEW/'READY.json'),'structure_mask_receipt_sha256':sha(NEW/'structure_verification.json'),'acquisition_record_sha256':sha(A/'acquisition_and_classifier_by_donor.csv'),'native_fields_sha256':sha(A/'independent_native_fields.csv'),'viewer_channel_map_sha256':sha(images/'channel_names.json'),'all_donor_fields':rows,'whole_registered_filter_checks':full_read})
print('VERIFIED',len(rows),'registered channel stacks;',len(full_read),'full native filtered images',flush=True)
