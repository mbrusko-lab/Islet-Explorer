"""Bind the unchanged measured identity rules and final spatial parents for all 20 donors."""
from cohort import *
import copy
r=copy.deepcopy(TBASE)
donors=[jd(NEW/'anatomy_receipts'/(tag+'.json')) for tag in sorted(r['donors'])]
assert len(donors)==20 and sum(x['objects'] for x in donors)==expected_cohort()['all_objects'] and sum(x['cells'] for x in donors)==3525894
for name in ['inventory','geometry','memberships','structure_coverage']:
    share_dir(NEW/name,TYP/'anatomy/scientific'/name)
manifest=TYP/'anatomy/manifest.json'
writej(manifest,dict(donors=donors,previous_anatomy_manifest_path=r['anatomy_manifest_path'],previous_anatomy_sha256=r['anatomy_manifest_sha256'],source_exclusions_sha256=sha(RUN/'retired_clusters.csv'),spatial_delta_verification_sha256=sha(DELTA/'verification.json')))
r['previous_ready_sha256']=sha(BASE/'typing/READY.json')
r['object_exclusion_parent_typing_path']=str(BASE/'typing/READY.json')
r['object_exclusion_parent_typing_sha256']=r['previous_ready_sha256']
r['anatomy_manifest_path']=str(manifest);r['anatomy_manifest_sha256']=sha(manifest)
r['object_only_exclusion_source_path']=str(RUN/'retired_clusters.csv');r['object_only_exclusion_source_sha256']=sha(RUN/'retired_clusters.csv')
r['object_only_exclusion_parent_updates_path']=str(DELTA/'cell_parent_delta.parquet');r['object_only_exclusion_parent_updates_sha256']=sha(DELTA/'cell_parent_delta.parquet')
for d in donors:
    tag=d['donor'];r['donors'][tag].update(inventory_sha256=d['inventory_sha256'],final_context_sha256=d['final_context_sha256'])
    r['inventory_sha256'][tag]=d['inventory_sha256']
    if 'figure_calls_sha256' in d:r['donors'][tag]['figure_calls_sha256']=d['figure_calls_sha256']
# The run's image edge clears the edge-adjusted eligibilities of the cells outside the corrected inset of an image
# whose field it corrects (image_edges.py); verified_label_counts.py accepts exactly those changes.
if image_edges.corrected():
    r['image_edge']=dict(verification_path=str(roots.IMAGE_EDGE/'verification.json'),verification_sha256=image_edges.record_sha256(),
                         corrected=image_edges.corrected())
writej(TYP/'READY.json',r)
print('TYPING',sha(TYP/'READY.json'),flush=True)
