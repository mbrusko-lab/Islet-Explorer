"""Check the actual runtime and both final source manifests before the owner-project switch."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time

import roots
root=roots.RUN
release=root/'release'
def read(p):return json.loads(p.read_text())
def sha(p):
    with p.open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()
for p in [root/'source_closure.json',root/'qupath/verified.json',release/'materialized.json']:
    while not p.is_file():time.sleep(3)
runtime=release/'data'; identity=read(release/'materialized.json')
assert identity['data_manifest_sha256']==sha(runtime/'manifest.json')
assert identity['uniform_release_sha256']==sha(runtime/'uniform_release.json')==read(root/'source_closure.json')['uniform_release_sha256']
assert read(root/'qupath/verified.json')['source_verification_sha256']==read(root/'source_closure.json')['independent_final_state_sha256']
command=[sys.executable,str(root/'exclusion_gate.py'),'--candidate',str(runtime),str(root/'typing'),str(root/'scientific')]
subprocess.run(command,check=True)
record={'passed':True,'data_manifest_sha256':sha(runtime/'manifest.json'),'source_closure_sha256':sha(root/'source_closure.json'),
        'qupath_verification_sha256':sha(root/'qupath/verified.json'),'exclusion_roster_sha256':sha(root/'retired_clusters.csv'),
        'verifier_sha256':sha(root/'exclusion_gate.py'),'objects':5011,'full_object_inventory':9749,'donors':20}
dest=release/'object-exclusion-readback.json';temp=dest.with_suffix('.next.json')
temp.write_text(json.dumps(record,indent=2)+'\n');temp.replace(dest)
