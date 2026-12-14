"""Cross-check the independent reportability table and bind final registered evidence in the app manifest."""
import hashlib
import json
from pathlib import Path
import pandas as pd
import h5py

import roots
import object_calls
root = roots.RUN
stage = root / 'analysis-source'
science = root / 'scientific'
read = lambda path: json.loads(path.read_bytes())
sha = lambda path: hashlib.sha256(path.read_bytes()).hexdigest()
source = 'macrophage_intra_reportability.csv'
def endpoints(path, drop=()):
    frame = pd.read_csv(path)
    return frame[~frame.object_uuid.isin(drop)].set_index(['donor','object_uuid'], verify_integrity=True).sort_index().sort_index(axis=1)

# The app serves the counted objects: an object cut by the acquisition edge keeps its row in the scientific table.
calls = object_calls.calls()
edge = calls.index[calls.disposition.eq(object_calls.EDGE_CUT)]
pd.testing.assert_frame_equal(endpoints(stage/source), endpoints(science/'features'/source, edge), check_dtype=False, rtol=1e-12, atol=1e-14)
with h5py.File(stage/'islet_explorer.h5ad') as atlas:
    assert atlas['uns/data_provenance/source_sha256'][()].decode() == sha(roots.CODE/'recompute/data/generation/compile_app_source.py')
ready=read(science/'READY.json')
path=stage/'uniform_release.json'
manifest=read(path)
assert manifest['scientific_ready_sha256']==sha(science/'READY.json')
assert ready['measurement_verification_sha256']==sha(science/'measurements/verification.json')
manifest.update(final_anatomy_sha256=ready['anatomy_manifest_sha256'],
                final_structural_replay_sha256=ready['registered_structure_replay_sha256'],
                final_measurements_sha256=ready['measurement_verification_sha256'])
payload=json.dumps(manifest,indent=2,ensure_ascii=False)+'\n'
if path.read_text()!=payload:
    temp=path.with_suffix('.next.json')
    temp.write_text(payload)
    temp.replace(path)
print('Validated final evidence bindings and both macrophage endpoints')
