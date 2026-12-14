import hashlib
import json
from pathlib import Path

def filehash(path):
    with path.open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()

def final_state(science,typing_ready):
    path=science/'final_state_verification.json'
    proof=json.loads(path.read_text())
    if proof.get('pass') is not True:
        raise ValueError('The independent cell and object reconstruction did not pass.')
    for key,target in [('typing_ready_sha256',typing_ready),('scientific_ready_sha256',science/'READY.json')]:
        if proof.get(key)!=filehash(target):raise ValueError(f'The independent final-state audit belongs to a different {key} source.')
    return filehash(path)
