"""Resolve the production component sources for the existing edge measurement."""
import json
import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
CONFIG = json.loads((ROOT / "tmp/component-build-20261102-v2/build-config.json").read_text())
APP = Path(CONFIG["assembly_root"])
ROOT_INPUT = ROOT / "tmp/hypotheses_20261104_edge_inputs"
OUT = ROOT / "output/app_hypotheses_20261104/shared"
source = Path(CONFIG["structure_source"])
classifier = Path(CONFIG["classifier_run"])
selection = Path(CONFIG["source_package"])
links = {key:source/key for key in ["cell_geojson","islets","inputs"]}
links.update({key:classifier/key for key in ["fit","qupath","planes","provenance","project_manifest.json"]})
links["typing"] = selection/"typing"
ROOT_INPUT.mkdir(parents=True,exist_ok=True)
for key,target in links.items():
    assert target.exists(),target
    link=ROOT_INPUT/key
    if not link.exists():link.symlink_to(target)
    assert link.resolve()==target.resolve()
report=json.loads((APP/"endocrine_object_audit.json").read_text())["source_sha256"]
verified={}
for key,digest in report.items():
    if "candidate-v2/cell_geojson/" in key or "candidate-v2/islets/" in key:
        relative=key.split("candidate-v2/")[1]
        actual=hashlib.file_digest((ROOT_INPUT/relative).open("rb"),"sha256").hexdigest()
        assert actual==digest,(relative,actual,digest)
        verified[relative]=actual
assert len(verified)==40,len(verified)
(OUT/"edge_source_binding.json").write_text(json.dumps({"paths":{k:str(v) for k,v in links.items()},"current_candidate_checksums":verified},indent=2)+"\n")
print("Verified all 20 cell segmentation and all 20 endocrine geometry hashes against the live component audit.")
