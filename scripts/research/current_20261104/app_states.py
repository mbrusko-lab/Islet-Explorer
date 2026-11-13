"""Bind the November analysis to the live app's coordinates and runtime trajectory."""
import hashlib
import importlib.util
import json
import os
from pathlib import Path

os.environ.setdefault("NUMBA_NUM_THREADS", "1")
os.environ.setdefault("NUMBA_CACHE_DIR", "/tmp/islet_nov_dpt_cache")
import anndata as ad
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
APP = ROOT / "data/development/uniform-20donor-20261102-component-app-v2"
OUT = ROOT / "output/app_hypotheses_20261104/shared"

def sha(path):
    return hashlib.file_digest(path.open("rb"), "sha256").hexdigest()

def main():
    OUT.mkdir(parents=True, exist_ok=True)
    h5 = APP / "islet_explorer.h5ad"
    receipt = json.loads((ROOT / "docs/evidence/pubapps_live_20261104_ui_corrections.json").read_text())
    parity_path = ROOT / "docs/evidence" / receipt["verification"]["release_parity"]["report"]
    assert sha(parity_path) == receipt["verification"]["release_parity"]["report_sha256"]
    parity = json.loads(parity_path.read_text())
    # The parity check names the manifest of the DATA tree. The live receipt
    # separately identifies that manifest and the outer release manifest.
    assert receipt["status"] == "active_verified" and parity["identity"]["release_manifest_sha256"] == receipt["data"]["data_manifest_sha256"]
    assert sha(h5) == parity["identity"]["canonical_h5ad_sha256"]
    assert sha(APP / "donor_metadata.csv") == parity["identity"]["donor_metadata_sha256"]
    a = ad.read_h5ad(h5)
    obs = a.obs.copy()
    states = pd.DataFrame({"islet_id": obs["combined_islet_id"].astype(str),
                           "in_composition_embedding": obs["in_composition_embedding"].astype(bool),
                           "leiden_0.5": pd.to_numeric(obs["leiden_0.5"], errors="coerce").astype("Int64"),
                           "umap_1": np.asarray(a.obsm["X_umap"])[:, 0],
                           "umap_2": np.asarray(a.obsm["X_umap"])[:, 1]}).reset_index(drop=True)
    module_file = ROOT / "app/shiny_app/python/paga_pseudotime.py"
    spec = importlib.util.spec_from_file_location("current_app_dpt", module_file)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module._FEATURES_CSV = str(APP / "barlow_islet_features.csv")
    result = module.compute_pseudotime(min_cells=10, max_cells=None, object_classes=None)
    if "error" in result:
        raise RuntimeError(result["error"])
    dpt = pd.DataFrame(result)
    finite = np.isfinite(dpt.pseudotime)
    dpt["pt_rank"] = np.nan
    dpt.loc[finite, "pt_rank"] = (dpt.loc[finite, "pseudotime"].rank()-0.5) / finite.sum()
    fitted = states.loc[states.in_composition_embedding]
    # DPT requires ten core cells. Composition UMAP also requires a defined
    # endocrine composition; these are distinct documented app populations.
    assert set(fitted.islet_id).issubset(set(dpt.islet_id))
    states = states.merge(dpt, how="left", validate="one_to_one", on="islet_id")
    states.to_parquet(OUT / "app_states.parquet", index=False)
    states.to_csv(OUT / "app_states.csv", index=False)
    ctx = module._context(10,None,None)
    audit = {"app_root":str(APP),"live_release":receipt["activation"]["release"],
             "parity_receipt":parity["identity"],"source_files":{str(p.relative_to(ROOT)):sha(p) for p in
             [h5, APP/"donor_metadata.csv",APP/"barlow_islet_features.csv",APP/"uniform_release.json",module_file]},
             "paired_objects":len(states),"embedding_objects":len(fitted),"dense_profiles":ctx["A"].n_obs,
             "features":ctx["features"],"finite_DPT":int(finite.sum()),"root_profile":int(ctx["root"])}
    (OUT/"app_states_provenance.json").write_text(json.dumps(audit,indent=2)+"\n")
    print(audit["paired_objects"],audit["embedding_objects"],audit["finite_DPT"],flush=True)

if __name__=="__main__":
    main()
