"""Prepare the balanced pseudotime's inputs from a finished generation (the first step of run_pseudotime.sh).

The approved fit of 2026-12-04 (method nd_reference_balanced_percentile) started from the generation's workbook
tables as changed later that day (output/v33_beta_positive_20261204): an eligible Islet or Cluster enters the
trajectory only with at least one typed intra beta cell. Those tables add n_intra_beta, mark the other eligible
objects 'No typed intra beta cell', and record the trajectory eligibility, the size of the composition cohort and the
cluster-composition denominator. Their root-based trajectory columns are replaced by the balanced fit, so they are
taken as the generation wrote them.

This step makes that change to the generation's own tables and writes, under V33_PSEUDOTIME:
  analysis-source/  the generation's trajectory feature table and donor table
  predecessor/      the generation's workbook tables with the change above
  inputs.sha256     the digests register.py checks
  predecessor.json  where they came from
Replayed on the served generation, it reproduces the tables the approved fit started from (compare_replay.py).
"""
import hashlib
import json
import os
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import roots  # noqa: E402

RUN = roots.RUN
ANALYSIS, STAGE = RUN / "analysis", RUN / "analysis-source"
BASE = Path(os.environ["V33_PSEUDOTIME"])
SRC, OLD = BASE / "analysis-source", BASE / "predecessor"
SOURCES = ["barlow_islet_features.csv", "donor_metadata.csv"]
COPIED = ["leiden_ready.json", "paga_ready.json", "workbook_cluster_composition.csv", "workbook_contrasts.csv",
          "workbook_donor_scores.csv", "workbook_endpoints.csv", "workbook_leiden_stability.csv",
          "workbook_marker_profiles.csv", "workbook_model.csv"]
FITTED, NO_BETA = "Fitted", "No typed intra beta cell"
ELIGIBILITY = "Eligible islets and endocrine clusters with at least one physically eligible, typed intra beta cell."
DENOMINATOR = ("All physically eligible intra cells of the full four-fraction composition cohort in the indicated "
               "composition Leiden cluster.")


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def table(path):
    return pd.read_csv(path, float_precision="round_trip")


def save_json(path, value):
    tmp = path.with_suffix(".pending")
    tmp.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    tmp.replace(path)


def main():
    if SRC.exists() or OLD.exists():
        raise SystemExit(f"{BASE} already holds inputs; the fit is written into a new directory")
    ready = json.loads((ANALYSIS / "workbook_ready.json").read_text())
    assert all(digest(ANALYSIS / name) == value for name, value in ready["files"].items())
    for name in ("workbook_object_scores.csv", "workbook_ready.json"):
        assert digest(ANALYSIS / name) == digest(STAGE / name), name    # the tables the generation serves
    for folder in (SRC, OLD):
        folder.mkdir(parents=True)
    for name in SOURCES:
        shutil.copyfile(STAGE / name, SRC / name)
    assert digest(SRC / "barlow_islet_features.csv") == ready["input_sha256"]["trajectory_features"]
    assert digest(SRC / "donor_metadata.csv") == ready["input_sha256"]["donor_metadata"]

    features = table(SRC / "barlow_islet_features.csv").set_index("qupath_object_id", verify_integrity=True)
    beta = features["n_core_Beta cell"]
    assert beta.notna().all() and (beta >= 0).all() and (beta == beta.round()).all()
    beta = beta.astype(int)
    eligible = set(features.index[features.eligible_pair_current])

    # Objects: every eligible pair keeps its row; only those with a typed intra beta cell are fitted.
    scores = table(ANALYSIS / "workbook_object_scores.csv")
    assert scores.object_uuid.is_unique and set(scores.object_uuid) == eligible
    assert scores.fitted.all() and scores.reason.eq(FITTED).all()
    n = beta.loc[scores.object_uuid].to_numpy()
    scores["fitted"] = n > 0
    scores["reason"] = np.where(n > 0, FITTED, NO_BETA)
    scores["n_intra_beta"] = n
    scores.to_csv(OLD / "workbook_object_scores.csv", index=False)

    # The catalogue of all Islets and Clusters: the composition cohort, and within it the fitted objects.
    catalog = table(ANALYSIS / "object_score_eligibility.csv")
    assert catalog.object_uuid.is_unique and set(catalog.object_uuid) == set(features.index)
    cohort = catalog.fitted.to_numpy(bool)
    assert set(catalog.object_uuid[cohort]) == eligible and catalog.reason[cohort].eq(FITTED).all()
    n = beta.loc[catalog.object_uuid].to_numpy()
    catalog["fitted"] = cohort & (n > 0)
    catalog["reason"] = np.where(cohort & (n == 0), NO_BETA, catalog.reason)
    catalog["n_intra_beta"] = n
    catalog["in_composition_embedding"] = cohort
    catalog.to_csv(OLD / "object_score_eligibility.csv", index=False)

    for name in COPIED:
        shutil.copyfile(ANALYSIS / name, OLD / name)
    ready["files"]["workbook_object_scores.csv"] = digest(OLD / "workbook_object_scores.csv")
    ready["cluster_composition_denominator"] = DENOMINATOR
    ready["n_composition_objects"] = len(scores)
    ready["trajectory_eligibility"] = ELIGIBILITY
    save_json(OLD / "workbook_ready.json", ready)

    written = [f"analysis-source/{name}" for name in SOURCES] + sorted(
        f"predecessor/{p.name}" for p in OLD.iterdir() if p.is_file())
    (BASE / "inputs.sha256").write_text("".join(f"{digest(BASE / name)}  {name}\n" for name in written))
    revision = RUN / "logs/code-revision.txt"
    save_json(BASE / "predecessor.json", dict(
        generation=str(RUN), generation_code_revision=revision.read_text() if revision.exists() else None,
        change="Eligible Islets and Clusters without a typed intra beta cell are not fitted (2026-12-04).",
        n_composition_objects=len(scores), n_fitted=int(scores.fitted.sum()),
        n_without_beta=int((~scores.fitted).sum()), n_catalogued=len(catalog),
        generation_files={name: digest(ANALYSIS / name) for name in
                          ["workbook_object_scores.csv", "object_score_eligibility.csv", "workbook_ready.json", *COPIED]}
        | {"analysis-source/" + name: digest(STAGE / name) for name in SOURCES},
        written={name: digest(BASE / name) for name in written}))
    print("predecessor", {"composition objects": len(scores), "fitted": int(scores.fitted.sum())}, flush=True)


if __name__ == "__main__":
    main()
