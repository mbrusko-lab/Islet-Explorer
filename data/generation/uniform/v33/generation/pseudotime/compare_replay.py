"""Compare the pseudotime step replayed on the served generation with the approved fit of 2026-12-04.

Usage: compare_replay.py APPROVED REPLAY --report OUT.json [--served DIR]

APPROVED is the approved fit's directory (output/v33_balanced_pseudotime_20261204 in the working checkout, with
predecessor/ and analysis/). REPLAY is run_pseudotime.sh's directory for the served generation. SERVED, if given, is
the data source the live development release was built from; its four pseudotime tables must equal the replay's.

The replay passes when:
- the catalogue of Islets and Clusters equals the approved starting catalogue, byte for byte;
- the starting object table equals the approved one in every column the registration keeps (all but the root-based
  trajectory columns it replaces);
- the fit's files equal the approved fit's, byte for byte (its timing log aside);
- the three recomputed tables and the five unchanged tables equal the approved ones, byte for byte;
- the registered record equals the approved one, except the digest of its starting record (whose root-based fields
  differ, and which the registration drops) and the comparison with a live release, which a replay does not make.
"""
import argparse
import hashlib
import json
from pathlib import Path

import pandas as pd

REPLACED = ["is_dpt_root", "pseudotime_raw", "pseudotime_rank", "paga_cluster", "paga_x", "paga_y"]
FIT = ["balanced_donors.csv", "balanced_features.csv", "balanced_object_scores.csv", "balanced_ready.json"]
TABLES = ["workbook_object_scores.csv", "workbook_donor_scores.csv", "workbook_model.csv",
          "workbook_leiden_stability.csv", "workbook_endpoints.csv", "workbook_contrasts.csv",
          "workbook_cluster_composition.csv", "workbook_marker_profiles.csv"]
SERVED = ["workbook_object_scores.csv", "workbook_donor_scores.csv", "workbook_model.csv", "workbook_ready.json"]


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def compare(approved, replay, served):
    checks = {}

    def same_bytes(label, a, b):
        checks[label] = dict(passed=digest(a) == digest(b), approved=digest(a), replay=digest(b))

    same_bytes("predecessor/object_score_eligibility.csv", approved / "predecessor/object_score_eligibility.csv",
               replay / "predecessor/object_score_eligibility.csv")
    a = pd.read_csv(approved / "predecessor/workbook_object_scores.csv", float_precision="round_trip")
    b = pd.read_csv(replay / "predecessor/workbook_object_scores.csv", float_precision="round_trip")
    kept = [c for c in a.columns if c not in REPLACED]
    columns_equal = list(a.columns) == list(b.columns)
    values_equal = columns_equal and a[kept].equals(b[kept])
    checks["predecessor/workbook_object_scores.csv"] = dict(
        passed=bool(columns_equal and values_equal), compared_columns=kept, replaced_columns=REPLACED)
    for name in FIT:
        same_bytes("analysis/fit/" + name, approved / "analysis/fit" / name, replay / "analysis/fit" / name)
    for name in TABLES:
        same_bytes("analysis/" + name, approved / "analysis" / name, replay / "analysis" / name)
    ra = json.loads((approved / "analysis/workbook_ready.json").read_text())
    rb = json.loads((replay / "analysis/workbook_ready.json").read_text())
    excluded = {("predecessor", "workbook_ready_sha256"), ("predecessor", "unchanged_tables_equal_live_dev_release")}
    for record in (ra, rb):
        for outer, inner in excluded:
            record[outer].pop(inner)
    checks["analysis/workbook_ready.json"] = dict(
        passed=ra == rb and list(ra) == list(rb), excluded=sorted(".".join(k) for k in excluded),
        differing_keys=sorted(k for k in set(ra) | set(rb) if ra.get(k) != rb.get(k)))
    if served:
        for name in SERVED:
            if name == "workbook_ready.json":
                left = json.loads((served / name).read_text())
                right = json.loads((replay / "analysis" / name).read_text())
                for record in (left, right):
                    for outer, inner in excluded:
                        record[outer].pop(inner)
                checks["served/" + name] = dict(passed=left == right, excluded=sorted(".".join(k) for k in excluded))
            else:
                same_bytes("served/" + name, served / name, replay / "analysis" / name)
    return dict(passed=all(c["passed"] for c in checks.values()), approved=str(approved), replay=str(replay),
                served=str(served) if served else None, checks=checks)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("approved", type=Path)
    parser.add_argument("replay", type=Path)
    parser.add_argument("--served", type=Path)
    parser.add_argument("--report", type=Path, required=True)
    a = parser.parse_args()
    report = compare(a.approved, a.replay, a.served)
    a.report.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({"passed": report["passed"],
                      "failed": [k for k, v in report["checks"].items() if not v["passed"]]}, indent=1))
    raise SystemExit(0 if report["passed"] else 1)


if __name__ == "__main__":
    main()
