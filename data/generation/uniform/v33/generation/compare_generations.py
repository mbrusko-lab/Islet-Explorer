#!/usr/bin/env python3
"""Compare a regenerated v33 generation directory with a reference generation.

A produced file passes when it is byte-identical to its reference counterpart, or when it is equal after three
normalizations of the candidate: its own root is written as the reference root; the digest of every candidate file
that already passed is replaced by the digest of its reference counterpart (iterated to a fixpoint, because
receipts name the digests of other receipts and tables); and fields that record timing are set aside (JSON keys
and CSV columns whose names say seconds, time, date and so on, and GeoPackage gpkg_contents.last_change).
Parquet and HDF5 files are compared by content. Symlinks must name the same target after root substitution.
With --as-run, receipts may name the code that ran: each vendored file's path and digest are written as the path
and digest of the file that ran (AS_RUN.json), so a receipt that records code passes only if it names that file.

Prints a summary and writes a JSON report; exits 1 on any other difference, on a missing file or on an extra file.

Usage: compare_generations.py REFERENCE CANDIDATE --report OUT.json [--allow-reference-only RELPATH ...]
           [--as-run AS_RUN.json --data-checkout DIR --work-checkout DIR]
"""
import argparse
import csv
import hashlib
import io
import json
import os
import re
import sqlite3
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

PRODUCED = ["analysis", "analysis-source", "component_counts", "embedding-audit", "geometry-build",
            "geometry-cache", "scientific", "source-readback", "source-shards", "spatial_delta", "typing",
            "source_closure.json", "recompute_input.json", "retired_clusters.csv"]
SKIP_DIRS = {"__pycache__"}
SKIP_SUFFIXES = {".pyc", ".log"}
TIMING = re.compile(r"second|elapsed|duration|timing|timestamp|started|finished|wall|(^|_)time($|_)|(^|_)at$|date$",
                    re.I)
HEX64 = re.compile(r"\b[0-9a-f]{64}\b")
LAST_CHANGE = re.compile(r"('\d{4}-\d\d-\d\dT\d\d:\d\d:\d\d(\.\d+)?Z')")


def sha(path):
    with open(path, "rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def listing(root):
    files, links = {}, {}
    for top in PRODUCED:
        base = root / top
        if base.is_symlink():
            links[top] = os.readlink(base)
            continue
        if base.is_file():
            files[top] = base
            continue
        if not base.is_dir():
            continue
        for folder, dirs, names in os.walk(base):
            for name in sorted(dirs):
                path = Path(folder) / name
                if name in SKIP_DIRS:
                    dirs.remove(name)
                elif path.is_symlink():
                    links[str(path.relative_to(root))] = os.readlink(path)
                    dirs.remove(name)
            for name in names:
                path = Path(folder) / name
                if path.suffix in SKIP_SUFFIXES:
                    continue
                rel = str(path.relative_to(root))
                if path.is_symlink():
                    links[rel] = os.readlink(path)
                else:
                    files[rel] = path
    return files, links


def timing_key(key):
    return any(TIMING.search(part) for part in re.split(r"[/\[\]]", key) if part)


class Normalizer:
    def __init__(self, ref_root, cand_root):
        self.ref_root, self.cand_root, self.mapping, self.paths, self.code = ref_root, cand_root, {}, {}, {}

    def text(self, value):
        for vendored in sorted(self.paths, key=len, reverse=True):
            value = value.replace(vendored, self.paths[vendored])
        value = value.replace(self.cand_root, self.ref_root)
        return HEX64.sub(lambda m: self.mapping.get(m.group(0), m.group(0)), value)

    def add_as_run(self, as_run, checkouts):
        code = as_run.resolve().parent
        for record in json.loads(as_run.read_text())["files"]:
            as_run_path = str(checkouts[record["as_run_checkout"]] / record["as_run_path"])
            self.mapping[record["vendored_sha256"]] = record["as_run_sha256"]
            # A file changed since vendoring (its record says how) stands for the same step script.
            self.mapping[hashlib.sha256((code / record["vendored"]).read_bytes()).hexdigest()] = record["as_run_sha256"]
            self.paths[str(code / record["vendored"])] = as_run_path
            self.code[as_run_path] = record["as_run_sha256"]

    def value(self, value):
        if isinstance(value, bytes):
            try:
                return self.text(value.decode("utf-8")).encode("utf-8")
            except UnicodeDecodeError:
                return value
        return self.text(value) if isinstance(value, str) else value


def json_differences(ref, cand, norm, path=""):
    if isinstance(cand, str):
        cand = norm.text(cand)
    if isinstance(ref, dict) and isinstance(cand, dict):
        cand = {norm.text(k): v for k, v in cand.items()}
        out = []
        for key in sorted(set(ref) | set(cand)):
            sub = f"{path}/{key}"
            if key not in cand:
                out.append((sub, "missing in candidate"))
            elif key not in ref:
                out.append((sub, "only in candidate"))
            else:
                out += json_differences(ref[key], cand[key], norm, sub)
        return out
    if isinstance(ref, list) and isinstance(cand, list):
        if len(ref) != len(cand):
            return [(path, f"list length {len(ref)} vs {len(cand)}")]
        out = []
        for i, (x, y) in enumerate(zip(ref, cand)):
            out += json_differences(x, y, norm, f"{path}[{i}]")
        return out
    if isinstance(ref, float) and isinstance(cand, float) and ref != ref and cand != cand:
        return []
    return [] if ref == cand else [(path, "value")]


def compare_json(ref, cand, norm):
    differences = json_differences(json.loads(Path(ref).read_bytes()), json.loads(Path(cand).read_bytes()), norm)
    return verdict(differences)


def verdict(differences):
    if not differences:
        return "equal", []
    real = [f"{key}: {kind}" for key, kind in differences if not timing_key(key)]
    return ("timing_only", sorted({d[0] for d in differences})[:50]) if not real else ("different", real[:40])


def compare_text(ref, cand, norm):
    a, b = Path(ref).read_text(), norm.text(Path(cand).read_text())
    if a == b:
        return "equal", []
    left, right = list(csv.reader(io.StringIO(a))), list(csv.reader(io.StringIO(b)))
    if len(left) != len(right) or not left or left[0] != right[0]:
        return "different", ["rows or header differ"]
    header = left[0]
    differences = []
    for row_a, row_b in zip(left[1:], right[1:]):
        if len(row_a) != len(row_b):
            return "different", ["row width differs"]
        differences += [(f"/{header[j]}", "value") for j, (x, y) in enumerate(zip(row_a, row_b)) if x != y]
    return verdict(sorted(set(differences)))


def compare_parquet(ref, cand, norm):
    import pyarrow.parquet as pq
    left, right = pq.read_table(ref), pq.read_table(cand)
    if not left.schema.remove_metadata().equals(right.schema.remove_metadata()):
        return "different", ["schema differs"]
    if left.equals(right):
        return "equal", []
    a, b = left.to_pandas(), right.to_pandas()
    differences = []
    for column in a.columns:
        x, y = a[column], b[column]
        if y.dtype == object:
            y = y.map(norm.value)
        same = (x.isna() & y.isna()) | (x == y)
        if not bool(same.all()):
            differences.append((f"/{column}", "value"))
    return verdict(differences)


def compare_hdf5(ref, cand, norm):
    import h5py
    import numpy as np
    differences = []

    def same(a, b):
        a, b = np.asarray(a), np.asarray(b)
        if a.dtype.kind in "OSU" or b.dtype.kind in "OSU":
            b = np.vectorize(norm.value, otypes=[b.dtype if b.dtype.kind != "U" else object])(b) if b.size else b
            return a.shape == b.shape and all(x == y for x, y in zip(a.ravel().tolist(), b.ravel().tolist()))
        return a.shape == b.shape and np.array_equal(a, b, equal_nan=a.dtype.kind == "f")

    def walk(x, y, path):
        for key in sorted(set(x.attrs) | set(y.attrs)):
            if key not in x.attrs or key not in y.attrs or not same(x.attrs[key], y.attrs[key]):
                differences.append((f"{path}@{key}", "attribute"))
        if isinstance(x, h5py.Dataset) or isinstance(y, h5py.Dataset):
            if not (isinstance(x, h5py.Dataset) and isinstance(y, h5py.Dataset)) or not same(x[()], y[()]):
                differences.append((path, "value"))
            return
        for key in sorted(set(x) | set(y)):
            if key not in x or key not in y:
                differences.append((f"{path}/{key}", "missing"))
            else:
                walk(x[key], y[key], f"{path}/{key}")

    with h5py.File(ref, "r") as x, h5py.File(cand, "r") as y:
        walk(x, y, "")
    return verdict(differences)


def compare_gpkg(ref, cand, norm):
    def dump(path):
        with sqlite3.connect(f"file:{path}?mode=ro", uri=True) as con:
            return list(con.iterdump())
    a, b = dump(ref), dump(cand)
    if a == b:
        return "equal", []
    if len(a) != len(b):
        return "different", ["statement count differs"]
    timing, other = [], []
    for x, y in zip(a, b):
        if x == y:
            continue
        # sqlite3.iterdump quotes the table name; the sqlite3 shell does not. last_change is the write time.
        if re.match(r'INSERT INTO "?gpkg_contents"? ', x) and LAST_CHANGE.sub("T", x) == LAST_CHANGE.sub("T", y):
            timing.append("/gpkg_contents/last_change")
        else:
            other.append(f"/{x[:60]}: value")
    if other:
        return "different", other[:40]
    return "timing_only", sorted(set(timing))


def dicts(value):
    if isinstance(value, dict):
        yield value
        for item in value.values():
            yield from dicts(item)
    elif isinstance(value, list):
        for item in value:
            yield from dicts(item)


def tree_mappings(cand_root, cand_files, cand_sha, norm):
    """Map tree digests ({"type": "tree", "relative_path", "sha256"}: sha256 of "name  sha256" lines of the sorted
    files) once their files' digests are mapped. A tree is mapped only if its raw digest reproduces the recorded
    value, which confirms the listing format."""
    added = False
    for rel, path in cand_files.items():
        if not rel.endswith(".json"):
            continue
        try:
            data = json.loads(path.read_bytes())
        except ValueError:
            continue
        for node in dicts(data):
            if node.get("type") != "tree" or not isinstance(node.get("relative_path"), str):
                continue
            folder = path.parent / node["relative_path"]
            if not folder.is_dir():
                continue
            names = sorted(p.name for p in folder.iterdir() if p.is_file())
            shas = [cand_sha.get(str((folder / n).relative_to(cand_root))) for n in names]
            if not names or None in shas:
                continue
            raw = hashlib.sha256("\n".join(f"{n}  {s}" for n, s in zip(names, shas)).encode()).hexdigest()
            if raw != node.get("sha256") or raw in norm.mapping:
                continue
            listing = "\n".join(f"{n}  {norm.mapping.get(s, s)}" for n, s in zip(names, shas))
            norm.mapping[raw] = hashlib.sha256(listing.encode()).hexdigest()
            added = True
    return added


COMPARERS = {".json": compare_json, ".csv": compare_text, ".tsv": compare_text, ".txt": compare_text,
             ".parquet": compare_parquet, ".h5ad": compare_hdf5, ".h5": compare_hdf5, ".gpkg": compare_gpkg}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("reference", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--report", type=Path, required=True)
    parser.add_argument("--allow-reference-only", action="append", default=[], metavar="RELPATH",
                        help="A reference file produced by a step outside the compared chain (repeatable).")
    parser.add_argument("--as-run", type=Path, metavar="AS_RUN.json",
                        help="Map vendored code paths and digests to the code that ran (needs both checkouts).")
    parser.add_argument("--data-checkout", type=Path)
    parser.add_argument("--work-checkout", type=Path)
    args = parser.parse_args(argv)
    norm = Normalizer(str(args.reference.resolve()), str(args.candidate.resolve()))
    if args.as_run:
        if not (args.data_checkout and args.work_checkout):
            parser.error("--as-run needs --data-checkout and --work-checkout")
        norm.add_as_run(args.as_run, {"data_checkout": args.data_checkout.resolve(),
                                      "work_checkout": args.work_checkout.resolve()})
    ref_files, ref_links = listing(args.reference)
    cand_files, cand_links = listing(args.candidate)
    common = sorted(set(ref_files) & set(cand_files))
    with ThreadPoolExecutor(16) as pool:
        ref_sha = dict(zip(common, pool.map(lambda r: sha(ref_files[r]), common)))
        cand_sha = dict(zip(common, pool.map(lambda r: sha(cand_files[r]), common)))
    result = {"identical": [], "equal_after_normalization": [], "timing_only": {}, "different": {},
              "reference_only": [], "candidate_only": [], "allowed_reference_only": [], "moved_code": [],
              "links_equal": [], "links_different": {}}
    pending = []
    for rel in common:
        if ref_sha[rel] == cand_sha[rel]:
            result["identical"].append(rel)
        elif Path(rel).suffix in COMPARERS:
            pending.append(rel)
        else:
            result["different"][rel] = ["bytes differ; no content comparer for this file type"]
    last = {}
    while pending:
        progressed = False
        for rel in list(pending):
            try:
                status, detail = COMPARERS[Path(rel).suffix](ref_files[rel], cand_files[rel], norm)
            except Exception as error:  # an unreadable file is a difference; report the error type only
                status, detail = "different", [f"unreadable: {type(error).__name__}"]
            last[rel] = (status, detail)
            if status != "different":
                pending.remove(rel)
                norm.mapping[cand_sha[rel]] = ref_sha[rel]
                progressed = True
                if status == "equal":
                    result["equal_after_normalization"].append(rel)
                else:
                    result["timing_only"][rel] = detail
        if not progressed and not tree_mappings(args.candidate, cand_files, cand_sha, norm):
            break
    for rel in pending:
        result["different"][rel] = last[rel][1]
    allowed = set(args.allow_reference_only)
    for rel in sorted(set(ref_files) - set(cand_files)):
        if rel in allowed:
            result["allowed_reference_only"].append(rel)
        elif norm.code.get(str(Path(norm.ref_root) / rel)) == sha(ref_files[rel]):
            # Code that ran from inside the reference generation and is now committed (see AS_RUN.json).
            result["moved_code"].append(rel)
        else:
            result["reference_only"].append(rel)
    result["candidate_only"] = sorted(set(cand_files) - set(ref_files))
    for rel in sorted(set(ref_links) | set(cand_links)):
        target_ref, target_cand = ref_links.get(rel), cand_links.get(rel)
        if target_cand is not None:
            target_cand = target_cand.replace(norm.cand_root, norm.ref_root)
        if target_ref == target_cand:
            result["links_equal"].append(rel)
        else:
            result["links_different"][rel] = [target_ref, target_cand]
    passed = not (result["different"] or result["reference_only"] or result["candidate_only"]
                  or result["links_different"])
    counts = {key: len(value) for key, value in result.items()}
    report = {"reference": norm.ref_root, "candidate": norm.cand_root, "passed": passed, "counts": counts,
              "produced_entries": PRODUCED, "digest_substitutions": len(norm.mapping), **result}
    args.report.write_text(json.dumps(report, indent=1) + "\n")
    print(json.dumps({"passed": passed, "counts": counts}, indent=1))
    for rel, why in list(result["different"].items())[:40]:
        print("DIFFERENT", rel, json.dumps(why)[:400])
    for rel in result["reference_only"][:30]:
        print("REFERENCE ONLY", rel)
    for rel in result["candidate_only"][:30]:
        print("CANDIDATE ONLY", rel)
    for rel, targets in list(result["links_different"].items())[:30]:
        print("LINK", rel, targets)
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
