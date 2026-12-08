"""Shared configuration, loaders and check helpers for the PubApp validation notebooks.

Every notebook in this folder re-derives one PubApp output from the files the app serves.
It does not import the app or its producers. Each notebook records its checks with
`check()` and ends with `summarize_checks()`.

Data root
---------
The default is the data the development PubApp serves since 2026-12-06
(release `split-v33-dev-be0395ca0987-a3c48fe1`, app `a3c48fe`, data `be0395ca0987`).
Production serves `844c1d31205a`, which differs only in the four trajectory workbook files.
To check another release, set the environment variable PUBAPP_DATA_ROOT to its `data/`
directory before starting the kernel, or reassign `DATA` in a notebook's configuration cell.
"""
from __future__ import annotations

import json
import os
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

RUN = Path('/data/panc_CODEX/Islet-Explorer/output/v33_balanced_pseudotime_20261204')
DEFAULT_DATA = RUN / 'release/split/releases/v33-source-20261204-be0395ca0987/data'
DATA = Path(os.environ.get('PUBAPP_DATA_ROOT', DEFAULT_DATA))
RELEASE_DIR = DATA.parent
APP = Path(os.environ.get('PUBAPP_APP_SOURCE', RUN / 'app-source/app/shiny_app'))
# What the development PubApp serves (HANDOFF_20261208: unchanged since 2026-12-06 15:22 UTC):
# release split-v33-dev-be0395ca0987-a3c48fe1 = app commit a3c48fe + data v33-data-20261204-be0395ca0987.
DEV_RELEASE = os.environ.get('PUBAPP_DEV_RELEASE', 'split-v33-dev-be0395ca0987-a3c48fe1')
DEV_APP_COMMIT, DEV_DATA_ID = DEV_RELEASE.rsplit('-', 1)[1][:7], DEV_RELEASE.split('-')[-2]

# ---- style (app DONOR_COLORS, Paul Tol bright) -------------------------------------------
plt.rcParams.update({
    'figure.dpi': 110, 'savefig.dpi': 150, 'font.size': 10, 'axes.titlesize': 11,
    'axes.spines.top': False, 'axes.spines.right': False, 'axes.grid': True,
    'grid.color': '#e6e6e6', 'grid.linewidth': 0.6, 'axes.axisbelow': True,
    'legend.frameon': False,
})
STATUSES = ('ND', 'Aab+', 'T1D')
STATUS_COLOR = {'ND': '#4477AA', 'Aab+': '#CC6633', 'T1D': '#228833'}
STATUS_MARKER = {'ND': 'o', 'Aab+': 's', 'T1D': '^'}
INK, MUTED, REF_COLOR = '#222222', '#9a9a9a', '#7B3294'
PIXEL_SIZE_UM = 0.3774

# ---- checks -------------------------------------------------------------------------------
CHECKS: list[dict] = []


def _plain(value):
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, (list, tuple)):
        return type(value)(_plain(v) for v in value)
    if isinstance(value, dict):
        return {k: _plain(v) for k, v in value.items()}
    return value


def check(step: str, name: str, value, passed) -> bool:
    """Record one check and print it as PASS or FAIL."""
    value = _plain(value)
    passed = bool(passed)
    CHECKS.append(dict(step=step, check=name, value=value, passed=passed))
    print(f"[{'PASS' if passed else 'FAIL'}] {step}: {name} = {value}")
    return passed


def note(step: str, name: str, value) -> None:
    """Record a measurement that has no pass/fail criterion (reported, not judged)."""
    value = _plain(value)
    CHECKS.append(dict(step=step, check=name, value=value, passed=None))
    print(f"[NOTE] {step}: {name} = {value}")


def summarize_checks(title: str = '') -> pd.DataFrame:
    """Draw and return the table of every check recorded in this kernel."""
    summary = pd.DataFrame(CHECKS)
    if summary.empty:
        print('no checks recorded')
        return summary
    judged = summary[summary.passed.notna()]
    n_pass = int(judged.passed.astype(bool).sum())
    head = f'{n_pass} of {len(judged)} checks passed; {len(summary) - len(judged)} notes'
    print(head)
    fig, ax = plt.subplots(figsize=(11, .26 * len(summary) + .7))
    ys = np.arange(len(summary))
    colors = ['#1a9850' if p is True else '#b2182b' if p is False else '#bdbdbd'
              for p in summary.passed]
    ax.scatter(np.zeros(len(summary)), ys, marker='s', s=60, c=colors)
    for y, r in zip(ys, summary.itertuples()):
        tag = 'PASS' if r.passed is True else 'FAIL' if r.passed is False else 'NOTE'
        text = f'{tag}  {r.step}: {r.check} = {r.value}'
        ax.text(.02, y, text[:180], va='center', fontsize=7.5)
    ax.set(xlim=(-.01, 1), ylim=(len(summary) - .5, -.5), xticks=[], yticks=[],
           title=(title + ': ' if title else '') + head)
    ax.grid(False)
    for sp in ax.spines.values():
        sp.set_visible(False)
    plt.show()
    return summary


# ---- files --------------------------------------------------------------------------------
def file_hash(path) -> str:
    h = sha256()
    with open(path, 'rb') as fh:
        for block in iter(lambda: fh.read(1 << 22), b''):
            h.update(block)
    return h.hexdigest()


def release_manifest() -> dict:
    return json.loads((DATA / 'manifest.json').read_text())


def release_sha256_list() -> pd.DataFrame:
    """MANIFEST.sha256 beside data/: one row per served file."""
    rows = [line.split(maxsplit=1) for line in
            (RELEASE_DIR / 'MANIFEST.sha256').read_text().splitlines() if line.strip()]
    return pd.DataFrame(rows, columns=['sha256', 'path'])


def verify_listed(paths) -> None:
    """Hash each served file named (relative to the release dir) against MANIFEST.sha256."""
    listed = release_sha256_list().set_index('path').sha256
    for rel in paths:
        rel = str(rel)
        rel = rel if rel.startswith('data/') else f'data/{rel}'
        got = file_hash(RELEASE_DIR / rel)
        check('inputs', f'sha256 {rel}', got[:12], listed.get(rel) == got)


def read_parquet(rel: str) -> pd.DataFrame:
    return pd.read_parquet(DATA / rel)


def donor_metadata() -> pd.DataFrame:
    return pd.read_csv(DATA / 'donor_metadata.csv')


def status_order(df: pd.DataFrame, status_col: str, donor_col: str) -> list:
    """Donors ordered ND, Aab+, T1D, then by id (the app's donor order)."""
    per = df.groupby(donor_col)[status_col].first()
    return sorted(per.index, key=lambda d: (STATUSES.index(per[d]) if per[d] in STATUSES else 9, str(d)))


def data_id() -> str:
    """Short id of the served data: the release name's trailing hash (be0395ca0987 by default)."""
    return RELEASE_DIR.name.rsplit('-', 1)[-1]


def app_reference(tab: str, rerun: bool = False) -> Path:
    """Directory of the values the app's own R code computes for `tab` on this data root.

    app_reference/export_<tab>.R sources the app's R/ files and runs the tab's server under
    shiny::testServer, then writes the plotted tables as CSV. The export runs once per data
    root (about a minute) and is reused afterwards; pass rerun=True to refresh it.
    """
    import subprocess
    out = Path(__file__).resolve().parent / 'app_reference' / 'out' / data_id() / tab
    script = out.parents[2] / f'export_{tab}.R'
    done = out / 'DONE'
    if rerun or not done.exists():
        out.mkdir(parents=True, exist_ok=True)
        res = subprocess.run(['Rscript', str(script), str(APP), str(DATA), str(out)],
                             capture_output=True, text=True)
        if res.returncode != 0:
            raise RuntimeError(f'export_{tab}.R failed:\n{res.stderr[-3000:]}')
        done.write_text(res.stdout[-2000:])
    return out


def show_table(df: pd.DataFrame, n: int = 20):
    with pd.option_context('display.max_columns', 60, 'display.width', 200):
        return df.head(n)
