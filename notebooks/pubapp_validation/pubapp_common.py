"""Shared configuration, loaders and check helpers for the PubApp validation notebooks.

Every notebook in this folder re-derives one PubApp output from the files the app serves.
It does not import the app or its producers. Each notebook records its checks with
`check()` and ends with `summarize_checks()`.

Data root
---------
The default is what the production PubApp serves (release `split-v33-dev-844c1d31205a-f873ea09`,
active since 2026-12-06: app `f873ea0`, data `v33-data-20261204-844c1d31205a`; the name's "dev"
is historical). The development PubApp was stopped and masked on 2026-12-09; the notebooks work
only with production. To check another release, set the environment variable PUBAPP_DATA_ROOT to its `data/`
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

OUTPUT = Path('/data/panc_CODEX/Islet-Explorer/output')
# The production data: a local copy whose MANIFEST.sha256 and release.env match the VM's byte for byte.
DEFAULT_DATA = OUTPUT / 'v33_peri_cosine_dev_20261204/release/split/releases/v33-source-20261204-844c1d31205a/data'
DATA = Path(os.environ.get('PUBAPP_DATA_ROOT', DEFAULT_DATA))
RELEASE_DIR = DATA.parent
# A clean worktree of the production app commit; its 126 app files match the VM's app manifest.
APP = Path(os.environ.get('PUBAPP_APP_SOURCE', OUTPUT / 'production_app_f873ea0/app/shiny_app'))
# What production serves (VM runtime/deployments/active.state, checked 2026-12-09):
# release split-v33-dev-844c1d31205a-f873ea09 = app commit f873ea0 + data v33-data-20261204-844c1d31205a.
SERVED_RELEASE = os.environ.get('PUBAPP_RELEASE', 'split-v33-dev-844c1d31205a-f873ea09')
SERVED_APP_COMMIT, SERVED_DATA_ID = SERVED_RELEASE.rsplit('-', 1)[1][:7], SERVED_RELEASE.split('-')[-2]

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

# ---- owner rules for labels (2026-12-08) ----------------------------------------------------
# "THERE IS NO VASCULAR CLASS" / "THE 82 VASCULAR CELLS CAN BE ADDED TO UNCLASSIFIED". In this release the
# label 'Vascular' holds only 82 cells whose broad lineage is vascular and whose subtype is undetermined,
# the same fallback as 'Endocrine' and 'Immune'. The served app lists it as a phenotype; notebook 00
# records that as a failed check. Checks still compare the app's served values; the notebooks' figures
# and summaries count these cells as unclassified.
NOT_A_CLASS = ('Vascular',)
# "ENDOCRINE IN PERI IS NOT A CELL TYPE, IT IS A SEPARATE MEASURE OF PROXIMITY TO OTHER ENDOCRINE OBJECTS".
# Endocrine cells in an object's peri band (0-20 um) belong to neighbouring endocrine objects. Peri
# cell-type compositions here leave them out of numerator and denominator, and show their share of the
# peri cells separately as a proximity measure.
ENDOCRINE_TYPES = ('Beta cell', 'Alpha cell', 'Delta cell', 'CHGA+ hormone-negative')
ENDOCRINE_LABELS = ENDOCRINE_TYPES + ('Endocrine',)   # 'Endocrine': endocrine cells of undetermined subtype
PERI_ENDOCRINE_TITLE = 'peri endocrine cells (% of peri cells): proximity to other endocrine objects, not a cell type'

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
    """Short id of the served data: the release name's trailing hash (844c1d31205a by default)."""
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


# ---- composition figures: one panel per category -------------------------------------------
def panel_grid(n: int, ncols: int = 5, w: float = 4.0, h: float = 3.0):
    """A grid of n panels, each with its own y-scale; unused cells are hidden.

    Compositions are drawn one category per panel rather than stacked, so categories that
    hold a small share stay readable on their own axis.
    """
    ncols = max(1, min(ncols, n))
    nrows = int(np.ceil(n / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(w * ncols, h * nrows), squeeze=False)
    axes = axes.ravel()
    for ax in axes[n:]:
        ax.set_visible(False)
    return fig, axes[:n]


def donor_bars(ax, values: pd.Series, status_of: pd.Series, labels: bool = True):
    """Bars of one quantity per donor, coloured by donor status, in the order of `values`."""
    st = status_of.reindex(values.index)
    ax.bar(range(len(values)), values.to_numpy(), color=[STATUS_COLOR.get(s, MUTED) for s in st], width=.8)
    ax.set_xticks(range(len(values)), values.index if labels else [''] * len(values), rotation=90, fontsize=6)
    if labels:
        for t, s in zip(ax.get_xticklabels(), st):
            t.set_color(STATUS_COLOR.get(s, INK))
    ax.set_xlim(-.6, len(values) - .4)


def status_legend(fig, extra=(), **kw):
    """One figure-level legend with the three status colours (plus any extra handles)."""
    from matplotlib.patches import Patch
    h = [Patch(color=STATUS_COLOR[s], label=s) for s in STATUSES] + list(extra)
    fig.legend(handles=h, loc=kw.pop('loc', 'upper right'), ncol=kw.pop('ncol', len(h)), fontsize=kw.pop('fontsize', 9), **kw)
