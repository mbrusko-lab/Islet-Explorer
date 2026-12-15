"""Shared configuration, loaders and check helpers for the PubApp validation notebooks.

Every notebook in this folder re-derives one PubApp output from the files the app serves.
It does not import the app or its producers. Each notebook records its checks with
`check()` and ends with `summarize_checks()`.

Release root: the one parameter
-------------------------------
Everything is read from one release root, `RELEASE_ROOT`. The default is the root of what
production serves: generation 9, release `split-v33-prod-bd4db94dec53-9b9d8ebd` (activated
2026-12-09: app `9b9d8eb`, data `v33-data-20261209-bd4db94dec53`; rollback
`split-v33-prod-bd4db94dec53-f144c8f4`). Its `production_activated.json` names the app commit
and the data id; the data directory (`split/releases/*-<data hash>/data`) and the app tree
(`split/apps/app-<commit>/pubapp`, with `app/shiny_app` accepted for legacy bundles) are found
from them. A root without that file (a
candidate such as generation 10, `v33_generation10_release_20261209/release`, which is not
served) must hold exactly one release and one app. To check another root, set the environment
variable PUBAPP_RELEASE_ROOT before starting the kernel.

Display rules (owner, 2026-12-09 and 2026-12-10)
------------------------------------------------
* "Subject", never "donor", in titles, axes, legends and table headers. Data columns keep
  their names (`donor_status`, `Donor Status`); `display()` below relabels them.
* Only established cell types (`ESTABLISHED_TYPES`, from the app's config/v33_cell_labels.json);
  catch-all labels are dropped from cell-type displays and comparisons.
* Object densities: intra + peri only (`DENSITY_REGION`); structure objects CD34, CD31, PDPN
  and ColIV only (`STRUCTURE_LAYERS`).
* Object size is the area in µm² (`object_area_um2()`), not the diameter.
* Subject status colours: the app's Bright palette (`STATUS_COLOR`).
"""
from __future__ import annotations

import json
import os
import re
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

OUTPUT = Path('/data/panc_CODEX/Islet-Explorer/output')
PRODUCTION_ROOT = OUTPUT / 'v33_generation9_release_20261209/release'
RELEASE_ROOT = Path(os.environ.get('PUBAPP_RELEASE_ROOT', PRODUCTION_ROOT))


def _one(pattern: str) -> Path:
    found = sorted(RELEASE_ROOT.glob(pattern))
    if len(found) != 1:
        raise RuntimeError(f'{RELEASE_ROOT}: expected one {pattern}, found {[f.name for f in found]}')
    return found[0]


_ACTIVATED = RELEASE_ROOT / 'production_activated.json'
ACTIVATION = json.loads(_ACTIVATED.read_text()) if _ACTIVATED.exists() else None
if ACTIVATION:
    RELEASE_DIR = _one(f"split/releases/*-{ACTIVATION['data_id'].rsplit('-', 1)[-1]}")
    APP_DIR = _one(f"split/apps/app-{ACTIVATION['app_commit'][:12]}")
else:
    RELEASE_DIR, APP_DIR = _one('split/releases/*'), _one('split/apps/*')
DATA = RELEASE_DIR / 'data'
_APP_CANDIDATES = (APP_DIR / 'pubapp', APP_DIR / 'app' / 'shiny_app')
_APP_MATCHES = tuple(path for path in _APP_CANDIDATES if (path / 'app.R').is_file())
if len(_APP_MATCHES) != 1:
    raise RuntimeError(f'{APP_DIR}: expected one app tree, found {list(_APP_MATCHES)}')
APP = _APP_MATCHES[0]
APP_COMMIT = json.loads((APP_DIR / 'app.json').read_text())['git_commit']
# What production serves, from the activation record (None for a root that was never activated).
SERVED_RELEASE = ACTIVATION['release'] if ACTIVATION else None
SERVED_APP_COMMIT = APP_COMMIT[:7]
SERVED_DATA_ID = RELEASE_DIR.name.rsplit('-', 1)[-1]

# ---- style (app DONOR_COLORS_BRIGHT, the default "Bright" palette) --------------------------
plt.rcParams.update({
    'figure.dpi': 110, 'savefig.dpi': 150, 'font.size': 10, 'axes.titlesize': 11,
    'axes.spines.top': False, 'axes.spines.right': False, 'axes.grid': True,
    'grid.color': '#e6e6e6', 'grid.linewidth': 0.6, 'axes.axisbelow': True,
    'legend.frameon': False,
})
STATUSES = ('ND', 'Aab+', 'T1D')
STATUS_COLOR = {'ND': '#3366CC', 'Aab+': '#FF6600', 'T1D': '#109618'}
STATUS_MARKER = {'ND': 'o', 'Aab+': 's', 'T1D': '^'}
INK, MUTED, REF_COLOR = '#222222', '#9a9a9a', '#7B3294'
PIXEL_SIZE_UM = 0.3774

# ---- cell labels (owner, 2026-12-08 and 2026-12-10) ------------------------------------------
# Established cell types: the terminal labels of the app's config/v33_cell_labels.json
# ("terminal_to_native"). There is no Vascular class. Every other label is a catch-all (a broad
# lineage without a subtype, a typing disposition, a QC exclusion or a retired label) and is left
# out of cell-type displays and comparisons; the app shows such cells as "Unclassified".
_CELL_LABELS = json.loads((APP / 'config' / 'v33_cell_labels.json').read_text())
ESTABLISHED_TYPES = tuple(_CELL_LABELS['terminal_to_native'])
# Sums of established types that the app offers as selections.
AGGREGATE_LABELS = ('All endocrine cells', 'All T cells', 'All macrophages')
CATCH_ALL_LABELS = tuple(dict.fromkeys(
    [b for b in _CELL_LABELS['broad_only_to_native'] if b not in ESTABLISHED_TYPES]
    + _CELL_LABELS['dispositions'] + _CELL_LABELS['native_qc'] + _CELL_LABELS['retired_compartment_labels']
    + ['Unclassified', 'Doublet suspected', 'Other', 'Tissue', 'T cell', 'Macrophage',
       'Hematopoietic CD45+', 'Hematopoietic CD45-']))
NOT_A_CLASS = ('Vascular',)


def is_established(labels) -> np.ndarray:
    """True for an established cell type or an app aggregate of established types."""
    return pd.Series(labels, dtype='object').isin(ESTABLISHED_TYPES + AGGREGATE_LABELS).to_numpy()


def unclassified_display(labels) -> pd.Series:
    """The app's display of a label: established types unchanged, every other label "Unclassified"."""
    s = pd.Series(labels, dtype='object')
    return s.where(is_established(s), 'Unclassified')


def label_of(col: str) -> str:
    """The cell label of a stored measure column (prop_X, peri_prop_X, combined_prop_X ...)."""
    for pre in ('combined_prop_', 'peri_prop_', 'prop_'):
        if col.startswith(pre):
            return col[len(pre):]
    return col


# "ENDOCRINE IN PERI IS NOT A CELL TYPE, IT IS A SEPARATE MEASURE OF PROXIMITY TO OTHER ENDOCRINE OBJECTS".
# Endocrine cells in an object's peri band (0-20 um) belong to neighbouring endocrine objects. Peri
# cell-type compositions here leave them out of numerator and denominator, and show their share of the
# peri cells separately as a proximity measure.
ENDOCRINE_TYPES = ('Beta cell', 'Alpha cell', 'Delta cell', 'CHGA+ hormone-negative')
ENDOCRINE_LABELS = ENDOCRINE_TYPES + ('Endocrine',)   # 'Endocrine': endocrine cells of undetermined subtype
PERI_ENDOCRINE_TITLE = 'peri endocrine cells (% of peri cells): proximity to other endocrine objects, not a cell type'

# ---- structure objects and regions (owner, 2026-12-10) ------------------------------------------
# The structure objects are CD34, CD31, PDPN and ColIV. Their layer (class) names in geometry/<case>.gpkg,
# spatial/microenvironment/targets.parquet and the app (R/microenvironment.R MICROENVIRONMENT_TARGETS;
# data/generation/uniform/qupath/native_structure_hierarchy.groovy;
# data/generation/uniform/native_structure_objects.py):
STRUCTURE_LAYERS = {'CD34': 'CD34 sensitive', 'CD31': 'Capillary', 'PDPN': 'Lymphatic', 'ColIV': 'Collagen IV'}
STRUCTURE_CLASSES = tuple(STRUCTURE_LAYERS.values())
# Object densities are shown for intra + peri only: the object and its 0-20 um band together, the one
# region the app serves (R/microenvironment.R MICROENVIRONMENT_SERVED_REGIONS = "islet_union").
DENSITY_REGION = 'islet_union'
DENSITY_REGION_LABEL = 'intra + peri (0–20 µm)'


# ---- object size: the area ---------------------------------------------------------------------
def object_area_um2(diam_um):
    """Object area in µm² from the stored equivalent diameter: pi (d/2)^2 (app R/plot_types.R)."""
    return np.pi * (np.asarray(diam_um, dtype=float) / 2) ** 2


AREA_LABEL = 'object area (µm²)'
PLOT_AREA_BIN_DEFAULT = 1000   # app R/plot_types.R


# ---- subject wording -------------------------------------------------------------------------------
# File and function names keep their spelling (donor_metadata.csv, endocrine_objects_by_donor.csv, ...).
_NAME_TOKEN = re.compile(r'[\w./-]*donor[\w./-]*\.(?:csv|parquet|json|h5ad|gpkg|R|py)\b|\bdonor_metadata\b|\w*donor\w*\(\)')


def subject_text(text: str) -> str:
    """'donor' -> 'subject' in a display string (column, index or axis name, check text).
    File and function names are left as they are."""
    s, held = str(text), []

    def hold(m):
        held.append(m.group(0))
        return f'\0{len(held) - 1}\0'
    s = _NAME_TOKEN.sub(hold, s)
    s = s.replace('Donors', 'Subjects').replace('donors', 'subjects').replace('Donor', 'Subject').replace('donor', 'subject')
    for i, v in enumerate(held):
        s = s.replace(f'\0{i}\0', v)
    return s


def _subject_names(index: pd.Index) -> pd.Index:
    names = [subject_text(n) if isinstance(n, str) else n for n in index.names]
    return index.set_names(names) if index.nlevels > 1 else index.rename(names[0])


def subject_view(obj):
    """A copy of a table whose column and index names say 'subject' where the data say 'donor'."""
    if isinstance(obj, pd.Series):
        obj = obj.copy()
        if isinstance(obj.name, str):
            obj.name = subject_text(obj.name)
        obj.index = _subject_names(obj.index)
        return obj
    if isinstance(obj, pd.DataFrame):
        obj = obj.copy()
        if isinstance(obj.columns, pd.MultiIndex):
            obj.columns = pd.MultiIndex.from_tuples(
                [tuple(subject_text(v) if isinstance(v, str) else v for v in c) for c in obj.columns],
                names=obj.columns.names)
        else:
            obj.columns = [subject_text(c) if isinstance(c, str) else c for c in obj.columns]
        obj.columns = _subject_names(obj.columns)
        obj.index = _subject_names(obj.index)
        return obj
    return obj


def display(*objs, **kw):
    """IPython display, with tables relabelled 'donor' -> 'subject' (owner rule) first."""
    from IPython.display import display as _display
    _display(*[subject_view(o) for o in objs], **kw)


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
    """Record one check and print it as PASS or FAIL (its name in subject wording)."""
    step, name, value = subject_text(step), subject_text(name), _plain(value)
    passed = bool(passed)
    CHECKS.append(dict(step=step, check=name, value=value, passed=passed))
    print(f"[{'PASS' if passed else 'FAIL'}] {step}: {name} = {value}")
    return passed


def note(step: str, name: str, value) -> None:
    """Record a measurement that has no pass/fail criterion (reported, not judged)."""
    step, name, value = subject_text(step), subject_text(name), _plain(value)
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
    """The served subject table (file name donor_metadata.csv)."""
    return pd.read_csv(DATA / 'donor_metadata.csv')


def status_order(df: pd.DataFrame, status_col: str, donor_col: str) -> list:
    """Subjects ordered ND, Aab+, T1D, then by id (the app's subject order)."""
    per = df.groupby(donor_col)[status_col].first()
    return sorted(per.index, key=lambda d: (STATUSES.index(per[d]) if per[d] in STATUSES else 9, str(d)))


def data_id() -> str:
    """Short id of the data: the release directory's trailing hash (bd4db94dec53 by default)."""
    return RELEASE_DIR.name.rsplit('-', 1)[-1]


def app_reference(tab: str, rerun: bool = False) -> Path:
    """Directory of the values the app's own R code computes for `tab` on this data root.

    app_reference/export_<tab>.R sources the app's R/ files and runs the tab's server under
    shiny::testServer, then writes the plotted tables as CSV. The export runs once per data
    root (about a minute) and is reused afterwards; pass rerun=True to refresh it. The exports
    are written under app_reference/out/<data id>/<tab>/ (not tracked by git).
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
    """Bars of one quantity per subject, coloured by subject status, in the order of `values`."""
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
