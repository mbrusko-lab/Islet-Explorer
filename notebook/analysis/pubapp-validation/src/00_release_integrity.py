# %% [markdown]
# # 00 · Served release: files, manifest and cross-table agreement
#
# Every other notebook in this folder reads the files checked here. This notebook confirms
# that those files are the ones the release lists, and that the tables agree with each other
# on subjects, objects and cells before any plot is recomputed.
#
# 1. Release identity (release.env, manifest.json, uniform_release.json) and the app tree
#    production serves (app.json, the app's MANIFEST.sha256, production_activated.json).
# 2. sha256 of every served non-image file against `MANIFEST.sha256`. The 20 OME-TIFF image
#    stacks (about 145 GB) are checked for presence and size; set `HASH_IMAGES = True` to hash
#    them too (slow).
# 3. Each manifest artifact: bytes, sha256, row count, columns, tree file counts, geometry
#    feature counts.
# 4. Cross-table agreement: subjects, disease states, endocrine objects and cells; the cell
#    labels, split into established cell types and the catch-all labels left out of cell-type
#    displays.
#
# The notebook reports measurements only.

# %%
# ---- configuration -------------------------------------------------------------------------
import sys; sys.path.insert(0, '.')
from pubapp_common import *            # RELEASE_ROOT, DATA, APP, check(), note(), colors, loaders
HASH_IMAGES = False
print('release root:', RELEASE_ROOT)
print('data root:', DATA)
print('app tree:', APP)

# %% [markdown]
# ## 1. Release identity

# %%
env = dict(line.split('=', 1) for line in (RELEASE_DIR / 'release.env').read_text().split()
           if '=' in line)
man = release_manifest()
uni = json.loads((DATA / 'uniform_release.json').read_text())
print(json.dumps(env, indent=1))
print({k: man[k] for k in ('schema_version', 'created_at_utc', 'builder', 'git_commit',
                           'git_dirty', 'expected_images')})
print({subject_text(k): uni.get(k) for k in ('status', 'review_schema', 'donors', 'objects')})
check('identity', 'release.env DATA_SCHEMA equals manifest schema_version',
      (env.get('DATA_SCHEMA'), man['schema_version']), env.get('DATA_SCHEMA') == man['schema_version'] == '5')
check('identity', 'release.env GIT_COMMIT equals manifest git_commit', env.get('GIT_COMMIT', '')[:12],
      env.get('GIT_COMMIT') == man['git_commit'])
check('identity', 'manifest built from a clean tree', f"git_dirty={man['git_dirty']}", man['git_dirty'] is False)
note('identity', 'uniform release status', uni.get('status'))

# The notebooks target what the production PubApp serves. The app's own R code (run by the
# app_reference exporters) is the app tree of the release root: its app.json names the commit and its
# MANIFEST.sha256 lists every app file; production_activated.json records the commit and the sha256 of
# that manifest for the release production serves.
app_json = json.loads((APP_DIR / 'app.json').read_text())
app_listed = [line.split(maxsplit=1) for line in (APP_DIR / 'MANIFEST.sha256').read_text().splitlines() if line.strip()]
app_bad = [rel for sha, rel in app_listed if file_hash(APP_DIR / rel) != sha]
note('identity', 'release root', str(RELEASE_ROOT))
note('identity', 'production PubApp release (production_activated.json)', SERVED_RELEASE)
check('identity', 'every app file listed in the app MANIFEST.sha256 matches (no local edits)',
      f'{len(app_listed) - len(app_bad)} of {len(app_listed)}', not app_bad)
if ACTIVATION:
    check('identity', 'app.json git_commit = the activated app commit',
          f"{app_json['git_commit'][:7]} vs {ACTIVATION['app_commit'][:7]}", app_json['git_commit'] == ACTIVATION['app_commit'])
    check('identity', 'app MANIFEST.sha256 = the activated app manifest (sha256)',
          file_hash(APP_DIR / 'MANIFEST.sha256')[:12], file_hash(APP_DIR / 'MANIFEST.sha256') == ACTIVATION['app_manifest_sha256'])
    # The data id's trailing hash is the first 12 hex of the sha256 of the release's manifest.json
    # (seal_local.py / build_runtime.py in the release root); recomputed here from the served file.
    check('identity', 'activated data id = sha256 of the served manifest.json (first 12 hex)',
          f"{file_hash(DATA / 'manifest.json')[:12]} vs {ACTIVATION['data_id']}",
          ACTIVATION['data_id'].rsplit('-', 1)[-1] == file_hash(DATA / 'manifest.json')[:12])
    note('identity', 'rollback release', ACTIVATION.get('rollback_release'))
else:
    note('identity', 'release root has no production_activated.json (not the served release)', RELEASE_ROOT.name)

# %% [markdown]
# ## 2. Served files against MANIFEST.sha256
#
# Each line of `MANIFEST.sha256` names one served file. The figure shows bytes per file
# group and how many files in each group match.

# %%
listed = release_sha256_list()
listed['group'] = listed.path.str.split('/').str[1]
listed['is_image'] = listed.path.str.startswith('data/images/')
on_disk = {str(p.relative_to(RELEASE_DIR)) for p in DATA.rglob('*') if p.is_file()}
on_disk |= {'release.env'} if (RELEASE_DIR / 'release.env').exists() else set()
check('files', 'every listed file exists', int(listed.path.isin(on_disk).sum()),
      listed.path.isin(on_disk).all())
unlisted = sorted(on_disk - set(listed.path) - {'release.env', 'data/manifest.json'})
check('files', 'no served file is missing from the list', len(unlisted), len(unlisted) == 0)

import time
t0 = time.time()
rows = []
for r in listed.itertuples():
    path = RELEASE_DIR / r.path
    size = path.stat().st_size
    if r.is_image and not HASH_IMAGES:
        ok = None
    else:
        ok = file_hash(path) == r.sha256
    rows.append(dict(path=r.path, group=r.group, bytes=size, match=ok))
hashed = pd.DataFrame(rows)
print(f'hashed {hashed.match.notna().sum()} files in {time.time() - t0:.0f} s')
bad = hashed[hashed.match.eq(False)]
check('files', 'sha256 matches for every hashed file', f'{hashed.match.eq(True).sum()} of {hashed.match.notna().sum()}',
      bad.empty)
if not bad.empty:
    display(bad)

grp = hashed.groupby('group').agg(files=('path', 'size'), bytes=('bytes', 'sum'),
                                  matched=('match', lambda s: int(s.eq(True).sum())),
                                  hashed=('match', lambda s: int(s.notna().sum())))
fig, axes = plt.subplots(1, 2, figsize=(13, 4.2))
y = np.arange(len(grp))
axes[0].barh(y, grp.bytes, color=INK)
axes[0].set(xscale='log', yticks=y, yticklabels=grp.index, xlabel='bytes (log)', title='served bytes by group')
axes[1].barh(y, grp.files, color='#dddddd', label='files listed')
axes[1].barh(y, grp.matched, color='#1a9850', label='sha256 matched')
axes[1].set(xscale='log', yticks=y, yticklabels=grp.index, xlabel='files (log)',
            title='files per group, hashed and matched')
axes[1].legend(loc='lower right')
for ax in axes:
    ax.invert_yaxis()
plt.tight_layout(); plt.show()
grp

# %% [markdown]
# ## 3. Manifest artifacts
#
# `manifest.json` lists each artifact the app verifies at startup with its bytes, sha256 and,
# for tables, its row count and columns. Trees list a file count.

# %%
import pyarrow.parquet as pq
art_rows = []
for name, a in man['artifacts'].items():
    p = DATA / a['relative_path']
    row = dict(artifact=name, type=a['type'], path=a['relative_path'])
    if a['type'] == 'file':
        row['bytes_ok'] = p.stat().st_size == a['bytes']
        row['sha_ok'] = file_hash(p) == a['sha256']
        if 'row_count' in a or 'columns' in a:
            if p.suffix == '.parquet':
                meta = pq.read_metadata(p)
                n, cols = meta.num_rows, pq.read_schema(p).names
            else:
                t = pd.read_csv(p, low_memory=False)
                n, cols = len(t), list(t.columns)
            row['rows_ok'] = ('row_count' not in a) or n == a['row_count']
            row['cols_ok'] = ('columns' not in a) or list(cols) == list(a['columns'])
            row['rows'] = n
    else:
        files = [f for f in p.rglob('*') if f.is_file()]
        row['files_ok'] = len(files) == a['file_count']
        row['bytes_ok'] = sum(f.stat().st_size for f in files) == a['bytes']
        row['rows'] = len(files)
    art_rows.append(row)
arts = pd.DataFrame(art_rows)
flag_cols = [c for c in ('bytes_ok', 'sha_ok', 'rows_ok', 'cols_ok', 'files_ok') if c in arts]
for c in flag_cols:
    vals = arts[c].dropna()
    check('manifest', f'{c} for every artifact that declares it', f'{int(vals.sum())} of {len(vals)}', vals.all())

fig, ax = plt.subplots(figsize=(7, .3 * len(arts) + 1))
M = arts[flag_cols].map(lambda v: np.nan if pd.isna(v) else float(v)).to_numpy()
ax.imshow(np.ma.masked_invalid(M), cmap=plt.matplotlib.colors.ListedColormap(['#b2182b', '#1a9850']),
          vmin=0, vmax=1, aspect='auto')
ax.set(xticks=range(len(flag_cols)), xticklabels=flag_cols, yticks=range(len(arts)), yticklabels=arts.artifact,
       title='manifest artifact checks (green pass, red fail, blank not declared)')
ax.grid(False); plt.show()

# geometry feature counts declared per subject
import pyogrio
geo = man['artifacts']['geometry']['feature_counts']
got = {p.stem: pyogrio.read_info(p)['features'] for p in sorted((DATA / 'geometry').glob('*.gpkg'))}
check('manifest', 'geometry feature count per subject equals the manifest',
      sum(got.values()), got == {k: int(v) for k, v in geo.items()})
arts

# %% [markdown]
# ## 4. Cross-table agreement
#
# The app reads subjects, objects and cells from several tables. They must describe the same
# 20 subjects (the count in uniform_release.json), the same disease state per subject, the same
# islets and clusters (the object count in uniform_release.json) and the same cells (the manifest's
# cell_distance row count). Subject HDL078 (case 78) is excluded from the app and all analysis.

# %%
comp = read_parquet('summary/islets.parquet')
core_area = read_parquet('summary/core_area.parquet')
lookup = pd.read_csv(DATA / 'islet_spatial_lookup.csv')
by_donor = pd.read_csv(DATA / 'endocrine_objects_by_donor.csv')
meta = donor_metadata()
cell_files = sorted((DATA / 'cells').glob('*.csv'))
import duckdb
con = duckdb.connect()
cd = con.execute(f"select case_id, donor_status, count(*) n from read_parquet('{DATA}/spatial/cell_distance.parquet') group by 1,2").df()
tis = con.execute(f"select case_id, count(*) n from read_parquet('{DATA}/spatial/tissue/*/*.parquet', hive_partitioning=1) group by 1").df()

def ids(series):
    return {str(int(x)) if str(x).isdigit() else str(x) for x in series}

donor_sets = {
    'islets.parquet': ids(comp['Case ID']), 'core_area.parquet': ids(core_area['Case ID']),
    'islet_spatial_lookup.csv': ids(lookup.case_id), 'endocrine_objects_by_donor.csv': ids(by_donor.case_id),
    'donor_metadata.csv': ids(meta.case_id), 'cell_distance.parquet': ids(cd.case_id),
    'spatial/tissue': ids(tis.case_id), 'cells/*.csv': {f.name.split('_')[0] for f in cell_files},
}
all_donors = sorted(set().union(*donor_sets.values()), key=lambda d: int(d))
pres = pd.DataFrame({k: [d in v for d in all_donors] for k, v in donor_sets.items()}, index=all_donors)
fig, ax = plt.subplots(figsize=(10, 3.2))
ax.imshow(pres.T.astype(float), cmap=plt.matplotlib.colors.ListedColormap(['#b2182b', '#1a9850']), vmin=0, vmax=1, aspect='auto')
ax.set(xticks=range(len(all_donors)), xticklabels=all_donors, yticks=range(pres.shape[1]), yticklabels=pres.columns,
       title='subject present in each served table (green)')
plt.setp(ax.get_xticklabels(), rotation=90); ax.grid(False); plt.show()
check('cross-table', f"every table holds the same {uni['donors']} subjects", len(all_donors),
      pres.all().all() and len(all_donors) == uni['donors'])
check('cross-table', 'excluded subject 78 absent everywhere', 'absent' if '78' not in all_donors else 'PRESENT', '78' not in all_donors)

# disease state per subject in each table that carries one
status_tables = {
    'islets.parquet': comp.groupby('Case ID')['Donor Status'].agg(set),
    'core_area.parquet': core_area.groupby('Case ID')['Donor Status'].agg(set),
    'endocrine_objects_by_donor.csv': by_donor.groupby('case_id').donor_status.agg(set),
    'cell_distance.parquet': cd.groupby('case_id').donor_status.agg(set),
}
st = pd.DataFrame({k: {str(i): (sorted(v)[0] if len(v) == 1 else 'MIXED') for i, v in s.items()}
                   for k, s in status_tables.items()})
check('cross-table', 'one disease state per subject, identical across tables',
      st.iloc[:, 0].value_counts().to_dict(), (st.nunique(axis=1) == 1).all() and not st.isin(['MIXED']).any().any())
meta_status = meta.set_index(meta.case_id.astype(str)).donor_type.map(
    {'No Diabetes': 'ND', 'Autoantibody Positive': 'Aab+', 'Type 1 Diabetes': 'T1D'})
STATUS_OF = st.iloc[:, 0].to_dict()
check('cross-table', 'subject metadata (donor_metadata.csv) type maps to the same state', meta_status.value_counts().to_dict(),
      meta_status.notna().all() and meta_status.to_dict() == STATUS_OF)
DONOR_ORDER = sorted(STATUS_OF, key=lambda d: (STATUSES.index(STATUS_OF[d]), int(d)))
pd.Series(STATUS_OF).value_counts()

# %% [markdown]
# ### Endocrine objects
#
# `islets.parquet`, `core_area.parquet`, `islet_spatial_lookup.csv` and the per-object cell
# files `cells/*.csv` each hold one row or file per endocrine object. The figure compares
# per-subject object counts by class across sources, and `endocrine_objects_by_donor.csv`
# (the per-subject census shown on the Plot tab's object-count card; singles are counted there
# and not served as objects).

# %%
key = lambda df, c, k: set(df[c].astype(str) + '|' + df[k].astype(str))
k_comp = key(comp, 'Case ID', 'islet_key'); k_area = key(core_area, 'Case ID', 'islet_key')
k_look = key(lookup, 'case_id', 'islet_key')
k_cells = {f.stem.split('_', 1)[0] + '|' + f.stem.split('_', 1)[1] for f in cell_files}
check('objects', 'islets.parquet rows = uniform_release objects = manifest row count', len(comp),
      len(comp) == len(k_comp) == uni['objects'] == man['artifacts']['comp']['row_count'])
check('objects', 'same object keys in islets, core_area, lookup and cells/*.csv', len(k_comp),
      k_comp == k_area == k_look == k_cells)
check('objects', 'object class agrees between islets.parquet and the lookup', 'all objects',
      comp.assign(k=comp['Case ID'].astype(str) + '|' + comp.islet_key).set_index('k').object_class.sort_index().equals(
          lookup.assign(k=lookup.case_id.astype(str) + '|' + lookup.islet_key).set_index('k').object_class.sort_index()))
note('objects', 'object classes in islets.parquet', comp.object_class.value_counts().to_dict())

cls = comp.assign(d=comp['Case ID'].astype(str)).pivot_table(index='d', columns='object_class', values='islet_key',
                                                            aggfunc='size', fill_value=0).reindex(DONOR_ORDER)
census = by_donor.assign(d=by_donor.case_id.astype(str)).set_index('d').reindex(DONOR_ORDER)
fig, axes = plt.subplots(1, 2, figsize=(14, 4))
x = np.arange(len(DONOR_ORDER)); bottom = np.zeros(len(x))
palette = ['#4477AA', '#EE6677', '#228833', '#CCBB44', '#66CCEE', '#AA3377']
for c, col in zip(cls.columns, palette):
    axes[0].bar(x, cls[c], bottom=bottom, label=c, color=col); bottom += cls[c].to_numpy()
axes[0].set(xticks=x, title='objects per subject in islets.parquet, by object_class', ylabel='objects')
axes[0].set_xticklabels(DONOR_ORDER, rotation=90); axes[0].legend(fontsize=8)
for lab, col in (('islets', '#4477AA'), ('clusters', '#EE6677'), ('singles', '#228833')):
    axes[1].plot(x, census[lab], 'o-', label=f'{lab} (census)', color=col)
axes[1].set(xticks=x, title='endocrine_objects_by_donor.csv census', ylabel='objects')
axes[1].set_xticklabels(DONOR_ORDER, rotation=90); axes[1].legend(fontsize=8)
for ax in axes:
    for xi, d in enumerate(DONOR_ORDER):
        ax.get_xticklabels()[xi].set_color(STATUS_COLOR[STATUS_OF[d]])
plt.tight_layout(); plt.show()

name_map = {'Islet': 'islets', 'EndocrineIslet': 'islets', 'Cluster': 'clusters', 'EndocrineCluster': 'clusters',
            'Single': 'singles', 'EndocrineSingle': 'singles'}
cls_std = cls.rename(columns=name_map).T.groupby(level=0).sum().T
for lab in ('islets', 'clusters', 'singles'):
    if lab in cls_std:
        diff = (cls_std[lab] - census[lab]).abs()
        check('objects', f'{lab} per subject: islets.parquet equals the census', int(diff.sum()), diff.sum() == 0)
    else:
        note('objects', f'{lab}: not present in islets.parquet; census total', int(census[lab].sum()))
pd.concat({'islets.parquet': cls_std, 'census': census[['islets', 'clusters', 'singles']]}, axis=1)

# %% [markdown]
# ### Cells
#
# `spatial/cell_distance.parquet` and the per-subject tissue tables `spatial/tissue` each hold
# one row per cell. The per-object cell files hold the cells inside and around each object.
#
# Cell labels: the established cell types are the terminal labels of the app's
# `config/v33_cell_labels.json` (`ESTABLISHED_TYPES`). Every other served label is a catch-all
# (a lineage without a subtype, a typing disposition): the app shows those cells as
# "Unclassified", and these notebooks leave them out of cell-type displays and comparisons.
# There is no Vascular class.

# %%
cd_n = cd.assign(d=cd.case_id.astype(str)).groupby('d').n.sum().reindex(DONOR_ORDER)
tis_n = tis.assign(d=tis.case_id.astype(str)).groupby('d').n.sum().reindex(DONOR_ORDER)
check('cells', 'cell_distance rows equal the manifest', int(cd_n.sum()),
      cd_n.sum() == man['artifacts']['cell_distance']['row_count'])
check('cells', 'tissue rows equal cell_distance rows per subject', int(tis_n.sum()), (cd_n == tis_n).all())
uuid_dup = con.execute(f"select count(*) - count(distinct cell_uuid) from read_parquet('{DATA}/spatial/cell_distance.parquet')").fetchone()[0]
check('cells', 'cell_uuid unique in cell_distance', uuid_dup, uuid_dup == 0)
same = con.execute(f"""select count(*) from read_parquet('{DATA}/spatial/cell_distance.parquet') a
    join read_parquet('{DATA}/spatial/tissue/*/*.parquet', hive_partitioning=1) b using (cell_uuid)""").fetchone()[0]
check('cells', 'cell_uuid sets of cell_distance and tissue coincide', same, same == cd_n.sum())
fig, ax = plt.subplots(figsize=(12, 3.6))
ax.bar(np.arange(len(DONOR_ORDER)), cd_n / 1e3, color=[STATUS_COLOR[STATUS_OF[d]] for d in DONOR_ORDER])
ax.set(xticks=range(len(DONOR_ORDER)), ylabel='cells (thousands)', title='cells per subject (cell_distance = tissue)')
ax.set_xticklabels(DONOR_ORDER, rotation=90); plt.show()

# phenotype labels: served labels are exactly the release's label set
labels = con.execute(f"select phenotype, count(*) n from read_parquet('{DATA}/spatial/cell_distance.parquet') group by 1 order by 2 desc").df()
check('cells', 'every served phenotype label is in uniform_release labels', sorted(set(labels.phenotype) - set(uni['labels'])),
      set(labels.phenotype) <= set(uni['labels']))
# Labels that are not cell classes (see NOT_A_CLASS in pubapp_common.py): every cell carrying one must be
# a subtype-undetermined fallback, and the app must count the label as unclassified.
nc = con.execute(f"""select phenotype, subtype_status, count(*) n from read_parquet('{DATA}/spatial/cell_distance.parquet')
                     where phenotype in {tuple(NOT_A_CLASS) + ('',)} group by 1, 2""").df()
display(nc)
check('labels', f'cells labelled {", ".join(NOT_A_CLASS)} are all subtype-undetermined fallbacks (no such class is assigned)',
      nc.groupby('subtype_status').n.sum().to_dict(), (nc.subtype_status == 'undetermined').all())
labels['established'] = is_established(labels.phenotype)
catch = labels[~labels.established]
check('labels', 'every served label is an established cell type or a known catch-all label',
      sorted(set(catch.phenotype) - set(CATCH_ALL_LABELS)), set(catch.phenotype) <= set(CATCH_ALL_LABELS))
for tab, f in (('plot_types', 'types_label_rules.csv'), ('spatial', 'sp_label_rules.csv')):
    r = pd.read_csv(app_reference(tab) / f)
    r = r.set_index('phenotype')
    flag = r.unclassified if 'unclassified' in r else (r.collapsed == 'Unclassified')
    flag = flag.reindex(list(catch.phenotype))
    check('labels', f'app counts every catch-all label as unclassified ({f})', flag.to_dict(), bool(flag.fillna(False).all()))
    want = [l for l in labels.phenotype if l in ESTABLISHED_TYPES]
    missing = sorted(set(want) - set(r.index))       # a label absent from the rule file fails, as above
    est = r.reindex(want)
    est_flag = (est.unclassified if 'unclassified' in est else (est.collapsed == 'Unclassified')).fillna(False).astype(bool)
    check('labels', f'app keeps every established cell type as its own label ({f})',
          {'counted as unclassified': sorted(est_flag[est_flag].index), 'missing from the rule file': missing},
          not missing and not est_flag.any())
note('labels', 'catch-all labels left out of cell-type displays: cells', catch.set_index('phenotype').n.to_dict())
note('labels', 'cells with a catch-all label (% of all cells)',
     f"{int(catch.n.sum()):,} ({100 * catch.n.sum() / labels.n.sum():.1f} %)")
est_labels = labels[labels.established]
fig, ax = plt.subplots(figsize=(10, 4.5))
ax.barh(est_labels.phenotype, est_labels.n, color=INK)
ax.set(xscale='log', xlabel='cells (log)', title='cells per established cell type')
ax.invert_yaxis(); plt.show()
est_labels

# %%
summarize_checks('00 release integrity')
