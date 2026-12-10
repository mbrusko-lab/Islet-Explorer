# %% [markdown]
# # 30 · Spatial tab: the tissue scatter
#
# The Spatial tab's tissue card draws every cell of one subject at its centroid: cells in an
# endocrine object (intra) or its 0–20 µm band (peri) in colour, the rest of the tissue in grey.
# Its subtitle counts "foreground" and "background" cells. The cells come from
# `spatial/tissue/case_id=<id>/*.parquet`.
#
# What the app does to those cells, in order (`load_donor_tissue()`, `donor_cells()`,
# `spatial_tissue_scatter_plot()`):
#
# 1. **loader** – `phenotype_filter_rows()` drops cells whose label is retired or a catch-all
#    (the labels the app shows as "Unclassified"); only the established cell types remain;
# 2. **object keys** – intra/peri cells are kept only when their object is one of the served
#    objects; tissue cells are always kept;
# 3. **label projection** – `phenotype_collapse(label, "LGALS3")` (macrophages split by Gal3);
# 4. **cell-type filter** – only the checked cell types are drawn (default: every listed type
#    except `PHENO_HIDE_DEFAULT` = Acinar, Ductal, Endocrine, T cell, Unknown);
# 5. **layers** – Show cells *All* or *Intra + peri (0–20 µm)*: foreground = intra + peri,
#    background = tissue; *Intra Only*: foreground = intra, background = everything else;
# 6. **Colour by Leiden** – the cell-type filter is not applied; each intra/peri cell takes its
#    object's Leiden cluster at the selected resolution ("No Leiden assignment" when the object
#    has none), tissue cells are "Tissue".
#
# App reference: `export_spatial.R` (every subject, default inputs). Each step is recomputed here
# from the parquet files and compared. Table columns keep the stored region name `core` for intra.

# %%
import sys; sys.path.insert(0, '.')
from pubapp_common import *
import duckdb, re
REF = app_reference('spatial')
rules = pd.read_csv(REF / 'sp_label_rules.csv')
summ = pd.read_csv(REF / 'sp_tissue_summary.csv', dtype={'case_id': str}).set_index('case_id')
app_counts = pd.read_csv(REF / 'sp_tissue_counts.csv', dtype={'case_id': str})
app_leiden = pd.read_csv(REF / 'sp_tissue_leiden_counts.csv', dtype={'case_id': str, 'cluster': str})
default_filter = pd.read_csv(REF / 'sp_tissue_default_filter.csv')
leiden_col = pd.read_csv(REF / 'sp_leiden_columns.csv').query('default').leiden_columns.iloc[0]
comp = read_parquet('summary/islets.parquet'); comp['case_id'] = comp['Case ID'].astype(str)
TIS = f"'{DATA}/spatial/tissue/*/*.parquet'"
CD = f"'{DATA}/spatial/cell_distance.parquet'"
cells = duckdb.sql(f"""select cast(case_id as varchar) case_id, cell_uuid, X_centroid x, Y_centroid y, phenotype,
                       cell_region, islet_name from {TIS}""").df()
print(f'{len(cells):,} cells in the tissue parquet; subjects {cells.case_id.nunique()}; default Leiden column {leiden_col}')
display(rules)

# %% [markdown]
# ## 1. The tissue parquet is the same cell set as the cell-distance table
#
# Both files describe every analysed cell. Same cells (by `cell_uuid`), same subject, same region.

# %%
cmp = duckdb.sql(f"""select count(*) as n, count(c.cell_uuid) as matched,
                        sum((cast(t.case_id as varchar) = c.case_id)::int) as same_subject,
                        sum((t.cell_region = c.cell_region)::int) as same_region,
                        sum((t.phenotype = c.phenotype)::int) as same_label
                     from {TIS} t left join {CD} c using (cell_uuid)""").df().iloc[0]
n_cd = duckdb.sql(f'select count(*) from {CD}').fetchone()[0]
print(cmp.to_dict(), 'cell-distance rows', n_cd)
check('cells', 'tissue parquet cells = cell-distance cells (same uuids, one-to-one)', f'{int(cmp.n):,} vs {n_cd:,}',
      cmp.n == n_cd == cmp.matched)
check('cells', 'same subject, region and label in both', '', cmp.same_subject == cmp.same_region == cmp.same_label == cmp.n)
check('cells', 'one row per cell', cells.cell_uuid.is_unique, cells.cell_uuid.is_unique)
reg = cells.groupby(['case_id', 'cell_region']).size().unstack(fill_value=0)
display(reg.loc[status_order(comp, 'Donor Status', 'case_id')].assign(total=lambda d: d.sum(axis=1)).rename(columns={'core': 'intra'}))

# Intra and band cells are counted once here; the per-object totals count a band cell in every band it lies in.
obj = comp[comp.object_class.isin(['Islet', 'EndocrineCluster'])]
check('cells', 'intra cells in the parquet = Σ object intra totals', f"{reg.core.sum():,} vs {int(obj.total_cells_core.sum()):,}",
      reg.core.sum() == obj.total_cells_core.sum())
note('cells', 'peri cells: unique in the parquet / Σ object band totals (a cell in two bands counts twice there)',
     f"{reg.peri.sum():,} / {int(obj.total_cells_peri.sum()):,}")

# %% [markdown]
# ## 2. The loader drops the catch-all labels
#
# `phenotype_filter_rows()` keeps a cell only when its label is kept. The labels it drops are the
# catch-alls; the labels it keeps are the established cell types. The scatter therefore never draws
# the catch-all cells, in any colour or layer.

# %%
keeps = dict(zip(rules.phenotype, rules.loader_keeps))
cells['loaded'] = cells.phenotype.map(keeps).fillna(False).astype(bool)
note('loader', 'labels the loader drops', sorted(rules.loc[~rules.loader_keeps, 'phenotype']))
check('loader', 'labels the loader keeps are all established types',
      sorted(set(rules.loc[rules.loader_keeps, 'phenotype'][~is_established(rules.loc[rules.loader_keeps, 'phenotype'])])),
      is_established(rules.loc[rules.loader_keeps, 'phenotype']).all())
check('loader', 'labels the loader drops are all catch-alls', '',
      set(rules.loc[~rules.loader_keeps, 'phenotype']) <= set(CATCH_ALL_LABELS))
per = cells.groupby('case_id').agg(parquet=('loaded', 'size'), loaded=('loaded', 'sum'))
per['dropped'] = per.parquet - per.loaded
per['dropped %'] = 100 * per.dropped / per.parquet
check('loader', 'cells loaded per subject = the app', '', (per.loaded == summ.loaded.reindex(per.index)).all())
dr = cells[~cells.loaded].groupby(['cell_region', 'phenotype']).size().unstack(fill_value=0).rename(index={'core': 'intra'})
print('cells the loader drops (catch-all labels), by region and label'); display(dr)
note('loader', 'dropped cells, % of each subject (min–max)', f"{per['dropped %'].min():.1f}–{per['dropped %'].max():.1f}")

# %% [markdown]
# ## 3. Object keys and the label projection
#
# Intra/peri cells must belong to a served object (`islet_name` → `islet_key`, the prefix "Islet_Islet_"
# collapsed to "Islet_"). Labels are then projected (`phenotype_collapse`).

# %%
L = cells[cells.loaded].copy()
keys = obj.assign(k=obj.islet_key.astype(str).str.replace('^Islet_Islet_', 'Islet_', regex=True)).groupby('case_id').k.apply(set)
L['key'] = L.islet_name.astype(str).str.replace('^Islet_Islet_', 'Islet_', regex=True)
in_obj = [(k in keys.get(c, set())) for c, k in zip(L.case_id, L.key)]
L['kept'] = (L.cell_region == 'tissue') | (L.cell_region.isin(['core', 'peri']) & np.array(in_obj))
check('keys', 'every loaded intra/peri cell belongs to a served object', int((~L.kept).sum()), L.kept.all())
check('keys', 'cells after the object-key filter = the app', '',
      (L[L.kept].groupby('case_id').size() == summ.after_keys.reindex(per.index)).all())
L['label'] = L.phenotype.map(dict(zip(rules.phenotype, rules.collapsed)))
mine = L[L.kept].groupby(['case_id', 'cell_region', 'label']).size().rename('n').reset_index()
app = app_counts.rename(columns={'region': 'cell_region', 'phenotype': 'label', 'Freq': 'app'})
app = app[app.app > 0]
m = mine.merge(app, on=['case_id', 'cell_region', 'label'], how='outer').fillna(0)
check('keys', 'cells by subject × region × label = the app', f'{len(m)} rows; max |Δ| {int((m.n - m.app).abs().max())}',
      (m.n == m.app).all())

# %% [markdown]
# ## 4. Foreground and background
#
# The default cell-type filter checks every listed type except `PHENO_HIDE_DEFAULT`. None of those five
# names is a label on this release (the exocrine labels are "Acinar cell" and "Ductal cell"), so the default
# hides nothing. Foreground/background are recomputed for Show cells *All* and *Intra Only* and compared
# with the subtitle the app writes.

# %%
hide = ['Acinar', 'Ductal', 'Endocrine', 'T cell', 'Unknown']
check('filter', 'default filter = every listed cell type (the hide list matches none)',
      f"{int(default_filter.default_checked.sum())} of {len(default_filter)}", default_filter.default_checked.all())
note('filter', 'PHENO_HIDE_DEFAULT names present among the listed cell types', sorted(set(hide) & set(default_filter.phenotype)))
check('filter', 'every listed cell type is an established type', '', is_established(default_filter.phenotype).all())
shown = L[L.kept & L.label.isin(default_filter.phenotype[default_filter.default_checked])]
check('filter', 'every loaded cell is in the default filter', f'{len(shown):,} of {int(L.kept.sum()):,}', len(shown) == L.kept.sum())
parse = lambda s: tuple(int(v) for v in re.findall(r'(\d+) (?:fore|back)ground', s))
rows = []
for c, g in shown.groupby('case_id'):
    fa, ba = parse(summ.loc[c, 'subtitle_all']); fc, bc = parse(summ.loc[c, 'subtitle_core'])
    rows.append(dict(case_id=c, status=summ.loc[c, 'status'], fg_all=int(g.cell_region.isin(['core', 'peri']).sum()),
                     bg_all=int((g.cell_region == 'tissue').sum()), fg_core=int((g.cell_region == 'core').sum()),
                     bg_core=int((g.cell_region != 'core').sum()), app_fg_all=fa, app_bg_all=ba, app_fg_core=fc, app_bg_core=bc))
FB = pd.DataFrame(rows).set_index('case_id')
display(FB.rename(columns=lambda c: c.replace('_core', '_intra')))
check('layers', 'Show cells All: foreground / background = the app subtitle', '',
      ((FB.fg_all == FB.app_fg_all) & (FB.bg_all == FB.app_bg_all)).all())
check('layers', 'Show cells Intra Only: foreground / background = the app subtitle', '',
      ((FB.fg_core == FB.app_fg_core) & (FB.bg_core == FB.app_bg_core)).all())

# %% [markdown]
# ## 5. Colour by Leiden
#
# Each intra/peri cell takes its object's cluster at the default resolution; tissue cells are "Tissue".
# Counts per subject and cluster compared with the plotted layer.

# %%
lmap = {}
for c, g in comp.groupby('case_id'):
    lmap[c] = dict(zip(g.islet_key.astype(str).str.replace('^Islet_Islet_', 'Islet_', regex=True),
                       g[leiden_col].astype('string')))
K = L[L.kept & L.cell_region.isin(['core', 'peri'])].copy()
K['cluster'] = [lmap[c].get(k) for c, k in zip(K.case_id, K.key)]
K['cluster'] = K.cluster.astype(object).where(K.cluster.notna(), 'No Leiden assignment')
K['cluster'] = K.cluster.astype(str).str.replace(r'\.0$', '', regex=True)
mine = K.groupby(['case_id', 'cluster']).size().rename('n').reset_index()
app = app_leiden[app_leiden.Freq > 0].rename(columns={'Freq': 'app'})
m = mine.merge(app, on=['case_id', 'cluster'], how='outer').fillna(0)
check('leiden', 'intra/peri cells by subject × cluster = the plotted layer', f'max |Δ| {int((m.n - m.app).abs().max())}',
      (m.n == m.app).all())
na = K.groupby('case_id').cluster.apply(lambda s: (s == 'No Leiden assignment').mean() * 100)
note('leiden', 'intra/peri cells with no Leiden assignment, % per subject (min–max)', f'{na.min():.1f}–{na.max():.1f}')
ws = pd.read_csv(DATA / 'workbook_object_scores.csv', dtype={'case_id': str})
ws['k'] = ws.object_key.astype(str).str.replace('^Islet_Islet_', 'Islet_', regex=True)
nol = K[K.cluster == 'No Leiden assignment'].merge(ws[['case_id', 'k', 'reason', 'fitted']], left_on=['case_id', 'key'],
                                                   right_on=['case_id', 'k'], how='left')
print('intra/peri cells with no Leiden assignment, by the workbook\'s reason for their object')
display(nol.groupby(nol.reason.fillna('(object not in the workbook)')).agg(cells=('cell_uuid', 'size'),
        objects=('key', lambda s: len(set(zip(nol.loc[s.index, 'case_id'], s))))))
# The served objects outside the workbook (no Leiden cluster), against the H5AD's eligibility flags
import anndata
o = anndata.read_h5ad(DATA / 'adata_ins_root.h5ad', backed='r').obs
o = o.assign(case_id=o.case_id_str.astype(str).str.lstrip('0'), k=o.base_islet_id.astype(str))
fl = obj.assign(k=obj.islet_key.astype(str)).merge(o[['case_id', 'k', 'eligible_pair_current', 'core_complete']],
                                                   on=['case_id', 'k'], how='left')
fl['in_workbook'] = fl[leiden_col].notna()
print('served Islets/Clusters: Leiden cluster present × H5AD eligible_pair_current / core_complete')
display(pd.crosstab(fl.in_workbook, [fl.eligible_pair_current, fl.core_complete]))
check('leiden', 'objects with a Leiden cluster = objects with eligible_pair_current', '',
      (fl.in_workbook == fl.eligible_pair_current.astype(bool)).all())
note('leiden', 'objects without a cluster: count / largest intra-cell count',
     f"{int((~fl.in_workbook).sum())} / {int(fl.loc[~fl.in_workbook, 'total_cells_core'].max())}")

# %% [markdown]
# ## 6. Figures
#
# (a) cells per subject by region and the share the loader drops; (b) every subject's tissue scatter as
# the app draws it by default (grey tissue, intra + peri cells of the established types coloured by cell
# type; colours here are matplotlib's, not the app palette); (c) the same subjects coloured by Leiden cluster.

# %%
order = status_order(comp, 'Donor Status', 'case_id')
fig, axes = plt.subplots(1, 2, figsize=(16, 4.2))
r = reg.loc[order]
bottom = np.zeros(len(r))
for col, colr in (('core', '#7B3294'), ('peri', '#E08214'), ('tissue', '#BDBDBD')):
    axes[0].bar(range(len(r)), r[col], bottom=bottom, color=colr, label={'core': 'intra'}.get(col, col)); bottom += r[col].values
axes[0].set_xticks(range(len(r)), [f'{c}\n{summ.loc[c, "status"]}' for c in order], fontsize=7)
axes[0].set(ylabel='cells', title='cells per subject by region (tissue parquet)'); axes[0].legend()
axes[1].bar(range(len(r)), per.loc[order, 'dropped %'], color=[STATUS_COLOR[summ.loc[c, 'status']] for c in order])
axes[1].set_xticks(range(len(r)), order, rotation=90, fontsize=8)
axes[1].set(ylabel='% of the subject\'s cells', title='cells the loader drops (catch-all labels)')
plt.tight_layout(); plt.show()

# %%
labels = sorted(shown.label.unique())
check('scatter', 'every drawn label is an established type', sorted(set(np.array(labels)[~is_established(labels)])), is_established(labels).all())
cmap = dict(zip(labels, plt.cm.tab20(np.linspace(0, 1, len(labels)))))
fig, axes = plt.subplots(4, 5, figsize=(22, 18)); axes = axes.ravel()
for ax, c in zip(axes, order):
    g = shown[shown.case_id == c]
    bg, fg = g[g.cell_region == 'tissue'], g[g.cell_region != 'tissue']
    ax.scatter(bg.x, bg.y, s=0.05, c='#d9d9d9', rasterized=True, linewidths=0)
    ax.scatter(fg.x, fg.y, s=0.25, c=[cmap[l] for l in fg.label], rasterized=True, linewidths=0)
    ax.set_aspect('equal'); ax.invert_yaxis(); ax.set_xticks([]); ax.set_yticks([]); ax.grid(False)
    ax.set_title(f"{c} ({summ.loc[c, 'status']})  fg {FB.loc[c, 'fg_all']:,} | bg {FB.loc[c, 'bg_all']:,}", fontsize=9)
handles = [plt.Line2D([], [], marker='o', ls='', color=cmap[l], label=l) for l in labels]
fig.legend(handles=handles, loc='lower center', ncol=9, fontsize=9, bbox_to_anchor=(.5, -.01))
plt.tight_layout(rect=(0, .03, 1, 1)); plt.show()

# %%
fig, axes = plt.subplots(4, 5, figsize=(22, 18)); axes = axes.ravel()
cl_levels = sorted([c for c in K.cluster.unique() if c != 'No Leiden assignment'], key=int)
ccol = dict(zip(cl_levels, plt.cm.tab20(np.linspace(0, 1, len(cl_levels)))))
ccol['No Leiden assignment'] = (0, 0, 0, 1)
for ax, c in zip(axes, order):
    g = K[K.case_id == c]; t = L[L.kept & (L.case_id == c) & (L.cell_region == 'tissue')]
    ax.scatter(t.x, t.y, s=0.05, c='#d9d9d9', rasterized=True, linewidths=0)
    ax.scatter(g.x, g.y, s=0.25, c=[ccol[v] for v in g.cluster], rasterized=True, linewidths=0)
    ax.set_aspect('equal'); ax.invert_yaxis(); ax.set_xticks([]); ax.set_yticks([]); ax.grid(False)
    ax.set_title(f"{c} ({summ.loc[c, 'status']}), {leiden_col}", fontsize=9)
handles = [plt.Line2D([], [], marker='o', ls='', color=ccol[l], label=l) for l in [*cl_levels, 'No Leiden assignment']]
fig.legend(handles=handles, loc='lower center', ncol=11, fontsize=9, bbox_to_anchor=(.5, -.01))
plt.tight_layout(rect=(0, .03, 1, 1)); plt.show()

# %%
summarize_checks('30 · Spatial tissue scatter')
