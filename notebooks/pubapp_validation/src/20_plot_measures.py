# %% [markdown]
# # 20 · Plot tab: every measure the Data controls can select
#
# The Plot tab's two cards draw one value per endocrine object for the selected measure.
# In production the app reads `summary/islets.parquet` (Cell Populations) or
# `summary/targets.parquet` (Microenvironment) and applies, in this order:
#
# 1. aggregate columns (All endocrine cells, All T cells, All macrophages);
# 2. removal of the unclassified labels (Endocrine, Immune, Panel undetected, Unresolved identity);
# 3. the intra-macrophage review join (`macrophage_intra_reportability.csv`);
# 4. the object-class filter (Islet, EndocrineCluster) and the Gal3 macrophage split;
# 5. a measure vocabulary that keeps a phenotype only if ≥ 1 % of objects have it.
#
# Values: Percentage, Counts or Density (cells/mm²) of intra, peri (0–20 µm) or combined
# cells; Microenvironment = structure area as % of region area. This notebook recomputes the
# value of **every** selectable measure under every metric from the parquet files and
# compares it with the values the app's own `raw_df_base()` produced, then checks the
# parquet's proportions against the per-object cell files.

# %%
import sys; sys.path.insert(0, '.')
from pubapp_common import *
comp_raw = read_parquet('summary/islets.parquet')
targets = read_parquet('summary/targets.parquet')
mac = pd.read_csv(DATA / 'macrophage_intra_reportability.csv')
REF = app_reference('plot')
app_vals = pd.read_csv(REF / 'cell_population_values.csv', low_memory=False)
app_micro = pd.read_csv(REF / 'microenvironment_values.csv', low_memory=False)
app_choices = pd.read_csv(REF / 'composition_choices.csv')
print(comp_raw.shape, targets.shape, len(app_vals), 'app value rows')

# %% [markdown]
# ## 1. Shared transforms
#
# The stored aggregate columns must equal the member sums; the unclassified labels are
# dropped; the macrophage review joins one row per object.

# %%
comp = comp_raw.copy()
AGG = {'All endocrine cells': ['Beta cell', 'Alpha cell', 'Delta cell', 'CHGA+ hormone-negative', 'Endocrine'],
       'All T cells': ['CD8a Tcell', 'CD4 Tcell'], 'All macrophages': ['Macrophage_LGALS3+', 'Macrophage_LGALS3-']}
san = lambda s: s.replace(' ', '_').replace('+', 'plus')
for agg, mem in AGG.items():
    for pre, f in (('prop_', lambda x: x), ('peri_prop_', san)):
        cols = [pre + f(m) for m in mem if pre + f(m) in comp]
        summed = comp[cols].sum(1, min_count=1)
        stored = comp[pre + f(agg)]
        check('aggregates', f'{pre}{agg} = sum of members', f'{np.nanmax(np.abs(summed - stored)):.1e}',
              np.allclose(summed, stored, equal_nan=True, atol=1e-12))
UNCLASSIFIED = ['Endocrine', 'Immune', 'Panel undetected', 'Unresolved identity']
drop = [c for c in comp if any(c in (f'prop_{u}', f'peri_prop_{san(u)}', f'peri_count_{san(u)}', f'enrich_z_{san(u)}',
                                     f'min_dist_{san(u)}') for u in UNCLASSIFIED)]
comp = comp.drop(columns=drop)
note('transforms', 'columns removed as unclassified', len(drop))
m = mac.rename(columns={'case_id': 'Case ID', 'object_name': 'islet_key'})
check('transforms', 'macrophage review: one row per object', int(m.duplicated(['Case ID', 'islet_key']).sum()),
      not m.duplicated(['Case ID', 'islet_key']).any())
comp = comp.merge(m[['Case ID', 'islet_key', 'biological_intra_macrophage_fraction', 'intra_macrophage_review_status',
                     'qc_eligible_intra_cells', 'object_uuid']],
                  on=['Case ID', 'islet_key'], how='left', indicator=True)
# The app stops (stopifnot) unless every object has a review row, the row's eligible intra cell count equals
# total_cells_core, and its object_uuid equals qupath_object_id.
check('transforms', 'every object joined to its review row', int((comp._merge != 'both').sum()),
      (comp._merge == 'both').all())
check('transforms', 'review row: qc_eligible_intra_cells = total_cells_core',
      int((comp.qc_eligible_intra_cells != comp.total_cells_core).sum()),
      np.array_equal(comp.qc_eligible_intra_cells.to_numpy(float), comp.total_cells_core.to_numpy(float)))
if 'qupath_object_id' in comp:
    check('transforms', 'review row: object_uuid = qupath_object_id',
          int((comp.object_uuid.astype(str) != comp.qupath_object_id.astype(str)).sum()),
          (comp.object_uuid.astype(str) == comp.qupath_object_id.astype(str)).all())
comp = comp.drop(columns=['_merge', 'qc_eligible_intra_cells', 'object_uuid'])
note('transforms', 'macrophage review status (blank for objects without a review)',
     comp.intra_macrophage_review_status.fillna('(blank)').value_counts().to_dict())
comp = comp[comp.object_class.isin(['Islet', 'EndocrineCluster'])].copy()
print(len(comp), 'objects after the class filter')

# %% [markdown]
# ## 2. The measure vocabulary (≥ 1 % nonzero rule)
#
# Candidates: `prop_*` (intra), `peri_prop_*` (peri), and combined pairs. A candidate is kept
# when at least 1 % of objects with a finite value are above 0 (for a combined pair, either
# member above 0). Retired labels never appear.

# %%
labels = [c[5:] for c in comp if c.startswith('prop_')]
unsan = {san(l): l for l in labels}
pairs = [(s, f'prop_{unsan[s]}', f'peri_prop_{s}') for s in [c[10:] for c in comp if c.startswith('peri_prop_')] if s in unsan]
rows = []
for l in labels:
    v = comp[f'prop_{l}']; rows.append(dict(selection=f'prop_{l}', region='Intra', label=l, frac=(v > 0).sum() / v.notna().sum()))
for s, cc, pc in pairs:
    v = comp[pc]; rows.append(dict(selection=pc, region='Peri', label=unsan[s], frac=(v > 0).sum() / v.notna().sum()))
    fin = comp[cc].notna() | comp[pc].notna()
    rows.append(dict(selection=f'combined_prop_{s}', region='Intra + peri', label=unsan[s],
                     frac=((comp[cc] > 0) | (comp[pc] > 0))[fin].mean()))
V = pd.DataFrame(rows)
V['kept'] = V.frac >= .01
mine = set(V.selection[V.kept]); app_set = set(app_choices.value)
check('vocabulary', 'kept measures = app vocabulary', f'{len(mine)} vs {len(app_set)}', mine == app_set)
if mine != app_set:
    print('only here:', sorted(mine - app_set), '\nonly app:', sorted(app_set - mine))
fig, ax = plt.subplots(figsize=(14, 5))
for k, (reg, g) in enumerate(V.groupby('region', sort=False)):
    g = g.sort_values('label')
    x = np.arange(len(g)) + k * (len(labels) + 2)
    ax.bar(x, 100 * g.frac, color=np.where(g.kept, INK, '#b2182b'))
    ax.set_xticks(list(ax.get_xticks()) + list(x)) if False else None
    for xi, lab in zip(x, g.label):
        ax.text(xi, -2, lab, rotation=90, ha='center', va='top', fontsize=6.5)
    ax.text(x.mean(), 105, reg, ha='center')
ax.axhline(1, color='#b2182b', ls='--', lw=1); ax.set(xticks=[], ylabel='% of objects > 0', ylim=(-1, 110), yscale='symlog',
                                                    title='share of objects with the phenotype (red: below 1 %, dropped)')
plt.tight_layout(); plt.show()

# %% [markdown]
# ## 3. Values of every measure under every metric
#
# * intra `prop_X`: Percentage = 100·p; Counts = round(p·total_cells_core); Density = p·total_cells_core / core_region_um2 · 10⁶.
#   For Percentage, All macrophages uses the reviewed biological fraction and Gal3± are set to NA where it is NA.
# * peri `peri_prop_X`: same with total_cells_peri and peri_region_um2.
# * combined: (core count + peri count) over (core + peri cells), or over (core + peri area).
#
# Objects with NA value are dropped; diameter, age, sex and AAb filters are at their defaults.

# %%
f0 = lambda s: s.fillna(0)
def value(sel, metric, T=comp):
    if sel.startswith('combined_prop_'):
        s = sel[len('combined_prop_'):]; cc, pc = f'prop_{unsan[s]}', f'peri_prop_{s}'
        cn = np.where(T[cc].notna() & T.total_cells_core.notna(), T[cc] * T.total_cells_core, 0)
        pn = np.where(T[pc].notna() & T.total_cells_peri.notna(), T[pc] * T.total_cells_peri, 0)
        tot = f0(T.total_cells_core) + f0(T.total_cells_peri); area = f0(T.core_region_um2) + f0(T.peri_region_um2)
        n = cn + pn
        return {'Counts': np.round(n), 'Density': np.where(area > 0, n / area.where(area > 0) * 1e6, np.nan),
                'Percentage': np.where(tot > 0, 100 * n / tot.where(tot > 0), np.nan)}[metric]
    if sel.startswith('peri_prop_'):
        raw, tot, area = T[sel], T.total_cells_peri, T.peri_region_um2
    else:
        raw, tot, area = T[sel].copy(), T.total_cells_core, T.core_region_um2
        if metric == 'Percentage':
            bio = T.biological_intra_macrophage_fraction
            if sel == 'prop_All macrophages':
                raw = bio
            elif sel in ('prop_Macrophage_LGALS3+', 'prop_Macrophage_LGALS3-'):
                raw = raw.where(bio.notna())
    if metric == 'Counts':
        return np.round(raw * tot)
    if metric == 'Density':
        return np.where((area > 0) & area.notna(), raw * tot / area.where(area > 0) * 1e6, np.nan)
    return raw * 100

key = comp['Case ID'].astype(str) + '|' + comp.islet_key
res = []
for (metric, sel), a in app_vals.groupby(['metric', 'selection']):
    v = pd.Series(np.asarray(value(sel, metric), float), index=key)
    v = v[np.isfinite(v)]
    ak = a.case_id.astype(str) + '|' + a.islet_key
    same_rows = set(v.index) == set(ak)
    d = np.abs(v.reindex(ak).to_numpy() - a.value.to_numpy())
    res.append(dict(metric=metric, selection=sel, n_app=len(a), n_python=len(v), same_rows=same_rows,
                    max_abs_diff=float(np.nanmax(d)) if len(d) else 0.0, mean_app=a.value.mean()))
R = pd.DataFrame(res)
check('values', 'every (measure, metric) has the same objects as the app', f'{R.same_rows.sum()} of {len(R)}', R.same_rows.all())
check('values', 'every (measure, metric) value equals the app', f'max {R.max_abs_diff.max():.1e}', (R.max_abs_diff < 1e-6).all())
fig, axes = plt.subplots(1, 3, figsize=(18, 6), sharey=True)
for ax, (metric, g) in zip(axes, R.groupby('metric')):
    g = g.sort_values('selection')
    ax.barh(range(len(g)), g.n_app, color=np.where(g.same_rows & (g.max_abs_diff < 1e-6), '#1a9850', '#b2182b'))
    ax.set(title=f'{metric}: objects per measure (green = equal to app)', yticks=range(len(g)))
    ax.set_yticklabels([s.replace('combined_prop_', 'comb ').replace('peri_prop_', 'peri ').replace('prop_', 'intra ')
                        for s in g.selection], fontsize=6.5)
plt.tight_layout(); plt.show()
R.sort_values('max_abs_diff', ascending=False).head(10)

# %% [markdown]
# ### The intra-macrophage review override
#
# For Percentage, the All-macrophages measure uses the reviewed biological fraction instead
# of the stored proportion. The figure compares the two per object; review statuses other than
# "Standard measured endpoint" are highlighted.

# %%
x = comp['prop_All macrophages'] * 100; y = comp.biological_intra_macrophage_fraction * 100
st_ = comp.intra_macrophage_review_status
fig, ax = plt.subplots(figsize=(6.5, 6))
for s, col in zip(st_.dropna().unique(), ['#bbbbbb', '#b2182b', '#2166ac', '#228833']):
    mm = st_ == s
    ax.scatter(x[mm], y[mm].fillna(-1), s=8, color=col, label=f'{s} ({mm.sum()})')
ax.plot([0, 100], [0, 100], color=INK, lw=.8)
ax.set(xlabel='stored intra prop_All macrophages (%)', ylabel='biological fraction (%) (−1 = NA)', xscale='symlog', yscale='symlog',
       title='stored vs reviewed intra macrophage %'); ax.legend(fontsize=7)
plt.show()
diff = (x - y).abs()
note('macrophage', 'objects where reviewed ≠ stored (|diff| > 1e-9 %)', int((diff > 1e-9).sum()))

# %% [markdown]
# ## 4. Microenvironment measures
#
# value = 100 · structure area / region area for each class (CD31 capillary, CD34, collagen IV,
# podoplanin lymphatic, βIII-tubulin nerve) and region (intra, peri band, union).
# The union region and area must equal core + band.

# %%
tg = targets[targets.object_class.isin(['Islet', 'EndocrineCluster'])].copy()
tg['value'] = np.where(np.isfinite(tg.region_um2) & (tg.region_um2 > 0) & np.isfinite(tg.area_um2), 100 * tg.area_um2 / tg.region_um2, np.nan)
wide = tg.pivot_table(index=['Case ID', 'islet_key', 'class'], columns='type', values=['region_um2', 'area_um2'])
for q in ('region_um2', 'area_um2'):
    dd = (wide[q]['islet_union'] - wide[q]['islet_core'] - wide[q]['islet_band']).abs()
    check('microenvironment', f'union {q} = core + band', f'{dd.max():.1e}', dd.max() < 1e-6)
mres = []
for sel, a in app_micro.groupby('selection'):
    cls, typ = sel.split('|')
    t = tg[(tg['class'] == cls) & (tg.type.str.lower() == typ) & np.isfinite(tg.islet_diam_um)].dropna(subset=['value'])
    tk = t['Case ID'].astype(str) + '|' + t.islet_key; ak = a.case_id.astype(str) + '|' + a.islet_key
    mres.append(dict(selection=sel, n=len(a), same_rows=set(tk) == set(ak),
                     max_abs_diff=float(np.abs(t.set_index(tk).value.reindex(ak).to_numpy() - a.value.to_numpy()).max())))
MR = pd.DataFrame(mres)
check('microenvironment', 'all 15 measures equal the app', f'max {MR.max_abs_diff.max():.1e}', MR.same_rows.all() and (MR.max_abs_diff < 1e-9).all())
fig, axes = plt.subplots(3, 5, figsize=(18, 9), sharey='row')
for i, typ in enumerate(['islet_core', 'islet_band', 'islet_union']):
    for j, cls in enumerate(sorted(tg['class'].unique())):
        ax = axes[i, j]; t = tg[(tg['class'] == cls) & (tg.type == typ)]
        for k, s in enumerate(STATUSES):
            v = t.loc[t['Donor Status'] == s, 'value'].dropna()
            ax.boxplot(v, positions=[k], widths=.6, showfliers=False, patch_artist=True,
                       boxprops=dict(facecolor=STATUS_COLOR[s] + '55', edgecolor=STATUS_COLOR[s]))
        ax.set_xticks(range(3), STATUSES, fontsize=7)
        if i == 0: ax.set_title(cls, fontsize=9)
        if j == 0: ax.set_ylabel(f'{typ}\n% of region area')
plt.tight_layout(); plt.show()
MR

# %% [markdown]
# ## 5. Proportions against the per-object cell files
#
# `prop_X` = intra cells of X / all intra cells (unclassified included); `peri_prop_X` likewise
# for peri cells. Checked on every object from `cells/<case>_<key>.csv`.

# %%
counts = []
for f in sorted((DATA / 'cells').glob('*.csv')):
    c = pd.read_csv(f, usecols=['phenotype', 'cell_region'])
    case, k = f.stem.split('_', 1)
    t = c.groupby(['cell_region', 'phenotype']).size()
    counts.append(pd.Series(t.to_dict(), name=f'{case}|{k}'))
C = pd.DataFrame(counts).fillna(0)
C.columns = pd.MultiIndex.from_tuples(C.columns)
core_tot = C['core'].sum(1) if 'core' in C else 0
peri_tot = C['peri'].sum(1) if 'peri' in C else 0
cr = comp_raw.set_index(comp_raw['Case ID'].astype(str) + '|' + comp_raw.islet_key)
check('cell files', 'total_cells_core = core rows in the cell file', int((cr.total_cells_core - core_tot.reindex(cr.index).fillna(0)).abs().sum()),
      np.allclose(cr.total_cells_core, core_tot.reindex(cr.index).fillna(0)))
check('cell files', 'total_cells_peri = peri rows in the cell file', int((cr.total_cells_peri - peri_tot.reindex(cr.index).fillna(0)).abs().sum()),
      np.allclose(cr.total_cells_peri, peri_tot.reindex(cr.index).fillna(0)))
worst = []
for l in [c[5:] for c in comp_raw if c.startswith('prop_') and not c.startswith('prop_All')]:
    n = C['core'][l].reindex(cr.index).fillna(0) if l in C['core'] else 0
    p = np.where(cr.total_cells_core > 0, n / cr.total_cells_core.where(cr.total_cells_core > 0), np.nan)
    worst.append(dict(label=l, region='intra', max_abs_diff=float(np.nanmax(np.abs(p - cr[f'prop_{l}'])))))
    pc = f'peri_prop_{san(l)}'
    if pc in cr:
        n = C['peri'][l].reindex(cr.index).fillna(0) if l in C['peri'] else 0
        p = np.where(cr.total_cells_peri > 0, n / cr.total_cells_peri.where(cr.total_cells_peri > 0), np.nan)
        worst.append(dict(label=l, region='peri', max_abs_diff=float(np.nanmax(np.abs(p - cr[pc])))))
W = pd.DataFrame(worst)
check('cell files', 'every stored proportion = count in the cell file / region total', f'max {W.max_abs_diff.max():.1e}',
      (W.max_abs_diff < 1e-9).all())
print('labels/regions whose stored proportion differs from the cell file'); display(W[W.max_abs_diff > 1e-9])

# %% [markdown]
# ### 5b. Cells in the total but in no stored count
#
# For each object and region, the stored counts (`peri_count_*` for peri; `prop_* · total_cells_core`
# for intra) should add up to the region total. Where they do not, the table lists the missing cells
# by label and by their `public_subtype_status` in the cell file. Measurements only.

# %%
pc = [x for x in cr if x.startswith('peri_count_')]
gap_peri = cr.total_cells_peri - cr[pc].sum(1)
intra_props = [x for x in cr if x.startswith('prop_') and not x.startswith('prop_All')]
gap_intra = cr.total_cells_core - (cr[intra_props].sum(1) * cr.total_cells_core).round()
note('cell files', 'objects whose peri counts sum below total_cells_peri', f'{int((gap_peri > 0).sum())} objects, {int(gap_peri.clip(lower=0).sum())} cells')
note('cell files', 'objects whose intra proportions sum below 1', int((gap_intra > 0).sum()))
rows = []
for k in gap_peri[gap_peri > 0].index:
    case, key = k.split('|', 1)
    cf = pd.read_csv(DATA / 'cells' / f'{case}_{key}.csv')
    cf = cf[cf.cell_region == 'peri']
    for l, g in cf.groupby('phenotype'):
        stored = cr.loc[k].get(f'peri_count_{san(l)}', 0)
        stored = 0 if pd.isna(stored) else stored
        if len(g) != stored:
            rows.append(dict(object=k, label=l, in_file=len(g), stored=stored, missing=len(g) - stored,
                             undetermined=int((g.public_subtype_status == 'undetermined').sum()),
                             nucleus_missing=int(g['Nucleus Area'].isna().sum())))
U = pd.DataFrame(rows)
if len(U):
    check('cell files', 'every missing peri cell is a subtype-undetermined cell of its label',
          f'{int(U.missing.sum())} missing, {int(U.undetermined.sum())} undetermined',
          bool((U.missing == U.undetermined).all()))
    note('cell files', 'missing peri cells by label', U.groupby('label').missing.sum().to_dict())
    # Are subtype-undetermined peri Stromal/Neural cells ever counted? Scan every object.
    und = []
    for f in sorted((DATA / 'cells').glob('*.csv')):
        cf = pd.read_csv(f, usecols=['phenotype', 'cell_region', 'public_subtype_status'])
        x = cf[(cf.public_subtype_status == 'undetermined')]
        if len(x):
            case, key = f.stem.split('_', 1)
            for (r, l), g in x.groupby(['cell_region', 'phenotype']):
                und.append(dict(object=f'{case}|{key}', region=r, label=l, n=len(g)))
    UD = pd.DataFrame(und)
    print('subtype-undetermined cells in the cell files, all objects')
    display(UD.groupby(['region', 'label']).agg(objects=('object', 'nunique'), cells=('n', 'sum')).reset_index())
    print('peri cells in the cell file but in no stored count')
    display(U)

check('cell files', 'islet_diam_um = 2·sqrt(core_region_um2/π)', f'{np.abs(cr.islet_diam_um - 2 * np.sqrt(cr.core_region_um2 / np.pi)).max():.1e}',
      np.allclose(cr.islet_diam_um, 2 * np.sqrt(cr.core_region_um2 / np.pi)))
note('cell files', 'objects with no intra cells (all intra proportions NA)', int((cr.total_cells_core == 0).sum()))
note('cell files', 'objects with no peri cells', int((cr.total_cells_peri == 0).sum()))
fig, axes = plt.subplots(1, 2, figsize=(13, 4))
axes[0].hist(np.log10(cr.total_cells_core + 1), bins=50, color=INK); axes[0].set(xlabel='log10(intra cells + 1)', title='intra cells per object')
axes[1].hist(np.log10(cr.total_cells_peri + 1), bins=50, color=INK); axes[1].set(xlabel='log10(peri cells + 1)', title='peri cells per object')
plt.tight_layout(); plt.show()

# %%
summarize_checks('20 Plot measures')
