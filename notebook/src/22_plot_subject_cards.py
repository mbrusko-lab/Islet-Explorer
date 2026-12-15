# %% [markdown]
# # 22 · Plot tab: the subject-level cards
#
# Three cards in the Plot tab summarise subjects rather than objects:
#
# 1. **Composition by subject** – each subject's selected objects pooled, in intra, peri (0–20 µm)
#    or intra + peri: cells of each established cell type / the subject's cells in that region
#    (`donor_composition_table()`), then re-normalised among the cell types the Include panel keeps
#    (`donor_composition_shown()`). Endocrine cells in the peri band are a measure of proximity to
#    other endocrine objects, not a cell type (owner, 2026-12-08): they are left out of the peri
#    numerators and denominators and reported apart.
# 2. **Endocrine objects per subject** – Islets, Clusters and Singles per subject and per mm² of
#    tissue, and Singles by endocrine type, from `endocrine_objects_by_donor.csv`.
# 3. **Subject endpoints** (registered cohort workbook) – the per-subject unclassified-cell % and
#    CHGA+ hormone-negative %, with Welch contrasts between disease groups and one six-test BH
#    family. The app recomputes the unclassified % from the whole-tissue cell table
#    (`workbook_public_endpoints()`) and re-runs those contrasts (`workbook_public_contrasts()`).
#
# App reference: `export_plot.R` (composition, object counts, served endpoints) and
# `export_plot_types.R` (served contrasts, the app's label rules).

# %%
import sys; sys.path.insert(0, '.')
from pubapp_common import *
import duckdb, pyogrio, geopandas as gpd
from scipy import stats
from statsmodels.stats.multitest import multipletests
REF = app_reference('plot')
TYP = app_reference('plot_types')
comp = read_parquet('summary/islets.parquet')
comp = comp[comp.object_class.isin(['Islet', 'EndocrineCluster'])].copy()
comp['case_id'] = comp['Case ID'].astype(str)
pairs = pd.read_csv(TYP / 'types_composition_pairs.csv')
rules = pd.read_csv(TYP / 'types_label_rules.csv')
UNCLASSIFIED = sorted(rules.loc[rules.unclassified, 'phenotype'])
print(len(comp), 'objects;', comp.case_id.nunique(), 'subjects; catch-all labels the app shows as Unclassified:', UNCLASSIFIED)

# %% [markdown]
# ## 1. Composition by subject
#
# Cells of type X in a subject's objects = Σ over objects of `prop_X · total_cells_core` (intra)
# and/or `peri_prop_X · total_cells_peri` (peri, endocrine types excluded). Peri endocrine cells
# of an object = min(`peri_prop_All_endocrine_cells`, 1) · `total_cells_peri`. Denominator = the
# subject's intra cells and/or its peri cells less the peri endocrine cells (cells with a
# catch-all label stay in the denominator, as in the app). The cell types are the paired labels
# that are not group aggregates, with macrophages split by Gal3; in the peri region the
# endocrine types are not offered.

# %%
leaves = pairs[pairs.leaf]
check('composition', 'every cell type of the card is an established type', sorted(set(leaves.label[~is_established(leaves.label)])),
      is_established(leaves.label).all())
def composition(region):
    use_c, use_p = region in ('core', 'both'), region in ('peri', 'both')
    ct = comp.total_cells_core.fillna(0); pt = comp.total_cells_peri.fillna(0)
    pe_obj = (np.minimum(comp.peri_prop_All_endocrine_cells.fillna(0), 1) * pt) if use_p else pt * 0
    tot = (ct if use_c else 0) + ((pt - pe_obj).clip(lower=0) if use_p else 0)
    labs = leaves[~leaves.label.isin(ENDOCRINE_TYPES)] if region == 'peri' else leaves
    out = []
    for cid, idx in comp.groupby('case_id').groups.items():
        r = comp.loc[idx]
        for _, p in labs.iterrows():
            n = 0.0
            if use_c: n += (r[p.core_col].fillna(0) * r.total_cells_core.fillna(0)).sum()
            if use_p and p.label not in ENDOCRINE_LABELS: n += (r[p.peri_col].fillna(0) * r.total_cells_peri.fillna(0)).sum()
            T = tot.loc[idx].sum()
            out.append(dict(case_id=cid, donor_status=r['Donor Status'].iloc[0], phenotype=p.label, cells=n,
                            total_cells=T, proportion=100 * n / T if T > 0 else np.nan, n_objects=len(r),
                            peri_endocrine_cells=pe_obj.loc[idx].sum()))
    return pd.DataFrame(out)
COMP = {}
REGION_TEXT = {'core': 'intra', 'peri': 'peri (0–20 µm)', 'both': 'intra + peri (0–20 µm)'}
for region in ['core', 'peri', 'both']:
    a = pd.read_csv(REF / f'donor_composition_{region}.csv', dtype={'case_id': str})
    b = composition(region); COMP[region] = b
    j = a.merge(b, on=['case_id', 'phenotype'], suffixes=('_app', ''), how='outer', indicator=True)
    rt = REGION_TEXT[region]
    check('composition', f'{rt}: same subject × cell type rows', f'{(j._merge != "both").sum()} unmatched', (j._merge == 'both').all())
    d = max(np.abs(j[c + '_app'] - j[c]).max() for c in ['cells', 'total_cells', 'proportion', 'n_objects', 'peri_endocrine_cells'])
    check('composition', f'{rt}: cells, totals, proportions, objects, peri endocrine cells equal the app', f'max {d:.1e}', d < 1e-6)

# %% [markdown]
# The card's default **Include** set leaves out the four endocrine types for intra and intra + peri,
# and Exocrine for peri and intra + peri (Exocrine is not a label in this release). Shown proportions
# are cells / the subject's cells of the included cell types. Subjects are ordered by status, then
# Beta-cell proportion (high to low), as the card's default order. Two views per region: (a) what
# the card shows with its default Include set, and (b) % of all the subject's cells in the region
# (the card's hover and CSV `proportion`). Each cell type has its own panel and its own y-scale;
# cell types with 0 cells in every subject are listed instead of drawn.

# %%
ENDO = list(ENDOCRINE_TYPES)
omit = {'core': ENDO, 'peri': ENDO + ['Exocrine'], 'both': ENDO + ['Exocrine']}
def composition_panels(P, title, status_of):
    empty = [c for c in P.columns if (P[c] == 0).all()]
    head = [c for c in ENDO if c in P and c not in empty]
    mid = P.drop(columns=head + empty).mean().sort_values(ascending=False).index.tolist()
    panels = head + mid
    fig, axes = panel_grid(len(panels), ncols=4, w=5.2, h=2.9)
    for ax, ph in zip(axes, panels):
        donor_bars(ax, P[ph], status_of); ax.set_title(ph, fontsize=10)
    for ax in axes[::4]: ax.set_ylabel('% of cells')
    status_legend(fig)
    fig.suptitle(title + ' — each panel on its own scale' + (f'; no cells in any subject: {", ".join(empty)}' if empty else ''),
                 x=.01, ha='left', fontsize=11)
    plt.tight_layout(rect=(0, 0, 1, .95)); plt.show()

# peri endocrine cells per subject, every endocrine label (the four types and 'Endocrine', subtype undetermined)
pe = comp.assign(n=np.minimum(comp.peri_prop_All_endocrine_cells.fillna(0), 1) * comp.total_cells_peri.fillna(0),
                 t=comp.total_cells_peri.fillna(0)).groupby('case_id')[['n', 't']].sum()
five = sum(comp[f'peri_prop_{c}'].fillna(0) for c in ['Beta_cell', 'Alpha_cell', 'Delta_cell', 'CHGAplus_hormone-negative', 'Endocrine'])
check('composition', 'peri_prop_All_endocrine_cells = Beta + Alpha + Delta + CHGA+ + Endocrine (per object)',
      f'max |Δ| {np.abs(five - comp.peri_prop_All_endocrine_cells.fillna(0)).max():.1e}', np.allclose(five, comp.peri_prop_All_endocrine_cells.fillna(0)))
check('composition', 'peri cells per subject less peri endocrine cells = the card\'s peri denominator', '',
      np.allclose(pe.t - pe.n, COMP['peri'].groupby('case_id').total_cells.first().reindex(pe.index)))

for region in ['core', 'peri', 'both']:
    b = COMP[region]; rt = REGION_TEXT[region]
    beta = b[b.phenotype == 'Beta cell'].set_index('case_id').proportion
    order = (b[['case_id', 'donor_status']].drop_duplicates()
             .assign(s=lambda d: d.donor_status.map({s: i for i, s in enumerate(STATUSES)}), beta=lambda d: -beta.reindex(d.case_id).fillna(1).values)
             .sort_values(['s', 'beta']).case_id.tolist())
    status_of = b.drop_duplicates('case_id').set_index('case_id').donor_status
    t = b[~b.phenotype.isin(omit[region])].copy()
    t['proportion'] = 100 * t.cells / t.groupby('case_id').cells.transform('sum')
    shown = t.pivot(index='case_id', columns='phenotype', values='proportion').reindex(order).fillna(0)
    left_out = sorted(set(b.phenotype) & set(omit[region]))
    composition_panels(shown, f'{rt}: (a) as the card shows it, default Include set'
                       + (f' (left out: {", ".join(left_out)})' if left_out else ''), status_of)
    P = b.pivot(index='case_id', columns='phenotype', values='proportion').reindex(order).fillna(0)
    composition_panels(P, f'{rt}: (b) % of all the subject\'s cells in the region'
                       + ('; peri endocrine cells left out' if region != 'core' else ''), status_of)
    if region == 'peri':
        fig, ax = plt.subplots(figsize=(8, 3.2))
        donor_bars(ax, (100 * pe.n / pe.t).reindex(order), status_of)
        ax.set(ylabel='% of peri cells', title=PERI_ENDOCRINE_TITLE); ax.title.set_fontsize(10)
        status_legend(fig); plt.tight_layout(rect=(0, 0, 1, .9)); plt.show()
        note('composition', 'peri endocrine cells, % of peri cells per subject (min / median / max)',
             [round(float(x), 2) for x in (100 * pe.n / pe.t).describe()[['min', '50%', 'max']]])

# %% [markdown]
# ## 2. Endocrine objects per subject
#
# The census row of each subject is compared with (a) the objects in `islets.parquet`, (b) the
# subject's `Tissue` polygon in `geometry/<case>.gpkg` (area in µm² from pixels at 0.3774 µm),
# (c) the `EndocrineSingle` polygons, and (d) the reconciliation identities the app enforces in
# `read_object_counts()` before it shows the card.

# %%
oc = pd.read_csv(DATA / 'endocrine_objects_by_donor.csv', dtype={'case_id': str})
app_oc = pd.read_csv(REF / 'object_counts.csv', dtype={'case_id': str})
uni = json.loads((DATA / 'uniform_release.json').read_text())
check('object counts', 'app card table = census file (shared columns)', '',
      all(np.allclose(app_oc.set_index('case_id')[c].reindex(oc.case_id).astype(float), oc[c].astype(float), equal_nan=True)
          for c in oc.columns if c not in ('case_id', 'donor_status', 'single_census_schema') and c in app_oc))
cnt = comp.groupby(['case_id', 'object_class']).size().unstack(fill_value=0)
j = oc.set_index('case_id').join(cnt)
check('object counts', 'islets = Islet rows in islets.parquet', int((j.islets != j.Islet).sum()), (j.islets == j.Islet).all())
check('object counts', 'clusters = EndocrineCluster rows in islets.parquet', int((j.clusters != j.EndocrineCluster).sum()),
      (j.clusters == j.EndocrineCluster).all())
geo = []
for f in sorted((DATA / 'geometry').glob('*.gpkg')):
    g = gpd.read_file(f, layer='segmentation')
    cls = g.classification.astype(str)
    tissue = g[cls.str.contains('"Tissue"')]
    geo.append(dict(case_id=str(int(f.stem)), tissue_area_geo=tissue.geometry.area.sum() * PIXEL_SIZE_UM ** 2 / 1e6,
                    tissue_parts=len(tissue), singles_geo=int((g.object_class == 'EndocrineSingle').sum()),
                    islet_polys=int((g.object_class == 'Islet').sum()), cluster_polys=int((g.object_class == 'EndocrineCluster').sum())))
G = pd.DataFrame(geo).set_index('case_id')
j = j.join(G)
check('object counts', 'tissue_area_mm2 = Tissue polygon area', f'{np.abs(j.tissue_area_mm2 - j.tissue_area_geo).max():.1e} mm²',
      np.allclose(j.tissue_area_mm2, j.tissue_area_geo))
check('object counts', 'singles = EndocrineSingle polygons', int((j.singles != j.singles_geo).sum()), (j.singles == j.singles_geo).all())
note('object counts', 'Islet / Cluster polygons per object in the geometry (intra outline + 20 µm expanded outline)',
     f'{(j.islet_polys / j.islets).unique().round(3).tolist()} / {(j.cluster_polys / j.clusters).unique().round(3).tolist()}')
for k in ['islets', 'clusters', 'singles']:
    check('object counts', f'{k}_per_mm2 = {k} / tissue area', f'{np.abs(j[k + "_per_mm2"] - j[k] / j.tissue_area_mm2).max():.1e}',
          np.allclose(j[k + '_per_mm2'], j[k] / j.tissue_area_mm2))
SINGLE_TYPES = ['singles_Beta_cell', 'singles_Alpha_cell', 'singles_Delta_cell', 'singles_CHGAplus_hormone-negative']
EDGE = ['singles_endocrine_cell_edge_eligible', 'singles_endocrine_cell_edge_excluded']
ids = {'Σ Singles by endocrine type = singles': (j[SINGLE_TYPES].sum(1) == j.singles),
       'singles = edge-eligible + edge-excluded': (j[EDGE].sum(1) == j.singles),
       'no counted Single lies within the edge inset': (j.singles_endocrine_cell_edge_excluded == 0)}
for k, v in ids.items(): check('object counts', k, int((~v).sum()), v.all())
check('object counts', 'Σ singles = the census objects in uniform_release.json', int(j.singles.sum()),
      j.singles.sum() == uni['single_object_census']['objects'])
order = j.assign(s=j.donor_status.map({s: i for i, s in enumerate(STATUSES)})).sort_values(['s', 'islets_per_mm2']).index
cats = [c for c in SINGLE_TYPES if j[c].sum() > 0]
fig, axes = panel_grid(2 + len(cats), ncols=3, w=5.2, h=2.9)
for ax, k in zip(axes[:2], ['islets_per_mm2', 'clusters_per_mm2']):
    donor_bars(ax, j.loc[order, k], j.donor_status); ax.set(title=k.replace('_', ' '), ylabel='per mm² of tissue')
for ax, c in zip(axes[2:], cats):
    donor_bars(ax, j.loc[order, c], j.donor_status); ax.set_title(f'Singles: {c.replace("singles_", "").replace("plus", "+").replace("_", " ")}', fontsize=10)
    ax.set_ylabel('Singles')
status_legend(fig)
fig.suptitle('Islets and Clusters per mm², and Singles by endocrine type — each panel on its own scale', x=.01, ha='left', fontsize=11)
plt.tight_layout(rect=(0, 0, 1, .95)); plt.show()
display(j[['donor_status', 'tissue_area_mm2', 'tissue_parts', 'islets', 'clusters', 'singles', 'islets_per_mm2', 'clusters_per_mm2', 'singles_per_mm2']].round(3))

# %% [markdown]
# ## 3. Subject endpoints of the cohort workbook
#
# Served unclassified % = cells with a catch-all label (the labels the app shows as "Unclassified")
# / all cells, among the whole-tissue cells with `edge_adjusted_physical_eligible` (from
# `spatial/cell_distance.parquet`); the app checks that its denominator equals the registered one.
# CHGA+ hormone-negative % is used as registered. The catch-all labels are not broken down here.

# %%
reg = pd.read_csv(DATA / 'workbook_endpoints.csv', dtype={'case_id': str})
served = pd.read_csv(TYP / 'types_workbook_endpoints.csv', dtype={'case_id': str})
q = duckdb.sql(f"""SELECT CAST(case_id AS VARCHAR) case_id, phenotype, count(*) n
                   FROM read_parquet('{DATA / 'spatial/cell_distance.parquet'}', hive_partitioning=false)
                   WHERE edge_adjusted_physical_eligible GROUP BY 1, 2""").df()
q['unc'] = q.phenotype.isin(UNCLASSIFIED) * q.n
cen = q.groupby('case_id').agg(cells=('n', 'sum'), unclassified=('unc', 'sum'))
u = reg[reg.endpoint == 'unclassified'].set_index('case_id').join(cen)
check('endpoints', 'registered denominator = eligible whole-tissue cells', int((u.denominator != u.cells).sum()), (u.denominator == u.cells).all())
mine = u.unclassified / u.cells * 100
s_ = served[served.endpoint == 'unclassified'].set_index('case_id')
check('endpoints', 'served unclassified % = recount', f'{np.abs(s_.percent.reindex(mine.index) - mine).max():.1e}',
      np.allclose(s_.percent.reindex(mine.index), mine))
c_reg = reg[reg.endpoint != 'unclassified'].set_index(['case_id', 'endpoint']).percent
c_srv = served[served.endpoint != 'unclassified'].set_index(['case_id', 'endpoint']).percent
check('endpoints', 'other endpoints served as registered', '', np.allclose(c_reg.sort_index(), c_srv.sort_index()))
check('endpoints', 'registered percent = numerator / denominator', '', np.allclose(reg.percent, 100 * reg.numerator / reg.denominator, equal_nan=True))
note('endpoints', 'served − registered unclassified % (pp), min–max',
     f'{(mine - u.percent).min():.2f}–{(mine - u.percent).max():.2f}')
fig, axes = plt.subplots(1, 3, figsize=(19, 5))
for ax, (name, v) in zip(axes[:2], [('unclassified', mine), ('chga_hormone_negative', c_srv.xs('chga_hormone_negative', level='endpoint'))]):
    st = u.donor_status.reindex(v.index)
    for i, s in enumerate(STATUSES, 1):
        vv = v[st == s].sort_index(key=lambda x: x.astype(int))
        ax.scatter(i + np.linspace(-.32, .32, len(vv)), vv, s=70, color=STATUS_COLOR[s], edgecolor='#333')
    ax.set_xticks([1, 2, 3], STATUSES); ax.set(ylabel='cells (%)', title=f'served {name} % per subject')
axes[2].scatter(u.percent, mine, c=[STATUS_COLOR[s] for s in u.donor_status], s=60, edgecolor='#333')
lim = [0, max(mine.max(), u.percent.max()) * 1.05]; axes[2].plot(lim, lim, color=MUTED, lw=1)
axes[2].set(xlabel='registered unclassified %', ylabel='served unclassified % (recount)', title='registered vs served')
plt.tight_layout(); plt.show()

# %% [markdown]
# ### Contrasts
#
# For each pair of groups: mean difference (pp), Welch t-test 95 % CI and p (when both groups vary),
# then BH across all six tests (three pairs × two endpoints).

# %%
app_ct = pd.read_csv(TYP / 'types_workbook_contrasts.csv')
reg_ct = pd.read_csv(DATA / 'workbook_contrasts.csv')
ends = served.copy()
rows_ = []
for _, r in app_ct.iterrows():
    d = ends[ends.endpoint == r.endpoint]
    a = d.loc[d.donor_status == r.group_a, 'percent'].dropna(); b = d.loc[d.donor_status == r.group_b, 'percent'].dropna()
    t = stats.ttest_ind(a, b, equal_var=False)
    ci = t.confidence_interval(0.95)
    rows_.append(dict(endpoint=r.endpoint, group_a=r.group_a, group_b=r.group_b, estimate_pp=a.mean() - b.mean(),
                      ci_low_pp=ci.low, ci_high_pp=ci.high, p_value=t.pvalue, n_group_a=len(a), n_group_b=len(b)))
CT = pd.DataFrame(rows_); CT['p_adj'] = multipletests(CT.p_value, method='fdr_bh')[1]
for c in ['estimate_pp', 'ci_low_pp', 'ci_high_pp', 'p_value', 'p_adj', 'n_group_a', 'n_group_b']:
    check('contrasts', f'{c} equals the app', f'{np.abs(CT[c] - app_ct[c]).max():.1e}', np.allclose(CT[c], app_ct[c]))
cmp = app_ct.merge(reg_ct, on=['endpoint', 'group_a', 'group_b'], suffixes=('_served', '_registered'))
display(cmp[['endpoint', 'group_a', 'group_b', 'estimate_pp_served', 'estimate_pp_registered', 'p_value_served',
             'p_value_registered', 'p_adj_served', 'p_adj_registered']].round(4))
fig, ax = plt.subplots(figsize=(10, 4.5))
for i, r in CT.iterrows():
    ax.errorbar(r.estimate_pp, i, xerr=[[r.estimate_pp - r.ci_low_pp], [r.ci_high_pp - r.estimate_pp]], fmt='o', color=INK, capsize=4)
ax.axvline(0, color=MUTED, lw=1)
ax.set_yticks(range(len(CT)), [f'{r.endpoint}: {r.group_a} − {r.group_b}  (BH q = {r.p_adj:.3g})' for _, r in CT.iterrows()])
ax.set(xlabel='difference of subject means (pp), Welch 95 % CI', title='served contrasts between subject groups'); ax.invert_yaxis()
plt.tight_layout(); plt.show()

# %%
summarize_checks('22 Plot subject cards')
