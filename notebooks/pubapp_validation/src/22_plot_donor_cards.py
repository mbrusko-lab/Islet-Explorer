# %% [markdown]
# # 22 · Plot tab: the donor-level cards
#
# Three cards in the Plot tab summarise donors rather than objects:
#
# 1. **Composition by donor** – each donor's selected objects pooled, in intra, peri (0–20 µm) or
#    both: cells of each phenotype / the donor's cells in that region (`donor_composition_table()`),
#    then re-normalised among the phenotypes the Include panel keeps (`donor_composition_shown()`).
# 2. **Endocrine objects per donor** – Islets, Clusters and Singles per donor and per mm² of tissue,
#    and Singles by cell type, from `endocrine_objects_by_donor.csv`.
# 3. **Donor endpoints** (registered cohort workbook) – the per-donor unclassified-cell % and
#    CHGA+ hormone-negative %, with Welch contrasts between disease groups and one six-test BH
#    family. In this release the app recomputes the unclassified % from the whole-tissue cell table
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
print(len(comp), 'objects;', comp.case_id.nunique(), 'donors; unclassified labels:', UNCLASSIFIED)

# %% [markdown]
# ## 1. Composition by donor
#
# Cells of phenotype X in a donor's objects = Σ over objects of `prop_X · total_cells_core` (intra)
# and/or `peri_prop_X · total_cells_peri` (peri); denominator = the donor's cells in that region,
# unclassified cells included. Leaves are the paired labels that are not group aggregates
# (All endocrine / T / macrophages), with macrophages split by Gal3.

# %%
leaves = pairs[pairs.leaf]
def composition(region):
    use_c, use_p = region in ('core', 'both'), region in ('peri', 'both')
    ct = comp.total_cells_core.fillna(0); pt = comp.total_cells_peri.fillna(0)
    tot = (ct if use_c else 0) + (pt if use_p else 0)
    out = []
    for cid, idx in comp.groupby('case_id').groups.items():
        r = comp.loc[idx]
        for _, p in leaves.iterrows():
            n = 0.0
            if use_c: n += (r[p.core_col].fillna(0) * r.total_cells_core.fillna(0)).sum()
            if use_p: n += (r[p.peri_col].fillna(0) * r.total_cells_peri.fillna(0)).sum()
            T = tot.loc[idx].sum()
            out.append(dict(case_id=cid, donor_status=r['Donor Status'].iloc[0], phenotype=p.label, cells=n,
                            total_cells=T, proportion=100 * n / T if T > 0 else np.nan, n_objects=len(r)))
    return pd.DataFrame(out)
COMP = {}
for region in ['core', 'peri', 'both']:
    a = pd.read_csv(REF / f'donor_composition_{region}.csv', dtype={'case_id': str})
    b = composition(region); COMP[region] = b
    j = a.merge(b, on=['case_id', 'phenotype'], suffixes=('_app', ''), how='outer', indicator=True)
    check('composition', f'{region}: same donor × phenotype rows', f'{(j._merge != "both").sum()} unmatched', (j._merge == 'both').all())
    d = max(np.abs(j[c + '_app'] - j[c]).max() for c in ['cells', 'total_cells', 'proportion', 'n_objects'])
    check('composition', f'{region}: cells, totals, proportions, objects equal the app', f'max {d:.1e}', d < 1e-6)
    gap = b.groupby('case_id').agg(leaf=('cells', 'sum'), total=('total_cells', 'first'))
    note('composition', f'{region}: % of cells outside every leaf (unclassified), min–max over donors',
         f'{(100 * (1 - gap.leaf / gap.total)).min():.1f}–{(100 * (1 - gap.leaf / gap.total)).max():.1f}')

# %% [markdown]
# The card's default **Include** set leaves out the four endocrine types for intra and both, and
# Exocrine for peri and both (Exocrine is not a label in this release, so for peri nothing is left
# out). Shown proportions are cells / the donor's cells of the included phenotypes. Bars are ordered
# by status, then Beta-cell proportion (high to low), as the card's default order.

# %%
ENDO = list(ENDOCRINE_TYPES)
omit = {'core': ENDO, 'peri': ['Exocrine'], 'both': ENDO + ['Exocrine']}
# Owner rules (pubapp_common.py): peri endocrine cells are a proximity measure, not a cell type; the
# Vascular label (82 subtype-undetermined cells) is unclassified.
check('composition', 'the card\'s default peri Include set leaves out peri endocrine cells (not a cell type)',
      f'peri leaves out {omit["peri"]}', set(ENDO) <= set(omit['peri']))
note('composition', 'Exocrine present among the leaves', 'Exocrine' in set(leaves.label))
# The card stacks these shares; here each phenotype has its own panel and its own y-scale, so small
# shares stay readable. Two views per region: (a) what the card shows with its default Include set
# (% of the donor's cells of the included phenotypes), and (b) the notebooks' view under the owner's
# rules: % of the donor's cells in the region, unclassified included, with the 82 Vascular cells counted
# as unclassified and peri endocrine cells (any endocrine label in the peri band) left out of numerator and
# denominator. Peri endocrine cells are drawn separately afterwards as a proximity measure.
# Phenotypes with 0 cells in every donor are listed instead of drawn.
def composition_panels(P, title, status_of):
    empty = [c for c in P.columns if (P[c] == 0).all()]
    head = [c for c in ENDO if c in P and c not in empty]
    tail = [c for c in ['unclassified'] if c in P and c not in empty]
    mid = P.drop(columns=head + tail + empty).mean().sort_values(ascending=False).index.tolist()
    panels = head + mid + tail
    fig, axes = panel_grid(len(panels), ncols=4, w=5.2, h=2.9)
    for ax, ph in zip(axes, panels):
        donor_bars(ax, P[ph], status_of); ax.set_title(ph, fontsize=10)
    for ax in axes[::4]: ax.set_ylabel('% of cells')
    status_legend(fig)
    fig.suptitle(title + ' — each panel on its own scale' + (f'; no cells in any donor: {", ".join(empty)}' if empty else ''),
                 x=.01, ha='left', fontsize=11)
    plt.tight_layout(rect=(0, 0, 1, .95)); plt.show()

# peri endocrine cells per donor, every endocrine label (the four types and 'Endocrine', subtype undetermined)
pe = comp.assign(n=comp.peri_prop_All_endocrine_cells.fillna(0) * comp.total_cells_peri.fillna(0),
                 t=comp.total_cells_peri.fillna(0)).groupby('case_id')[['n', 't']].sum()
five = sum(comp[f'peri_prop_{c}'].fillna(0) for c in ['Beta_cell', 'Alpha_cell', 'Delta_cell', 'CHGAplus_hormone-negative', 'Endocrine'])
check('composition', 'peri_prop_All_endocrine_cells = Beta + Alpha + Delta + CHGA+ + Endocrine (per object)',
      f'max |Δ| {np.abs(five - comp.peri_prop_All_endocrine_cells.fillna(0)).max():.1e}', np.allclose(five, comp.peri_prop_All_endocrine_cells.fillna(0)))
check('composition', 'peri cells per donor = the card\'s peri denominator', '',
      np.allclose(pe.t, COMP['peri'].groupby('case_id').total_cells.first().reindex(pe.index)))

for region in ['core', 'peri', 'both']:
    b = COMP[region]
    beta = b[b.phenotype == 'Beta cell'].set_index('case_id').proportion
    order = (b[['case_id', 'donor_status']].drop_duplicates()
             .assign(s=lambda d: d.donor_status.map({s: i for i, s in enumerate(STATUSES)}), beta=lambda d: -beta.reindex(d.case_id).fillna(1).values)
             .sort_values(['s', 'beta']).case_id.tolist())
    status_of = b.drop_duplicates('case_id').set_index('case_id').donor_status
    t = b[~b.phenotype.isin(omit[region])].copy()
    t['proportion'] = 100 * t.cells / t.groupby('case_id').cells.transform('sum')
    shown = t.pivot(index='case_id', columns='phenotype', values='proportion').reindex(order).fillna(0)
    left_out = sorted(set(b.phenotype) & set(omit[region]))
    composition_panels(shown, f'{region}: (a) as the card shows it, default Include set'
                       + (f' (left out: {", ".join(left_out)})' if left_out else ' (no phenotype left out; unclassified cells excluded)'), status_of)
    # (b) owner's rules
    cells_ = b.pivot(index='case_id', columns='phenotype', values='cells').reindex(order).fillna(0)
    total = b.groupby('case_id').total_cells.first().reindex(order)
    if region in ('peri', 'both'):
        peri_endo = COMP['peri'][COMP['peri'].phenotype.isin(ENDO)].pivot(index='case_id', columns='phenotype', values='cells').reindex(order).fillna(0)
        cells_[ENDO] = cells_[ENDO] - peri_endo[ENDO]
        total = total - pe.n.reindex(order)
    cells_ = cells_.drop(columns=[c for c in NOT_A_CLASS if c in cells_])
    if region == 'peri':
        cells_ = cells_.drop(columns=ENDO)
    P = cells_.div(total, axis=0) * 100
    P['unclassified'] = 100 - P.sum(axis=1)
    composition_panels(P, f'{region}: (b) % of the donor\'s {region} cells, unclassified included (Vascular counted as unclassified'
                       + ('; peri endocrine cells left out' if region != 'core' else '') + ')', status_of)
    if region == 'peri':
        fig, ax = plt.subplots(figsize=(8, 3.2))
        donor_bars(ax, (100 * pe.n / pe.t).reindex(order), status_of)
        ax.set(ylabel='% of peri cells', title=PERI_ENDOCRINE_TITLE); ax.title.set_fontsize(10)
        status_legend(fig); plt.tight_layout(rect=(0, 0, 1, .9)); plt.show()
        note('composition', 'peri endocrine cells, % of peri cells per donor (min / median / max)',
             [round(float(x), 2) for x in (100 * pe.n / pe.t).describe()[['min', '50%', 'max']]])

# %% [markdown]
# ## 2. Endocrine objects per donor
#
# The census row of each donor is compared with (a) the objects in `islets.parquet`, (b) the
# donor's `Tissue` polygon in `geometry/<case>.gpkg` (area in µm² from pixels at 0.3774 µm),
# (c) the `EndocrineSingle` polygons, and (d) the reconciliation identities the app enforces in
# `read_object_counts()` before it shows the card.

# %%
oc = pd.read_csv(DATA / 'endocrine_objects_by_donor.csv', dtype={'case_id': str})
app_oc = pd.read_csv(REF / 'object_counts.csv', dtype={'case_id': str})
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
note('object counts', 'Islet / Cluster polygons per object in the geometry (core + band)',
     f'{(j.islet_polys / j.islets).unique().round(3).tolist()} / {(j.cluster_polys / j.clusters).unique().round(3).tolist()}')
for k in ['islets', 'clusters', 'singles']:
    check('object counts', f'{k}_per_mm2 = {k} / tissue area', f'{np.abs(j[k + "_per_mm2"] - j[k] / j.tissue_area_mm2).max():.1e}',
          np.allclose(j[k + '_per_mm2'], j[k] / j.tissue_area_mm2))
V33 = ['singles_Beta_cell', 'singles_Alpha_cell', 'singles_Delta_cell', 'singles_CHGAplus_hormone-negative',
       'singles_Endocrine_subtype_undetermined', 'singles_other_supported_lineage', 'singles_unresolved_identity',
       'singles_panel_undetected', 'singles_missing_identity', 'singles_multiple_eligible_cells', 'singles_no_eligible_cells']
ids = {'Σ census categories = singles': (j[V33].sum(1) == j.singles),
       'singles = with eligible cells + no eligible cells': (j.singles == j.singles_with_eligible_cells + j.singles_no_eligible_cells),
       'with eligible cells = one + multiple': (j.singles_with_eligible_cells == j.singles_one_eligible_cell + j.singles_multiple_eligible_cells),
       'with eligible cells = with nuclei + without nuclei': (j.singles_with_eligible_cells == j.singles_with_eligible_nuclei + j.singles_with_eligible_cells_without_eligible_nuclei)}
for k, v in ids.items(): check('object counts', k, int((~v).sum()), v.all())
note('object counts', 'Singles with a named endocrine type / all Singles', f'{int(j[V33[:4]].sum().sum())} / {int(j.singles.sum())}')
order = j.assign(s=j.donor_status.map({s: i for i, s in enumerate(STATUSES)})).sort_values(['s', 'islets_per_mm2']).index
cats = [c for c in V33 if j[c].sum() > 0]
fig, axes = panel_grid(2 + len(cats), ncols=4, w=5.2, h=2.9)
for ax, k in zip(axes[:2], ['islets_per_mm2', 'clusters_per_mm2']):
    donor_bars(ax, j.loc[order, k], j.donor_status); ax.set(title=k.replace('_', ' '), ylabel='per mm² of tissue')
for ax, c in zip(axes[2:], cats):
    donor_bars(ax, j.loc[order, c], j.donor_status); ax.set_title(f'Singles: {c.replace("singles_", "")}', fontsize=10)
    ax.set_ylabel('Singles')
status_legend(fig)
fig.suptitle('Islets and Clusters per mm², and Singles by census category (the card shows the first four; '
             f'{len(V33) - len(cats)} empty categor{"y" if len(V33) - len(cats) == 1 else "ies"} omitted) — each panel on its own scale', x=.01, ha='left', fontsize=11)
plt.tight_layout(rect=(0, 0, 1, .95)); plt.show()
display(j[['donor_status', 'tissue_area_mm2', 'tissue_parts', 'islets', 'clusters', 'singles', 'islets_per_mm2', 'clusters_per_mm2', 'singles_per_mm2']].round(3))

# %% [markdown]
# ## 3. Donor endpoints of the cohort workbook
#
# Served unclassified % = cells with an unclassified label / all cells, among the whole-tissue cells
# with `edge_adjusted_physical_eligible` (from `spatial/cell_distance.parquet`); the app checks that
# its denominator equals the registered one. CHGA+ hormone-negative % is used as registered.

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
vasc = q[q.phenotype.isin(NOT_A_CLASS)].groupby('case_id').n.sum().reindex(cen.index, fill_value=0)
note('endpoints', f'unclassified % with the {", ".join(NOT_A_CLASS)} cells added (owner rule): + pp per donor, max; cells added in total',
     f'{(100 * vasc / cen.cells).max():.4f} pp; {int(vasc.sum())} cells')
byl = q[q.phenotype.isin(UNCLASSIFIED)].pivot_table(index='case_id', columns='phenotype', values='n', fill_value=0)
byl = byl.div(cen.cells, axis=0) * 100
fig, axes = plt.subplots(1, 3, figsize=(19, 5))
for ax, (name, v) in zip(axes[:2], [('unclassified', mine), ('chga_hormone_negative', c_srv.xs('chga_hormone_negative', level='endpoint'))]):
    st = u.donor_status.reindex(v.index)
    for i, s in enumerate(STATUSES, 1):
        vv = v[st == s].sort_index(key=lambda x: x.astype(int))
        ax.scatter(i + np.linspace(-.32, .32, len(vv)), vv, s=70, color=STATUS_COLOR[s], edgecolor='#333')
    ax.set_xticks([1, 2, 3], STATUSES); ax.set(ylabel='cells (%)', title=f'served {name} % per donor')
axes[2].scatter(u.percent, mine, c=[STATUS_COLOR[s] for s in u.donor_status], s=60, edgecolor='#333')
lim = [0, max(mine.max(), u.percent.max()) * 1.05]; axes[2].plot(lim, lim, color=MUTED, lw=1)
axes[2].set(xlabel='registered unclassified %', ylabel='served unclassified % (recount)', title='registered vs served')
plt.tight_layout(); plt.show()
print('unclassified cells by label, % of eligible whole-tissue cells'); display(byl.round(2))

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
ax.set(xlabel='difference of donor means (pp), Welch 95 % CI', title='served donor contrasts'); ax.invert_yaxis()
plt.tight_layout(); plt.show()

# %%
summarize_checks('22 Plot donor cards')
