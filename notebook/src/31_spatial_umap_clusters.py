# %% [markdown]
# # 31 · Spatial tab: Islet-level UMAPs and the cluster card
#
# * **Islet-Level UMAPs** (two plots, each with its own *Colour by*): each fitted object at its workbook
#   UMAP position (`workbook_umap_data()`: `umap1`, `umap2`, `leiden_cluster`, `area_um2` and the four
#   typed-endocrine fractions from `workbook_object_scores.csv`, matched by subject and object key).
#   Default colours: left = final Leiden cluster, right = disease group (subject status).
# * **Cluster card – Composition**: for each Leiden cluster at the Data controls' resolution, the mean of
#   each checked cell type's intra proportion (`prop_*`) over the cluster's objects; the checked types are
#   the established cell types, and types whose mean is 0 in every cluster are dropped.
# * **Cluster card – Membership**: each cluster's objects by Subject Status (share of the cluster), or by
#   Subject; the number above each bar is the cluster's subject count.
#
# App reference: `export_spatial.R` (`spatial_umap_rows()`, `cluster_composition_plot()` traces,
# `cluster_membership_data()`).

# %%
import sys; sys.path.insert(0, '.')
from pubapp_common import *
REF = app_reference('spatial')
leiden_col = pd.read_csv(REF / 'sp_leiden_columns.csv').query('default').leiden_columns.iloc[0]
U = pd.read_csv(REF / 'sp_umap_rows.csv', dtype={'Case ID': str, 'workbook_leiden': str, leiden_col: str})
app_cc = pd.read_csv(REF / 'sp_cluster_composition.csv', dtype={'cluster': str})
text = pd.read_csv(REF / 'sp_phenotype_text.csv'); label_of = dict(zip(text.text, text.label))
app_ms = pd.read_csv(REF / 'sp_membership_status.csv', dtype={'cluster': str})
app_md = pd.read_csv(REF / 'sp_membership_donors.csv', dtype={'cluster': str, 'top_donor': str})
filt = pd.read_csv(REF / 'sp_tissue_default_filter.csv')
comp = read_parquet('summary/islets.parquet'); comp['case_id'] = comp['Case ID'].astype(str)
ws = pd.read_csv(DATA / 'workbook_object_scores.csv', dtype={'case_id': str, 'leiden_cluster': str})
print(f'{len(U):,} objects in the UMAPs; {len(ws):,} workbook objects; resolution {leiden_col}')

# %% [markdown]
# ## 1. UMAP rows = the workbook's fitted coordinates
#
# Every workbook object, at its workbook coordinates, with its workbook cluster, area and fractions.
# The Data-controls resolution column in `islets.parquet` is compared with the workbook's final cluster.

# %%
W = ws.set_index(['case_id', 'object_key'])
Ui = U.set_index(['Case ID', 'islet_key']).rename_axis(['case_id', 'object_key'])
check('umap', 'UMAP objects = workbook objects (same keys)', f'{len(Ui)} vs {len(W)}',
      len(Ui) == len(W) and set(Ui.index) == set(W.index))
J = Ui.join(W, how='inner', rsuffix='_wb')
for a, b in (('.umap1', 'umap1'), ('.umap2', 'umap2'), ('area_um2', 'area_um2'), ('frac_alpha', 'frac_alpha'),
             ('frac_beta', 'frac_beta'), ('frac_delta', 'frac_delta'), ('frac_chga', 'frac_chga')):
    b = b + '_wb' if a == b else b
    d = np.nanmax(np.abs(J[a].astype(float) - J[b].astype(float)))
    check('umap', f'{a} = workbook {b}', f'max |Δ| {d:.1e}', d < 1e-9)
check('umap', 'final Leiden cluster = workbook leiden_cluster', '', (J.workbook_leiden == J.leiden_cluster).all())
check('umap', f'{leiden_col} in islets.parquet = the workbook cluster', '', (J[leiden_col] == J.workbook_leiden).all())
fsum = J[['frac_alpha', 'frac_beta', 'frac_delta', 'frac_chga']].sum(axis=1)
note('umap', 'objects whose four fractions sum to 1 / to 0', f'{int(np.isclose(fsum, 1).sum())} / {int(np.isclose(fsum, 0).sum())}')
# The fractions against the typed intra endocrine counts in islets.parquet
c4 = comp.set_index(['case_id', 'islet_key']).rename_axis(['case_id', 'object_key'])
cnt = c4[['prop_Alpha cell', 'prop_Beta cell', 'prop_Delta cell', 'prop_CHGA+ hormone-negative']].astype(float)
fr = cnt.div(cnt.sum(axis=1).replace(0, np.nan), axis=0).reindex(J.index)
d = np.nanmax(np.abs(fr.values - J[['frac_alpha', 'frac_beta', 'frac_delta', 'frac_chga']].values))
check('umap', 'fractions = the four endocrine intra proportions renormalised (islets.parquet)', f'max |Δ| {d:.1e}', d < 1e-9)
d = np.abs(J.frac_beta * J.n_typed_intra_endocrine - J.n_intra_beta).max()
check('umap', 'β fraction × typed intra endocrine cells = intra β cells (workbook)', f'max |Δ| {d:.1e}', d < 1e-6)
note('umap', 'typed intra endocrine cells per UMAP object (min / median / max)',
     f'{int(J.n_typed_intra_endocrine.min())} / {J.n_typed_intra_endocrine.median():.0f} / {int(J.n_typed_intra_endocrine.max())}')

# %% [markdown]
# ## 2. Leiden clusters
#
# Sizes and the status split of each cluster (membership by status), recomputed from the UMAP rows.

# %%
L = U.dropna(subset=[leiden_col])
by = L.groupby([leiden_col, 'Donor Status']).size().unstack(fill_value=0)[list(STATUSES)]
by.index = by.index.astype(int); by = by.sort_index()
sizes = by.sum(axis=1)
share = by.div(sizes, axis=0)
ms = app_ms.assign(cluster=app_ms.cluster.astype(int)).pivot(index='cluster', columns='status', values='share')[list(STATUSES)]
check('membership', 'status share of each cluster = the app', f'max |Δ| {np.abs(share - ms).max().max():.1e}',
      np.allclose(share, ms))
top = L.groupby(leiden_col)['Case ID'].agg(lambda s: s.value_counts().index[0]).rename(index=int)
topsh = L.groupby(leiden_col)['Case ID'].agg(lambda s: s.value_counts().iloc[0] / len(s)).rename(index=int)
nd = L.groupby(leiden_col)['Case ID'].nunique().rename(index=int)
md = app_md.assign(cluster=app_md.cluster.astype(int)).set_index('cluster').sort_index()
check('membership', 'objects, subjects, largest subject and its share per cluster = the app', '',
      (md.objects == sizes).all() and (md.donors == nd.reindex(md.index)).all() and np.allclose(md.top_donor_share, topsh.reindex(md.index)))
check('membership', 'largest subject per cluster = the app (ties excluded)', '',
      all(md.top_donor[c] == top[c] or np.isclose(topsh[c], (L[L[leiden_col].astype(int) == c]['Case ID'] == md.top_donor[c]).mean())
          for c in md.index))
T = pd.concat([sizes.rename('objects'), nd.rename('subjects'), top.rename('largest subject'), (100 * topsh).round(1).rename('its %'),
               (100 * share).round(1)], axis=1)
display(T)
note('membership', 'cluster sizes', sizes.tolist())

# %% [markdown]
# ## 3. Cluster composition
#
# Mean intra proportion of each checked cell type over the cluster's objects (default filter: every listed
# established type, see notebook 30). The intra proportions count the catch-all cells in their denominator,
# so the means of a cluster do not sum to 1; that remainder is reported as a number and not drawn.

# %%
labs = filt.phenotype[filt.default_checked].tolist()
check('composition', 'every checked cell type is an established type', sorted(set(np.array(labs)[~is_established(labs)])), is_established(labs).all())
cols = [f'prop_{l}' for l in labs if f'prop_{l}' in comp.columns]
C = comp[comp['Donor Status'].isin(STATUSES) & comp[leiden_col].notna()]
mean = C.groupby(C[leiden_col].astype(int))[cols].mean()
mean = mean.loc[:, mean.max() > 0]
mean.columns = [c[5:] for c in mean.columns]
app = app_cc.assign(label=app_cc.phenotype.map(label_of), cluster=app_cc.cluster.astype(int))
check('composition', 'every trace name maps to a label', app.label.isna().sum(), app.label.notna().all())
A = app.pivot(index='cluster', columns='label', values='mean_prop').sort_index()
check('composition', 'cell types drawn = cell types with a non-zero mean somewhere', sorted(set(A.columns) ^ set(mean.columns)),
      set(A.columns) == set(mean.columns))
d = np.nanmax(np.abs(A[mean.columns].values - mean.values))
check('composition', 'mean proportion per cluster × cell type = the app', f'max |Δ| {d:.1e}', d < 1e-12)
rest = 1 - mean.sum(axis=1)
note('composition', 'share of intra cells outside the drawn cell types (catch-all labels), mean per cluster (min–max)',
     f'{rest.min():.3f}–{rest.max():.3f}')

# %% [markdown]
# ## 4. Figures
#
# UMAPs coloured by every *Colour by* choice the app offers; the cluster composition; membership by
# Subject Status and by Subject.

# %%
groups = sorted(U[leiden_col].dropna().astype(int).unique())
gcol = dict(zip(groups, plt.cm.tab20(np.linspace(0, 1, len(groups)))))
fig, axes = plt.subplots(2, 4, figsize=(22, 10.5)); axes = axes.ravel()
kw = dict(s=6, linewidths=0, rasterized=True)
ax = axes[0]
for g in groups:
    d = U[U[leiden_col].astype(float) == g]; ax.scatter(d['.umap1'], d['.umap2'], color=gcol[g], **kw)
    ax.text(d['.umap1'].median(), d['.umap2'].median(), str(g), fontsize=9, weight='bold', ha='center')
ax.set_title(f'final Leiden cluster ({len(U):,} objects)')
ax = axes[1]
for s in STATUSES:
    d = U[U['Donor Status'] == s]; ax.scatter(d['.umap1'], d['.umap2'], color=STATUS_COLOR[s], label=s, **kw)
ax.legend(markerscale=3); ax.set_title('Disease group (subject status)')
ax = axes[2]
donors = status_order(U.rename(columns={'Case ID': 'cid'}), 'Donor Status', 'cid')
dc = dict(zip(donors, plt.cm.tab20(np.linspace(0, 1, len(donors)))))
for c in donors:
    d = U[U['Case ID'] == c]; ax.scatter(d['.umap1'], d['.umap2'], color=dc[c], label=c, **kw)
ax.legend(markerscale=3, fontsize=6, ncol=2); ax.set_title('Subject ID')
ax = axes[3]
sc = ax.scatter(U['.umap1'], U['.umap2'], c=np.log10(U.area_um2.clip(lower=1)), cmap='viridis', **kw)
plt.colorbar(sc, ax=ax, label='log10 intra area (µm²)'); ax.set_title('intra area (µm², log colour)')
for ax, f, lab in zip(axes[4:], ('frac_alpha', 'frac_beta', 'frac_delta', 'frac_chga'), ('α', 'β', 'δ', 'CHGA⁺ hormone-negative')):
    sc = ax.scatter(U['.umap1'], U['.umap2'], c=U[f], cmap='viridis', vmin=0, vmax=1, **kw)
    plt.colorbar(sc, ax=ax); ax.set_title(f'{lab} fraction of typed intra endocrine cells')
for ax in axes: ax.set_xticks([]); ax.set_yticks([]); ax.set(xlabel='UMAP 1', ylabel='UMAP 2')
plt.tight_layout(); plt.show()

# %% [markdown]
# ### Cluster composition and membership, one panel per category
#
# The app stacks these shares. Here each cell type, status and subject has its own panel and its own
# y-scale, so small shares stay readable. Composition: mean intra proportion of the cell type over the
# cluster's objects. Membership: the share of each cluster's objects from that status or subject; the
# dashed line is that status's or subject's share of all clustered objects.

# %%
xs = mean.index.astype(str)
fig, axes = panel_grid(len(mean.columns), ncols=5, w=4.2, h=2.8)
for ax, p in zip(axes, list(mean.columns)):
    ax.bar(xs, 100 * mean[p].values, color=INK, width=.8)
    ax.set_title(p, fontsize=10); ax.tick_params(axis='x', labelsize=8)
for ax in axes[::5]: ax.set_ylabel('mean intra %')
for ax in axes[-5:]: ax.set_xlabel('cluster')
fig.suptitle(f'mean cell-type composition by cluster ({leiden_col}) — each panel on its own scale', x=.01, ha='left', fontsize=11)
plt.tight_layout(rect=(0, 0, 1, .96)); plt.show()

fig, axes = panel_grid(4, ncols=4, w=4.6, h=3.2)
overall = by.sum() / by.values.sum()
for ax, st in zip(axes, STATUSES):
    ax.bar(xs, 100 * share[st].values, color=STATUS_COLOR[st], width=.8)
    ax.axhline(100 * overall[st], color=INK, ls='--', lw=.8)
    ax.set(title=f'{st}: share of the cluster\'s objects', xlabel='cluster', ylabel='%')
ax = axes[3]; ax.bar(xs, sizes.values, color=INK, width=.8)
for i, c in enumerate(sizes.index): ax.text(i, sizes[c], f'{nd[c]}s', ha='center', va='bottom', fontsize=7)
ax.set(title='objects per cluster (label: subjects)', xlabel='cluster', ylabel='objects')
fig.suptitle('membership by Subject Status (dashed: the status\'s share of all clustered objects)', x=.01, ha='left', fontsize=11)
plt.tight_layout(rect=(0, 0, 1, .93)); plt.show()

pv = L.assign(cl=L[leiden_col].astype(int)).groupby(['cl', 'Case ID']).size().unstack(fill_value=0)
overall_d = pv.sum() / pv.values.sum()
pv = pv.div(pv.sum(axis=1), axis=0)[donors]
status_of_donor = L.groupby('Case ID')['Donor Status'].first()
fig, axes = panel_grid(len(donors), ncols=5, w=4.2, h=2.6)
for ax, c in zip(axes, donors):
    ax.bar(pv.index.astype(str), 100 * pv[c].values, color=STATUS_COLOR[status_of_donor[c]], width=.8)
    ax.axhline(100 * overall_d[c], color=INK, ls='--', lw=.8)
    ax.set_title(f'{c} ({status_of_donor[c]})', fontsize=10); ax.tick_params(axis='x', labelsize=7)
for ax in axes[::5]: ax.set_ylabel('% of cluster')
for ax in axes[-5:]: ax.set_xlabel('cluster')
status_legend(fig)
fig.suptitle('membership by Subject (dashed: the subject\'s share of all clustered objects) — each panel on its own scale', x=.01, ha='left', fontsize=11)
plt.tight_layout(rect=(0, 0, 1, .95)); plt.show()

# %%
summarize_checks('31 · Spatial UMAPs and clusters')
