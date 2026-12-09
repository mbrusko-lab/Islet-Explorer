# %% [markdown]
# # 12 · Trajectory tab: composition UMAPs and the PAGA layout panels
#
# **Composition UMAPs** (`traj_umap_donor`, `traj_umap_feature`). Both panels draw the 2,039
# fitted objects at the registered composition-UMAP coordinates (`umap1`, `umap2` in
# `workbook_object_scores.csv`), colored by disease state, donor, final Leiden cluster
# (resolution 0.8), intra area or one of the four endocrine fractions. The UMAP and Leiden
# graph were fitted upstream on the 4,635 composition objects' endocrine proportions, with
# no donor correction (`summary/embedding_metadata.json`).
#
# **PAGA layout** (`paga_layout`, `paga_layout_right`, off until "Show layout" is checked).
# Registered ForceAtlas2 positions (`paga_x`, `paga_y`) of a 15-nearest-neighbour graph on
# the two half-scores, with 26 Leiden clusters at resolution 1.0. The app moves overlapping
# markers apart for display only (at most 2 % of the longer axis span). Its donor fields come
# from `donor_metadata.csv`.
#
# Checks: coordinates against the H5AD, cluster labels against the H5AD Leiden columns,
# the Leiden stability record, and the display displacement re-implemented and compared with
# the app's own output.

# %%
import sys; sys.path.insert(0, '.')
from pubapp_common import *
import anndata
ready = json.loads((DATA / 'workbook_ready.json').read_text())
emb = json.loads((DATA / 'summary/embedding_metadata.json').read_text())
obj_all = pd.read_csv(DATA / 'workbook_object_scores.csv', low_memory=False)
obj_all['case_id'] = obj_all.case_id.astype(str)
obj_all['fitted'] = obj_all.fitted.astype(str).str.lower().eq('true')
obj_all['islet_id'] = obj_all.case_id + '_' + obj_all.object_key
obj = obj_all[obj_all.fitted].copy()
ad = anndata.read_h5ad(DATA / 'adata_ins_root.h5ad')
obs = ad.obs.copy(); obs['umap1'], obs['umap2'] = ad.obsm['X_umap'][:, 0], ad.obsm['X_umap'][:, 1]
obs = obs.set_index(obs.combined_islet_id.astype(str))
REF = app_reference('trajectory')
app_umap = pd.read_csv(REF / 'traj_umap_rows.csv', low_memory=False)
app_paga = pd.read_csv(REF / 'traj_paga_positions.csv', low_memory=False)
print(json.dumps({k: v for k, v in emb.items() if not isinstance(v, (dict, list))}, indent=1)[:1500])

# %% [markdown]
# ## 1. Composition embedding: objects and coordinates

# %%
ce = emb.get('composition_embedding', emb)
in_emb = obs.in_composition_embedding.astype(str).str.lower().eq('true')
check('embedding', 'objects in the composition embedding = composition objects', int(in_emb.sum()),
      in_emb.sum() == len(obj_all) == ready['n_composition_objects'])
o = obs.loc[obj_all.islet_id]
d = np.hypot(o.umap1.to_numpy() - obj_all.umap1.to_numpy(), o.umap2.to_numpy() - obj_all.umap2.to_numpy())
check('embedding', 'registered umap1/umap2 = H5AD X_umap', f'{d.max():.1e}', d.max() < 1e-6)
d2 = np.hypot(o.leiden_umap_1.to_numpy(float) - obj_all.umap1.to_numpy(), o.leiden_umap_2.to_numpy(float) - obj_all.umap2.to_numpy())
check('embedding', 'registered UMAP = H5AD obs leiden_umap_1/2', f'{d2.max():.1e}', d2.max() < 1e-6)
lc = o['leiden_0.8'].astype(str).to_numpy() == obj_all.leiden_cluster.astype(str).to_numpy()
check('embedding', 'registered leiden_cluster = H5AD leiden_0.8', f'{lc.mean():.1%}', lc.all())
au = app_umap.assign(case_id=app_umap.case_id.astype(str)).set_index('object_uuid').loc[obj.object_uuid]
check('embedding', 'app UMAP rows = the 2,039 fitted objects, same coordinates', len(au),
      len(au) == len(obj) and np.allclose(au.umap1, obj.umap1) and np.allclose(au.umap2, obj.umap2))

fig, axes = plt.subplots(1, 3, figsize=(17, 5.2))
axes[0].scatter(obj_all.umap1[~obj_all.fitted], obj_all.umap2[~obj_all.fitted], s=3, color='#dddddd', label='not fitted (no intra β)')
for s in STATUSES:
    m = obj.donor_status == s
    axes[0].scatter(obj.umap1[m], obj.umap2[m], s=4, color=STATUS_COLOR[s], label=s, alpha=.7)
axes[0].set(title='fitted objects on the composition UMAP', aspect='equal'); axes[0].legend(fontsize=7, markerscale=3)
LEIDEN = ['#1f77b4', '#ff7f0e', '#66c2a5', '#d62728', '#8da0cb', '#8c564b', '#e377c2', '#7f7f7f', '#bcbd22', '#17becf',
          '#aec7e8', '#ffbb78', '#98df8a', '#ff9896', '#9467bd', '#c49c94', '#f7b6d2', '#c7c7c7', '#dbdb8d', '#9edae5']
levels = sorted(obj_all.leiden_cluster.astype(int).unique())
for k in levels:
    m = obj.leiden_cluster.astype(int) == k
    axes[1].scatter(obj.umap1[m], obj.umap2[m], s=4, color=LEIDEN[levels.index(k) % 20], label=str(k))
axes[1].set(title='final Leiden cluster (resolution 0.8)', aspect='equal'); axes[1].legend(fontsize=6, ncols=2, markerscale=3)
sc = axes[2].scatter(obj.umap1, obj.umap2, s=4, c=obj.frac_beta, cmap='inferno', vmin=0, vmax=1)
axes[2].set(title='β share (frac_beta, default right panel)', aspect='equal'); plt.colorbar(sc, ax=axes[2])
plt.tight_layout(); plt.show()

# %% [markdown]
# ### Each color field the panels offer
#
# `frac_*` are fractions (0–1) of the typed intra endocrine cells; `area_um2` is the intra
# area. The 11-stop inferno scale runs over [0, 1] for fractions and the data range for area.

# %%
fields = ['frac_alpha', 'frac_beta', 'frac_delta', 'frac_chga', 'area_um2']
fig, axes = plt.subplots(1, 5, figsize=(22, 4.4))
for ax, f in zip(axes, fields):
    v = np.log10(obj[f]) if f == 'area_um2' else obj[f]
    sc = ax.scatter(obj.umap1, obj.umap2, s=3, c=v, cmap='inferno', vmin=None if f == 'area_um2' else 0, vmax=None if f == 'area_um2' else 1)
    ax.set(title=f + (' (log10, display here only)' if f == 'area_um2' else ''), aspect='equal', xticks=[], yticks=[])
    plt.colorbar(sc, ax=ax, shrink=.8)
plt.tight_layout(); plt.show()
check('fields', 'four endocrine fractions in [0, 1]', 'all', ((obj[fields[:4]] >= 0) & (obj[fields[:4]] <= 1)).all().all())
check('fields', 'area_um2 positive', float(obj.area_um2.min()), (obj.area_um2 > 0).all())

# donors per UMAP region: how the 20 donors spread over the embedding
fig, axes = plt.subplots(4, 5, figsize=(18, 13), sharex=True, sharey=True)
order = sorted(obj.case_id.unique(), key=lambda d: (STATUSES.index(obj.loc[obj.case_id == d, 'donor_status'].iloc[0]), int(d)))
for ax, dnr in zip(axes.flat, order):
    m = obj.case_id == dnr; s = obj.loc[m, 'donor_status'].iloc[0]
    ax.scatter(obj.umap1, obj.umap2, s=1, color='#e6e6e6')
    ax.scatter(obj.umap1[m], obj.umap2[m], s=4, color=STATUS_COLOR[s])
    ax.set_title(f'{dnr} ({s}) n={m.sum()}', fontsize=9); ax.set(xticks=[], yticks=[])
plt.tight_layout(); plt.show()

# %% [markdown]
# ## 2. Leiden clusters: composition and stability record
#
# `workbook_leiden_stability.csv` records adjusted Rand indices between the selected
# clustering and perturbed refits at each resolution; the selected resolution is flagged.
# Each cluster's donor count and state mix are shown for the fitted objects and for all
# composition objects.

# %%
stab = pd.read_csv(DATA / 'workbook_leiden_stability.csv')
sel = stab.loc[stab.selected.astype(str).str.lower().eq('true'), 'resolution'].unique()
check('leiden', 'exactly one selected resolution, = ready.selected_resolution', sel.tolist(),
      len(sel) == 1 and float(sel[0]) == float(ready['selected_resolution']))
fig, axes = plt.subplots(1, 2, figsize=(14, 4.2))
for k, (res, g) in enumerate(stab.groupby('resolution')):
    for j, (pert, gg) in enumerate(g.groupby('perturbation')):
        axes[0].scatter(np.full(len(gg), k) + (j - 1) * .15, gg.ari, s=10, label=pert if k == 0 else None,
                        color=['#4477AA', '#CC6633', '#228833', '#AA3377'][j % 4])
axes[0].set(xticks=range(stab.resolution.nunique()), xticklabels=sorted(stab.resolution.unique()), xlabel='resolution',
            ylabel='ARI vs reference', title='Leiden stability record'); axes[0].legend(fontsize=7)
tab = obj_all.groupby(['leiden_cluster', 'donor_status']).size().unstack(fill_value=0).reindex(columns=STATUSES)
tab = tab.loc[sorted(tab.index, key=int)]
nd = obj_all.groupby('leiden_cluster').case_id.nunique().loc[tab.index]
top = obj_all.groupby('leiden_cluster').case_id.agg(lambda s: s.value_counts(normalize=True).iloc[0]).loc[tab.index]
axes[1].bar(range(len(tab)), tab.sum(1), color=INK)
for i, (n_, t_) in enumerate(zip(nd, top)):
    axes[1].text(i, tab.sum(1).iloc[i], f'{n_}d\n{t_:.0%}', ha='center', va='bottom', fontsize=6)
axes[1].set(xticks=range(len(tab)), xticklabels=tab.index, ylabel='objects', title='objects per cluster (donors; top-donor share)')
plt.tight_layout(); plt.show()
# State mix per cluster, one panel per status (own scale), instead of stacked shares. Dashed line: the
# status's share of all composition objects.
fig, axes = panel_grid(len(STATUSES), ncols=3, w=5.6, h=3.4)
overall = tab.sum() / tab.values.sum()
for ax, st in zip(axes, STATUSES):
    ax.bar(range(len(tab)), 100 * tab[st] / tab.sum(1), color=STATUS_COLOR[st], width=.8)
    ax.axhline(100 * overall[st], color=INK, ls='--', lw=.8)
    ax.set(xticks=range(len(tab)), xticklabels=tab.index, xlabel='Leiden cluster', ylabel='% of the cluster\'s objects',
           title=f'{st} share per cluster (all composition objects)')
plt.tight_layout(); plt.show()
stab.groupby(['resolution', 'perturbation']).ari.describe()

# %% [markdown]
# ## 3. PAGA layout: registered positions and display displacement

# %%
check('paga', 'registered PAGA clusters = ready.display_graph.n_clusters', obj.paga_cluster.nunique(),
      obj.paga_cluster.nunique() == ready['display_graph']['n_clusters'])
ap = app_paga.set_index('object_uuid').loc[obj.object_uuid]
check('paga', 'app base positions = registered paga_x/paga_y', 'all',
      np.allclose(ap.base_fa_1, obj.paga_x) and np.allclose(ap.base_fa_2, obj.paga_y))

def display_positions(x, y, ids):
    idx = np.lexsort((np.array([s.encode() for s in ids], dtype=object), x))
    origin = np.column_stack([x[idx], y[idx]])
    span = max(np.ptp(origin[:, 0]), np.ptp(origin[:, 1]))
    gap, max_move = .0105 * span, .02 * span
    reach = gap + 2 * max_move
    n = len(origin)
    counts = np.searchsorted(origin[:, 0], origin[:, 0] + reach, side='right') - np.arange(1, n + 1)
    left = np.repeat(np.arange(n), counts)
    right = left + np.concatenate([np.arange(1, c + 1) for c in counts]) if counts.sum() else left
    within = ((origin[right] - origin[left]) ** 2).sum(1) <= reach ** 2
    left, right = left[within], right[within]
    xy = origin.copy(); steps = 0
    eps = np.finfo(float).eps
    for steps in range(1, 101):
        delta = xy[right] - xy[left]
        dist = np.sqrt((delta ** 2).sum(1))
        active = dist < gap - gap * .001
        if not active.any():
            break
        a, b, dist = left[active], right[active], dist[active]
        direction = delta[active] / np.maximum(dist, eps)[:, None]
        tied = dist == 0
        if tied.any():
            ang = (((a[tied] + 1) * .61803398875 + (b[tied] + 1) * .41421356237) % 1) * 2 * np.pi
            direction[tied] = np.column_stack([np.cos(ang), np.sin(ang)])
        push = direction * (.52 * (gap - dist))[:, None]
        ids_ = np.concatenate([a, b])
        shift = np.zeros_like(xy)
        np.add.at(shift, ids_, np.vstack([-push, push]))
        k = np.bincount(ids_, minlength=n)
        moved = k > 0
        offset = xy - origin
        offset[moved] += shift[moved] / np.sqrt(k[moved])[:, None]
        offset *= np.minimum(1, max_move / np.maximum(np.sqrt((offset ** 2).sum(1)), eps))[:, None]
        xy = origin + offset
    out = np.empty_like(xy); out[idx] = xy
    return out, dict(span=span, gap=gap, max_move=max_move, pairs=len(left), steps=steps)

pos, info = display_positions(obj.paga_x.to_numpy(float), obj.paga_y.to_numpy(float), obj.islet_id.tolist())
print(info)
dd = np.hypot(pos[:, 0] - ap.fa_1.to_numpy(), pos[:, 1] - ap.fa_2.to_numpy())
check('paga', 'display positions re-implemented = app positions', f'{dd.max():.1e} layout units', dd.max() < 1e-6 * info['span'])
shift = np.hypot(pos[:, 0] - obj.paga_x, pos[:, 1] - obj.paga_y)
check('paga', 'no marker moves more than 2 % of the span', f'max {shift.max():.1f} of {info["max_move"]:.1f}',
      shift.max() <= info['max_move'] * (1 + 1e-9))

fig, axes = plt.subplots(1, 3, figsize=(18, 5.5))
pal = plt.get_cmap('tab20')
for k, c in enumerate(sorted(obj.paga_cluster.astype(int).unique())):
    m = obj.paga_cluster.astype(int) == c
    axes[0].scatter(obj.paga_x[m], obj.paga_y[m], s=3, color=pal(k % 20))
axes[0].set(title='registered positions by PAGA cluster (26)', aspect='equal', xticks=[], yticks=[])
sc = axes[1].scatter(pos[:, 0], pos[:, 1], s=3, c=obj.pseudotime_rank, cmap='inferno')
axes[1].set(title='display positions, colored by pseudotime (default left)', aspect='equal', xticks=[], yticks=[])
plt.colorbar(sc, ax=axes[1], shrink=.8)
axes[2].hist(shift / info['span'] * 100, bins=50, color=INK)
axes[2].set(xlabel='display shift (% of longer span)', ylabel='objects', title='how far each marker moved')
plt.tight_layout(); plt.show()

fig, axes = plt.subplots(1, 3, figsize=(18, 5.5))
for s in STATUSES:
    m = (obj.donor_status == s).to_numpy()
    axes[0].scatter(pos[m, 0], pos[m, 1], s=3, color=STATUS_COLOR[s], label=s)
axes[0].legend(markerscale=4); axes[0].set(title='by disease state (default right)', aspect='equal', xticks=[], yticks=[])
for ax, f in zip(axes[1:], ['score_endocrine', 'score_immune']):
    sc = ax.scatter(pos[:, 0], pos[:, 1], s=3, c=obj[f], cmap='inferno'); plt.colorbar(sc, ax=ax, shrink=.8)
    ax.set(title=f, aspect='equal', xticks=[], yticks=[])
plt.tight_layout(); plt.show()

# %% [markdown]
# ## 4. Donor fields on the PAGA panels
#
# The panels can color by donor demographics and clinical history from `donor_metadata.csv`.
# The app sets HbA1c ≤ 0 to NA, draws censored C-peptide and missing values in a separate grey
# trace, and shows T1D duration as "Not applicable" for ND and Aab+ donors.

# %%
meta = donor_metadata(); meta['case_id'] = meta.case_id.astype(str)
check('donor fields', 'every fitted donor has a metadata row', obj.case_id.nunique(), set(obj.case_id) <= set(meta.case_id))
num = ['age_years_npod', 'height_cm', 'weight_kg', 'BMI', 'BMI_percentile', 'HbA1c_percent', 'C_peptide_ng_mL',
       't1d_duration_years', 'admission_glucose_mg_dL', 'peak_glucose_mg_dL', 'n_aab']
mm = meta.set_index('case_id')
st_of = obj.groupby('case_id').donor_status.first()
mm = mm.loc[st_of.index]
avail = pd.DataFrame({c: mm[c].notna() for c in num}).T
note('donor fields', 'HbA1c values ≤ 0 (shown as NA)', int((mm.HbA1c_percent <= 0).sum()))
note('donor fields', 'censored C-peptide donors', mm.index[mm.C_peptide_censored.astype(str).str.lower().eq('true')].tolist())
fig, ax = plt.subplots(figsize=(12, 4))
order = sorted(mm.index, key=lambda d: (STATUSES.index(st_of[d]), int(d)))
ax.imshow(avail[order].astype(float), cmap=plt.matplotlib.colors.ListedColormap(['#f0f0f0', '#4d4d4d']), aspect='auto')
ax.set(xticks=range(len(order)), xticklabels=order, yticks=range(len(num)), yticklabels=num,
       title='donor field available (dark) per donor')
for t, d in zip(ax.get_xticklabels(), order):
    t.set_color(STATUS_COLOR[st_of[d]]); t.set_rotation(90)
ax.grid(False); plt.show()

# %%
summarize_checks('12 UMAP and PAGA')
