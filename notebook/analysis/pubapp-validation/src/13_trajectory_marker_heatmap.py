# %% [markdown]
# # 13 · Trajectory tab: multi-feature expression along pseudotime
#
# `traj_multi_heatmap` bins the fitted objects (1,876 on this release) into equal-width bins of
# the pseudotime range (20 by default, 10–40 selectable). For each selected marker it computes
# the subject-weighted mean of the objects' intra marker means in each bin, z-scores the bin
# means across bins (sample SD) and clamps z to ±2.5. Rows: INS, GCG, SST, then immune
# markers, then the rest in panel order. No clustering.
#
# Here: the binning, every bin mean and z for all 31 markers at 20 and 10 bins, against the
# app's own output, plus the intermediate plots — objects and subjects per bin, raw per-object
# values behind each row, and how much each row depends on single subjects.

# %%
import sys; sys.path.insert(0, '.')
from pubapp_common import *
import anndata
obj = pd.read_csv(DATA / 'workbook_object_scores.csv', low_memory=False)
obj = obj[obj.fitted.astype(str).str.lower().eq('true')].copy()
obj['case_id'] = obj.case_id.astype(str); obj['islet_id'] = obj.case_id + '_' + obj.object_key
ad = anndata.read_h5ad(DATA / 'adata_ins_root.h5ad')
Xm = pd.DataFrame(np.asarray(ad.X, dtype=float), index=ad.obs.combined_islet_id.astype(str), columns=list(ad.var_names)).loc[obj.islet_id]
pt, w = obj.pseudotime_rank.to_numpy(), obj.donor_weight.to_numpy()
REF = app_reference('trajectory')
MARKERS = list(ad.var_names)
FRONT = ['INS', 'GCG', 'SST']; IMM = ['CD3e', 'CD4', 'CD8a', 'CD20', 'CD45', 'CD68', 'CD163', 'HLADR']
def row_order(sel):
    return [m for m in FRONT + IMM if m in sel] + [m for m in MARKERS if m in sel and m not in FRONT + IMM]

def heatmap(nb, markers=MARKERS):
    brks = np.linspace(pt.min(), pt.max(), nb + 1)
    b = np.clip(np.digitize(pt, brks[1:-1], right=True), 0, nb - 1)
    out = []
    for m in markers:
        v = Xm[m].to_numpy(); ok = np.isfinite(v) & np.isfinite(w)
        tw = np.bincount(b[ok], weights=w[ok], minlength=nb)
        mean = np.where(tw > 0, np.bincount(b[ok], weights=(w * v)[ok], minlength=nb) / np.where(tw > 0, tw, 1), np.nan)
        fin = np.isfinite(mean)
        if fin.sum() < 2:
            continue
        sd = np.std(mean[fin], ddof=1); sd = sd if np.isfinite(sd) and sd > 0 else 1
        z = np.clip((mean - mean[fin].mean()) / sd, -2.5, 2.5)
        out.append(pd.DataFrame(dict(marker=m, x=(brks[:-1] + brks[1:]) / 2, bin_mean=mean, z=z,
                                     n_islets=np.bincount(b[ok], minlength=nb))))
    return pd.concat(out, ignore_index=True), brks, b

# %% [markdown]
# ## 1. Recomputed bins and z against the app (20 and 10 bins)

# %%
for nb in (20, 10):
    mine, brks, b = heatmap(nb)
    app = pd.read_csv(REF / f'traj_multi_heatmap_{nb}bins.csv')
    for t in (mine, app):
        t['bin'] = t.groupby('marker').x.rank(method='first').astype(int)
    j = mine.merge(app, on=['marker', 'bin'], suffixes=('', '_app'), how='outer', indicator=True)
    check(f'{nb} bins', 'same markers and bins', j._merge.value_counts().to_dict(), (j._merge == 'both').all())
    check(f'{nb} bins', 'bin centres equal the app', f"{np.abs(j.x - j.x_app).max():.1e}", np.allclose(j.x, j.x_app, atol=1e-12))
    check(f'{nb} bins', 'bin means equal the app', f"{np.nanmax(np.abs(j.bin_mean - j.bin_mean_app)):.1e}",
          np.allclose(j.bin_mean, j.bin_mean_app, equal_nan=True, atol=1e-9))
    check(f'{nb} bins', 'clamped z equals the app', f"{np.nanmax(np.abs(j.z - j.z_app)):.1e}",
          np.allclose(j.z, j.z_app, equal_nan=True, atol=1e-9))
    check(f'{nb} bins', 'object counts per bin equal the app', 'all', (j.n_islets == j.n_islets_app).all())
H20, brks, b = heatmap(20)

# %% [markdown]
# ## 2. The heatmap as drawn (all 31 markers, 20 bins)

# %%
order = row_order(MARKERS)
Z = H20.pivot(index='marker', columns='x', values='z').loc[order]
fig, ax = plt.subplots(figsize=(13, .32 * len(order) + 1.2))
im = ax.imshow(Z, cmap=plt.matplotlib.colors.LinearSegmentedColormap.from_list('d', ['#2166ac', '#f7f7f7', '#b2182b']),
               vmin=-2.5, vmax=2.5, aspect='auto', extent=[brks[0], brks[-1], len(order) - .5, -.5])
ax.set(yticks=range(len(order)), yticklabels=order, xlabel='pseudotime (percentile)',
       title='Multi-Feature Expression Along Pseudotime (z of subject-weighted bin means, clamped ±2.5)')
ax.grid(False); plt.colorbar(im, ax=ax, shrink=.6); plt.show()
clamped = (H20.z.abs() >= 2.5 - 1e-12).groupby(H20.marker).sum()
note('heatmap', 'bins clamped at ±2.5 (marker: count)', clamped[clamped > 0].to_dict())

# %% [markdown]
# ## 3. What each bin rests on
#
# Objects and subjects per bin, and the largest single subject's share of the bin's weight.

# %%
dfb = obj.assign(bin=b)
nobj = dfb.groupby('bin').size().reindex(range(20), fill_value=0)
ndon = dfb.groupby('bin').case_id.nunique().reindex(range(20), fill_value=0)
topw = dfb.groupby(['bin', 'case_id']).donor_weight.sum().groupby('bin').apply(lambda s: s.max() / s.sum()).reindex(range(20))
mid = (brks[:-1] + brks[1:]) / 2
fig, axes = plt.subplots(1, 3, figsize=(16, 3.6))
axes[0].bar(mid, nobj, width=.045, color=INK); axes[0].set(title='objects per bin', xlabel='pseudotime')
axes[1].bar(mid, ndon, width=.045, color=INK); axes[1].set(title='subjects per bin', xlabel='pseudotime')
axes[2].bar(mid, topw, width=.045, color=REF_COLOR); axes[2].set(title='largest subject share of bin weight', xlabel='pseudotime', ylim=(0, 1))
plt.tight_layout(); plt.show()
st_bins = dfb.groupby(['bin', 'donor_status']).donor_weight.sum().unstack(fill_value=0).reindex(columns=STATUSES)
st_bins = st_bins.div(st_bins.sum(1), axis=0)
fig, ax = plt.subplots(figsize=(13, 2.8)); bottom = np.zeros(len(st_bins))
for s in STATUSES:
    ax.bar(mid[st_bins.index], st_bins[s], bottom=bottom, width=.045, color=STATUS_COLOR[s], label=s); bottom += st_bins[s].to_numpy()
ax.set(title='disease-state share of each bin\'s subject weight', xlabel='pseudotime', ylabel='share'); ax.legend(ncols=3)
plt.show()

# %% [markdown]
# ## 4. Per-object values behind the default rows
#
# Default selection: INS, GCG, SST, CHGA, CD45, CD31, panCK, B3TUBB. Grey dots are objects,
# the black line the subject-weighted bin mean, thin colored lines per-subject bin means
# (unweighted within the subject). The z-scored row hides the scale; this view shows it.

# %%
default = ['INS', 'GCG', 'SST', 'CD45', 'CD31', 'panCK', 'B3TUBB', 'CHGA']
fig, axes = plt.subplots(2, 4, figsize=(18, 7.5), sharex=True)
for ax, m in zip(axes.flat, row_order(default)):
    v = Xm[m].to_numpy()
    ax.scatter(pt, v, s=2, color='#cfcfcf')
    for d in obj.case_id.unique():
        mk = (obj.case_id == d).to_numpy() & np.isfinite(v)
        if mk.sum() < 3:
            continue
        g = pd.Series(v[mk]).groupby(b[mk]).mean()
        ax.plot(mid[g.index], g.values, lw=.6, alpha=.6, color=STATUS_COLOR[obj.donor_status[obj.case_id == d].iloc[0]])
    hm = H20[H20.marker == m]
    ax.plot(hm.x, hm.bin_mean, color=INK, lw=2.5)
    ax.set(title=m, ylabel='intra mean (0–1)')
fig.supxlabel('pseudotime (percentile)'); plt.tight_layout(); plt.show()

# %% [markdown]
# ## 5. Leave-one-subject-out sensitivity of the default rows
#
# For each subject left out, the bin means and z are recomputed (other subjects keep their
# weights; the app's weighting is per object and does not renormalise). The band is the
# range of z over the leave-one-out runs (one per subject); the line is the full-data z.

# %%
fig, axes = plt.subplots(2, 4, figsize=(18, 7), sharex=True, sharey=True)
for ax, m in zip(axes.flat, row_order(default)):
    v = Xm[m].to_numpy(); zs = []
    for d in obj.case_id.unique():
        keep = (obj.case_id != d).to_numpy() & np.isfinite(v)
        tw = np.bincount(b[keep], weights=w[keep], minlength=20)
        mean = np.bincount(b[keep], weights=(w * v)[keep], minlength=20) / np.where(tw > 0, tw, np.nan)
        fin = np.isfinite(mean)
        zs.append(np.clip((mean - mean[fin].mean()) / np.std(mean[fin], ddof=1), -2.5, 2.5))
    zs = np.array(zs)
    ax.fill_between(mid, np.nanmin(zs, 0), np.nanmax(zs, 0), color=REF_COLOR, alpha=.25)
    ax.plot(mid, H20[H20.marker == m].z, color=INK)
    ax.axhline(0, color=MUTED, lw=.8); ax.set(title=m, ylim=(-2.7, 2.7))
fig.supxlabel('pseudotime'); fig.supylabel('z (clamped)'); plt.tight_layout(); plt.show()

# %% [markdown]
# ## 6. Single-object influence on each bin
#
# A bin mean is Σ w·v / Σ w. An object's influence is its share w·v / Σ w·v of the bin's
# weighted sum. Objects of subjects with few fitted objects carry large weights, so one object
# can dominate a bin. The map shows the largest single-object share per marker and bin; the
# table lists, for every clamped cell of the heatmap, the object contributing most.

# %%
infl = np.full((len(order), 20), np.nan); rows = []
for i, m in enumerate(order):
    v = Xm[m].to_numpy(); ok = np.isfinite(v)
    contrib = pd.DataFrame(dict(bin=b[ok], c=(w * v)[ok], uuid=obj.object_uuid.to_numpy()[ok], case=obj.case_id.to_numpy()[ok],
                                key=obj.object_key.to_numpy()[ok], v=v[ok], w=w[ok]))
    tot = contrib.groupby('bin').c.transform('sum')
    contrib['share'] = np.where(tot > 0, contrib.c / tot, np.nan)
    contrib = contrib[contrib.share.notna()]
    top = contrib.loc[contrib.groupby('bin').share.idxmax()]
    infl[i, top.bin.to_numpy()] = top.share.to_numpy()
    zrow = H20[H20.marker == m].reset_index(drop=True)
    for _, t in top.iterrows():
        if abs(zrow.z[t.bin]) >= 2.5 - 1e-12:
            rows.append(dict(marker=m, bin=int(t.bin), z=zrow.z[t.bin], top_object=t.key, subject=t.case,
                             object_value=t.v, object_weight=t.w, share_of_bin_sum=t.share))
fig, ax = plt.subplots(figsize=(13, .32 * len(order) + 1.2))
im = ax.imshow(infl, cmap='Purples', vmin=0, vmax=1, aspect='auto', extent=[brks[0], brks[-1], len(order) - .5, -.5])
ax.set(yticks=range(len(order)), yticklabels=order, xlabel='pseudotime', title='largest single-object share of the bin\'s weighted sum')
ax.grid(False); plt.colorbar(im, ax=ax, shrink=.6); plt.show()
TOP = pd.DataFrame(rows).sort_values(['bin', 'share_of_bin_sum'], ascending=[True, False])
note('influence', 'clamped cells whose top object supplies > 50 % of the bin sum', int((TOP.share_of_bin_sum > .5).sum()))
note('influence', 'objects that top a clamped cell ((subject, object): cells)', TOP.groupby(['subject', 'top_object']).size().sort_values(ascending=False).head(8).to_dict())
display(TOP)

# %%
summarize_checks('13 marker heatmap')
