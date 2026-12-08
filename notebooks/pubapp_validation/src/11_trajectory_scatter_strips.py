# %% [markdown]
# # 11 · Trajectory tab: the scatter, its trend lines and the status strips
#
# The scatter plots one value per fitted object (y) against its registered pseudotime (x).
# The y value comes from one of three modes:
#
# | mode | value | source |
# |---|---|---|
# | fraction (default) | 100 × numerator / denominator for one of 30 registered classes | `barlow_islet_features.csv` |
# | ratio | log1p(cells of a type / max(typed intra endocrine cells, 1)) | `barlow_islet_features.csv` |
# | marker | mean marker value of the intra cells (0–1) | `adata_ins_root.h5ad` X |
#
# The trend lines are R `loess` (span 0.75, degree 2, weights = donor weight), overall and
# per disease state. The three strips under the scatter show, per state, the share of the
# state's donor weight that falls in each of 25 equal bins of the axis.
#
# Every value is recomputed here in Python and compared with what the app's own R code
# produced on this data root (`app_reference/export_trajectory.R`, run under
# `shiny::testServer`).

# %%
import sys; sys.path.insert(0, '.')
from pubapp_common import *
import anndata
ready = json.loads((DATA / 'workbook_ready.json').read_text())
obj = pd.read_csv(DATA / 'workbook_object_scores.csv', low_memory=False)
obj = obj[obj.fitted.astype(str).str.lower().eq('true')].copy()
obj['case_id'] = obj.case_id.astype(str)
obj['islet_id'] = obj.case_id + '_' + obj.object_key
feat = pd.read_csv(DATA / 'barlow_islet_features.csv', low_memory=False)
REF = app_reference('trajectory')
app_frac = pd.read_csv(REF / 'traj_fraction_values.csv', low_memory=False)
app_ratio = pd.read_csv(REF / 'traj_ratio_values.csv', low_memory=False)
app_marker = pd.read_csv(REF / 'traj_marker_values.csv', low_memory=False)
app_loess = pd.read_csv(REF / 'traj_loess_beta_input.csv')
print(len(obj), 'fitted objects;', feat.shape, 'feature table')

# %% [markdown]
# ## 1. Object set and join keys
#
# The app joins H5AD objects to registered rows on `combined_islet_id` = `case_id_objectkey`,
# and the feature table on `islet_id`. Every fitted object must find exactly one row.

# %%
check('join', 'feature table islet_id unique', int(feat.islet_id.duplicated().sum()), not feat.islet_id.duplicated().any())
X = obj.merge(feat, on='islet_id', how='left', suffixes=('', '_feat'), indicator=True)
check('join', 'every fitted object has a feature row', int((X._merge == 'both').sum()), (X._merge == 'both').all())
check('join', 'feature row UUID = registered UUID', 'all', (X.qupath_object_id.astype(str) == X.object_uuid.astype(str)).all())
check('join', 'n_endocrine_core = registered n_typed_intra_endocrine', 'all',
      (X.n_endocrine_core == X.n_typed_intra_endocrine).all())
endo = ['Beta cell', 'Alpha cell', 'Delta cell', 'CHGA+ hormone-negative']
check('join', 'n_endocrine_core = sum of the four typed endocrine classes', 'all',
      (X[[f'n_core_{c}' for c in endo]].sum(1) == X.n_endocrine_core).all())
X['pt'] = X.pseudotime_rank

# %% [markdown]
# ## 2. Fraction mode: all 30 registered classes
#
# * **Endocrine input** (β, α, δ, CHGA⁺ hormone-negative): intra count / typed intra endocrine cells.
# * **Immune input** (CD8a T, CD4 T, B, Macrophage Gal3⁺/⁻): (intra + peri) count / all intra + peri cells.
# * **Applicable class** in a region (intra, peri, intra + peri): the region's count over the
#   region's cells outside the five immune input classes.
#
# Value = 100 × numerator / denominator; NA where the denominator is not above 0.

# %%
IMMUNE_IN = [r['source_class'] for r in ready['inputs'] if r['half'] == 'immune']
HALF = {r['source_class']: r['half'] for r in ready['inputs']}
REG = {'intra': ['core'], 'peri': ['peri'], 'intra+peri': ['core', 'peri']}

def fraction(row, T):
    cls = row['source_class']
    if row['role'] == 'input':
        if HALF[cls] == 'endocrine':
            num, den = T[f'n_core_{cls}'], T['n_endocrine_core']
        else:
            num = T[f'n_core_{cls}'] + T[f'n_peri_{cls}']
            den = T.total_cells_core + T.total_cells_peri
    else:
        r = REG[row['region']]
        num = sum(T[f'n_{x}_{cls}'] for x in r)
        den = sum(T[f'total_cells_{x}'] for x in r) - sum(T[f'n_{x}_{c}'] for x in r for c in IMMUNE_IN)
    num, den = num.astype(float), den.astype(float)
    return pd.DataFrame({'value': np.where(den > 0, 100 * num / den.where(den > 0), np.nan), 'numerator': num,
                         'denominator': den})

rows = []
fres = pd.DataFrame(ready['feature_results'])
for _, row in fres.iterrows():
    f = fraction(row, X)
    a = app_frac[app_frac.feature == row['feature']].set_index('combined_islet_id')
    mine = f.set_index(X.islet_id)
    common = mine.index.intersection(a.index)
    d = (mine.loc[common, 'value'] - a.loc[common, 'value']).abs()
    rows.append(dict(feature=row['feature'], role=row['role'], n_app=len(a), n_python=int(mine.value.notna().sum()),
                     max_abs_diff=float(d.max()), num_ok=bool(np.allclose(mine.loc[common, 'numerator'], a.loc[common, 'numerator'])),
                     den_ok=bool(np.allclose(mine.loc[common, 'denominator'], a.loc[common, 'denominator'])),
                     zero_den=int((mine.denominator <= 0).sum()), pct_present=float((mine.value > 0).mean() * 100),
                     registered_pct_present=row['percent_objects_present']))
F = pd.DataFrame(rows)
check('fraction', 'app rows per feature = fitted objects', sorted(F.n_app.unique()), (F.n_app == len(obj)).all())
check('fraction', 'values equal the app for all 30 features', float(F.max_abs_diff.max()), (F.max_abs_diff < 1e-9).all())
check('fraction', 'numerators and denominators equal the app', 'all', F.num_ok.all() and F.den_ok.all())
check('fraction', 'no zero denominator among fitted objects', int(F.zero_den.sum()), F.zero_den.sum() == 0)
check('fraction', '% objects present = registered percent_objects_present',
      float((F.pct_present - F.registered_pct_present).abs().max()), np.allclose(F.pct_present, F.registered_pct_present, atol=1e-9))

fig, axes = plt.subplots(1, 2, figsize=(14, 7.5), sharey=True)
y = np.arange(len(F))
axes[0].barh(y, F.pct_present, color=[REF_COLOR if r == 'input' else INK for r in F.role])
axes[0].set(yticks=y, yticklabels=F.feature, xlabel='% of fitted objects with the class present',
            title='presence per feature (purple: score inputs)')
axes[1].barh(y, np.maximum(F.max_abs_diff, 1e-18), color='#1a9850')
axes[1].set(xscale='log', xlim=(1e-18, 1), xlabel='max |Python − app| (floor 1e-18)', title='agreement with the app')
axes[0].invert_yaxis(); plt.tight_layout(); plt.show()
F

# %% [markdown]
# ### Distributions of the fraction values by disease state
#
# One panel per feature: the per-object values of each state (objects, not donors). Many
# values sit at exactly 0 or 100 %; the share at 0 is printed in each panel.

# %%
nf = len(fres); nc = 6; nr = int(np.ceil(nf / nc))
fig, axes = plt.subplots(nr, nc, figsize=(18, 2.6 * nr))
for ax, (_, row) in zip(axes.flat, fres.iterrows()):
    v = fraction(row, X).value
    for k, s in enumerate(STATUSES):
        vs = v[(X.donor_status == s).to_numpy()].dropna()
        ax.violinplot(vs, positions=[k], showextrema=False, widths=.8)['bodies'][0].set(color=STATUS_COLOR[s], alpha=.5)
        ax.scatter(k, vs.median(), color=STATUS_COLOR[s], marker=STATUS_MARKER[s], zorder=3)
        ax.text(k, -8, f'{(vs == 0).mean():.0%}', ha='center', fontsize=6.5, color=MUTED)
    ax.set_title(row['feature'], fontsize=8); ax.set_xticks(range(3), STATUSES, fontsize=7); ax.set_ylim(-12, 105)
for ax in axes.flat[nf:]:
    ax.axis('off')
fig.suptitle('fraction values (%) by state; marker = median, grey = share at 0', y=1.0)
plt.tight_layout(); plt.show()

# %% [markdown]
# ## 3. Ratio mode
#
# value = log1p(n / max(n_endocrine_core, 1)), with n summed over the region (core, peri or
# both) and over the members of an aggregate ("All T cells" = CD4 + CD8a; the macrophage
# split by Gal3 stays separate while its checkbox is on).

# %%
MEMBERS = {'All T cells': ['CD4 Tcell', 'CD8a Tcell'], 'All macrophages': ['Macrophage_LGALS3+', 'Macrophage_LGALS3-']}
app_ratio[['region', 'type']] = app_ratio.feature.str.split('|', n=1, expand=True)
rr = []
for (reg, ty), a in app_ratio.groupby(['region', 'type']):
    types = MEMBERS.get(ty, [ty])
    cnt = lambda pre: sum(X[f'{pre}_{t}'].fillna(0) for t in types)
    n = {'core': cnt('n_core'), 'peri': cnt('n_peri'), 'both': cnt('n_core') + cnt('n_peri')}[reg]
    v = pd.Series(np.log1p(n / np.maximum(X.n_endocrine_core, 1)).to_numpy(), index=X.islet_id)
    a = a.set_index('combined_islet_id')
    rr.append(dict(region=reg, type=ty, n=len(a), max_abs_diff=float((v.loc[a.index] - a.value).abs().max()),
                   pct_zero=float((v == 0).mean() * 100)))
R = pd.DataFrame(rr)
check('ratio', 'every ratio choice equals the app', f'{len(R)} choices, max diff {R.max_abs_diff.max():.2e}',
      (R.max_abs_diff < 1e-9).all() and (R.n == len(obj)).all())
piv = R.pivot(index='type', columns='region', values='pct_zero')
fig, ax = plt.subplots(figsize=(6, .32 * len(piv) + 1))
im = ax.imshow(piv, cmap='Greys', vmin=0, vmax=100, aspect='auto')
for (i, j), v in np.ndenumerate(piv.to_numpy()):
    if np.isfinite(v):
        ax.text(j, i, f'{v:.0f}', ha='center', va='center', fontsize=7, color='white' if v > 60 else INK)
ax.set(xticks=range(piv.shape[1]), xticklabels=piv.columns, yticks=range(len(piv)), yticklabels=piv.index,
       title='% of fitted objects at ratio 0 (blank: choice not offered)')
ax.grid(False); plt.colorbar(im, ax=ax); plt.show()

# %% [markdown]
# ## 4. Marker mode
#
# The value is column `marker` of the H5AD X matrix (the mean of the object's intra cells on
# the cohort marker scale, 0–1). The app drops objects whose value is NA.

# %%
ad = anndata.read_h5ad(DATA / 'adata_ins_root.h5ad')
Xm = pd.DataFrame(np.asarray(ad.X, dtype=float), index=ad.obs.combined_islet_id.astype(str), columns=list(ad.var_names))
Xm = Xm.loc[obj.islet_id]
check('marker', 'H5AD X within [0, 1]', [float(np.nanmin(Xm.values)), float(np.nanmax(Xm.values))],
      np.nanmin(Xm.values) >= 0 and np.nanmax(Xm.values) <= 1)
mm = []
for m, a in app_marker.groupby('feature'):
    a = a.set_index('combined_islet_id')
    mm.append(dict(marker=m, n_app=len(a), n_finite=int(Xm[m].notna().sum()),
                   max_abs_diff=float((Xm.loc[a.index, m] - a.value).abs().max())))
M = pd.DataFrame(mm)
check('marker', 'every marker equals the app', f'max diff {M.max_abs_diff.max():.2e}', (M.max_abs_diff < 1e-6).all())
check('marker', 'app rows = objects with a finite value', 'all markers', (M.n_app == M.n_finite).all())
fig, ax = plt.subplots(figsize=(13, 3.8))
bp = ax.boxplot([Xm[c].dropna() for c in Xm.columns], showfliers=False, patch_artist=True)
for p in bp['boxes']:
    p.set(facecolor='#dddddd')
ax.set_xticks(range(1, Xm.shape[1] + 1), Xm.columns, rotation=90)
ax.set(ylabel='intra mean on the cohort scale', title='marker values of the 2,039 fitted objects')
ax2 = ax.twinx(); ax2.plot(range(1, Xm.shape[1] + 1), 100 * Xm.isna().mean(), 'o', color='#b2182b')
ax2.set_ylabel('% NA (red)', color='#b2182b'); ax2.grid(False)
plt.show()

# %% [markdown]
# ## 5. The default scatter and its trend lines
#
# Default: **Endocrine Beta [input]** against the percentile, colored by disease state, trend
# lines per state with 95 % bands (here the band is shown; in the app it is off by default).
# The trend is R `loess(y ~ x, weights = donor_weight, span = 0.75)` predicted at 80 points;
# the band is ± se × t(0.975, df). `skmisc.loess` wraps the same netlib code and reproduces
# the curve. Its standard error for a weighted fit is computed differently: it changes when
# all weights are multiplied by a constant, whereas R's `predict.loess` standard error does
# not (checked on this release: weights ×1, ×2039 and ×10⁶ give identical R bands, and the
# unweighted R band is of the same size). The band drawn here is therefore the app's band
# from the R export and is not independently recomputed; the ratio of the two is reported.

# %%
from skmisc.loess import loess as Loess
from scipy import stats as st
row = fres.set_index('feature').loc['Beta cell [input]'].to_dict(); row['source_class'] = 'Beta cell'
X['beta_input'] = fraction(row, X).value.to_numpy()

def loess_curve(x, y, w, span=.75, n=80):
    lo = Loess(x, y, weights=w, span=span, degree=2, family='gaussian')
    lo.fit()   # skmisc default control: surface='interpolate', as R
    grid = np.linspace(x.min(), x.max(), n)
    p = lo.predict(grid, stderror=True)
    return pd.DataFrame(dict(x=grid, y=p.values, ci=p.stderr * st.t.ppf(.975, p.df)))

curves = {'overall': loess_curve(X.pt.values, X.beta_input.values, X.donor_weight.values)}
for s in STATUSES:
    m = (X.donor_status == s).to_numpy()
    curves[s] = loess_curve(X.pt.values[m], X.beta_input.values[m], X.donor_weight.values[m])
fig, axes = plt.subplots(1, 2, figsize=(15, 5), gridspec_kw=dict(width_ratios=[2, 1]))
for s in STATUSES:
    m = X.donor_status == s
    axes[0].scatter(X.pt[m], X.beta_input[m], s=4 + 2 * np.sqrt(X.total_cells_core[m]), alpha=.35,
                    color=STATUS_COLOR[s], label=s, linewidths=0)
    c = curves[s]; ab = app_loess[app_loess.group == s]
    axes[0].fill_between(ab.x, ab.y - ab.ci, ab.y + ab.ci, color=STATUS_COLOR[s], alpha=.15)
    axes[0].plot(c.x, c.y, color=STATUS_COLOR[s], lw=2)
    a = app_loess[app_loess.group == s]
    axes[0].plot(a.x, a.y, ls=':', color=INK, lw=1)
axes[0].set(xlabel='pseudotime (donor-balanced percentile)', ylabel='Endocrine Beta (% of typed intra endocrine cells)',
            title='scatter with per-state LOESS (dotted: app curve)')
axes[0].legend()
for k in curves:
    a = app_loess[app_loess.group == k]
    c = curves[k]
    axes[1].plot(c.x, c.y - np.interp(c.x, a.x, a.y), label=k, color=STATUS_COLOR.get(k, INK))
axes[1].set(xlabel='pseudotime', ylabel='Python − app LOESS', title='trend agreement'); axes[1].legend()
plt.tight_layout(); plt.show()
for k, c in curves.items():
    a = app_loess[app_loess.group == k].reset_index(drop=True)
    check('trend', f'LOESS {k}: curve equals the app (max |diff|)', f'{np.abs(c.y - a.y).max():.1e}',
          np.allclose(c.x, a.x) and np.allclose(c.y, a.y, atol=1e-6))
    note('trend', f'LOESS {k}: app band / skmisc band (min-max)', f'{(a.ci / c.ci).min():.4f}-{(a.ci / c.ci).max():.4f}')

# %% [markdown]
# ### Per-donor view of the same values
#
# Each donor's objects and its donor-weighted LOESS-free summary: donor median value at the
# donor median percentile. A trend that rests on one donor shows as a single donor cloud.

# %%
order = sorted(X.case_id.unique(), key=lambda d: (STATUSES.index(X.loc[X.case_id == d, 'donor_status'].iloc[0]), int(d)))
fig, axes = plt.subplots(4, 5, figsize=(18, 12), sharex=True, sharey=True)
for ax, d in zip(axes.flat, order):
    m = X.case_id == d; s = X.loc[m, 'donor_status'].iloc[0]
    ax.scatter(X.pt[~m], X.beta_input[~m], s=2, color='#e6e6e6')
    ax.scatter(X.pt[m], X.beta_input[m], s=6, color=STATUS_COLOR[s], alpha=.6)
    ax.plot(X.pt[m].median(), X.beta_input[m].median(), 'D', color=INK)
    ax.set_title(f'{d} ({s}), n={m.sum()}', fontsize=9)
fig.supxlabel('pseudotime'); fig.supylabel('Endocrine Beta (%)')
plt.tight_layout(); plt.show()

# %% [markdown]
# ## 6. Score scale
#
# With **Pseudotime scale = Score** the x value is the registered score (0 = ND mean) instead
# of the percentile.

# %%
app_score = pd.read_csv(REF / 'traj_score_scale.csv').set_index('combined_islet_id')
s_reg = obj.set_index('islet_id').pseudotime_raw.loc[app_score.index]
check('score scale', 'x on the score scale = registered pseudotime_raw', float((app_score.pt - s_reg).abs().max()),
      np.allclose(app_score.pt, s_reg))

# %% [markdown]
# ## 7. Status strips
#
# 25 equal bins over the range of x, right-closed with the first bin closed on both sides.
# For state s and bin b: share = Σ donor weight of s-objects in b / Σ donor weight of
# s-objects. Fill intensity is share / max share of that state.

# %%
pt = X.pt.to_numpy(); w = X.donor_weight.to_numpy()
brks = np.linspace(pt.min(), pt.max(), 26)
b = np.clip(np.digitize(pt, brks[1:-1], right=True), 0, 24)
share = pd.DataFrame({s: np.bincount(b[(X.donor_status == s).to_numpy()], weights=w[(X.donor_status == s).to_numpy()],
                                      minlength=25) / w[(X.donor_status == s).to_numpy()].sum() for s in STATUSES})
count = pd.DataFrame({s: np.bincount(b[(X.donor_status == s).to_numpy()], minlength=25) for s in STATUSES})
check('strips', 'shares of each state sum to 1', share.sum().round(12).to_dict(), np.allclose(share.sum(), 1))
check('strips', 'object counts sum to the state totals', count.sum().to_dict(),
      count.sum().to_dict() == X.donor_status.value_counts().reindex(STATUSES).to_dict())
fig, axes = plt.subplots(3, 1, figsize=(13, 6.5), sharex=True, gridspec_kw=dict(height_ratios=[1, 2, 2]))
mid = (brks[:-1] + brks[1:]) / 2; bw = brks[1] - brks[0]
for k, s in enumerate(reversed(STATUSES)):
    t = share[s] / share[s].max()
    rgb = np.array(plt.matplotlib.colors.to_rgb(STATUS_COLOR[s]))
    for xi, ti in zip(mid, t):
        axes[0].add_patch(plt.Rectangle((xi - .49 * bw, k - .38), .98 * bw, .76, color=ti * rgb + (1 - ti)))
axes[0].set(ylim=(-.5, 2.5), yticks=range(3), yticklabels=list(reversed(STATUSES)), title='status strips as the app draws them')
axes[0].grid(False)
for s in STATUSES:
    axes[1].step(mid, 100 * share[s], where='mid', color=STATUS_COLOR[s], label=s)
    axes[2].step(mid, count[s], where='mid', color=STATUS_COLOR[s], label=s)
axes[1].set(ylabel='% of the state\'s donor weight'); axes[1].legend()
axes[2].set(ylabel='objects (unweighted)', xlabel='pseudotime (percentile)')
plt.tight_layout(); plt.show()

# donor composition of each bin: how many donors supply the weight
donor_bins = X.assign(bin=b).groupby(['bin', 'donor_status']).case_id.nunique().unstack(fill_value=0).reindex(columns=STATUSES)
fig, ax = plt.subplots(figsize=(13, 3))
for s in STATUSES:
    ax.step(mid, donor_bins[s].reindex(range(25), fill_value=0), where='mid', color=STATUS_COLOR[s], label=s)
ax.set(ylabel='donors in bin', xlabel='pseudotime', title='number of donors contributing to each strip bin'); ax.legend()
plt.show()
share.assign(lower=brks[:-1], upper=brks[1:])

# %%
summarize_checks('11 scatter and strips')
