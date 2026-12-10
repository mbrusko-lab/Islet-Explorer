# %% [markdown]
# # 21 · Plot tab: the eight plot types of a card
#
# Each Plot card has a **Plot type** selector: Against area, By subject status, Subject medians,
# Cumulative distribution, One curve per subject, Against another measure, Against a subject
# clinical value and Density against area. Object size is the object's area in µm²
# (`object_area_um2()`: π (d/2)² of the stored equivalent diameter, which equals the stored intra
# area). This notebook recomputes the table and statistic behind each type for the default measure
# (intra Beta cell %, both object classes, all subjects, no exclusions) and compares them with what
# the app's own helpers return.
#
# App reference: `app_reference/export_plot.R` (binned summaries, subject medians) and
# `app_reference/export_plot_types.R`. The second takes the left card's kept rows inside
# `plot_server` and runs the subject-median table, `kruskal.test()`, `ecdf_table()`,
# the per-subject curves (`donor_density_curves()`), `plot_spearman()`, `plot_x_values()`, `plot_kde2d_hdr()` and
# `plot_axis_upper()` on them.
#
# Values of every measure were already checked in notebook 20; here the object values are
# recomputed from `summary/islets.parquet` once more so this notebook stands alone.

# %%
import sys; sys.path.insert(0, '.')
from pubapp_common import *
from scipy import stats
REF = app_reference('plot')
TYP = app_reference('plot_types')
comp = read_parquet('summary/islets.parquet')
comp = comp[comp.object_class.isin(['Islet', 'EndocrineCluster'])].copy()
comp['case_id'] = comp['Case ID'].astype(str)
comp['value'] = 100 * comp['prop_Beta cell']
rows = comp[np.isfinite(comp.value)].copy()
rows['donor_status'] = rows['Donor Status']
rows['area'] = object_area_um2(rows.islet_diam_um)   # app object_area_um2(): the object area in µm²
kept = pd.read_csv(TYP / 'types_kept_rows.csv', dtype={'case_id': str})
print(len(rows), 'objects with a finite intra Beta %;', len(kept), 'kept rows in the app card')

# %% [markdown]
# ## 0. The card's rows
#
# With no exclusions the card keeps every object whose value is finite. Objects without intra cells
# have no proportion (NA) and are not drawn.

# %%
k_app = kept.case_id + '|' + kept.islet_key
k_nb = rows.case_id + '|' + rows.islet_key
check('rows', 'kept objects = objects with a finite intra Beta %', f'{len(set(k_app) ^ set(k_nb))} differ',
      set(k_app) == set(k_nb))
m = kept.merge(rows[['case_id', 'islet_key', 'value', 'area', 'core_region_um2']], on=['case_id', 'islet_key'], suffixes=('', '_nb'))
check('rows', 'values equal', f'{np.abs(m.value - m.value_nb).max():.1e}', np.allclose(m.value, m.value_nb))
check('rows', 'object areas equal (µm²)', f'{np.abs(m.islet_area_um2 - m.area).max():.1e}', np.allclose(m.islet_area_um2, m.area))
check('rows', 'object area = stored intra area core_region_um2', f'{np.abs(m.area - m.core_region_um2).max():.1e}',
      np.allclose(m.area, m.core_region_um2))
note('rows', 'objects without intra cells (not drawn)', int((~np.isfinite(comp.value)).sum()))
fig, ax = plt.subplots(1, 3, figsize=(15, 3.6))
for s in STATUSES:
    v = rows.loc[rows.donor_status == s, 'value']
    ax[0].hist(v, bins=np.linspace(0, 100, 41), histtype='step', lw=2, color=STATUS_COLOR[s], label=f'{s} ({len(v)})')
    ax[1].bar(s, (v == 0).mean() * 100, color=STATUS_COLOR[s]); ax[2].bar(s, (v == 100).mean() * 100, color=STATUS_COLOR[s])
ax[0].set(xlabel='intra Beta cell (%)', ylabel='objects', title='values drawn by every plot type'); ax[0].legend()
ax[1].set(ylabel='% of objects', title='objects at exactly 0 %'); ax[2].set(ylabel='% of objects', title='objects at exactly 100 %')
plt.tight_layout(); plt.show()

# %% [markdown]
# ## 1. Against area
#
# Objects are binned by area, `[floor(a/w)·w, +w)`, and summarised per subject status and bin:
# mean ± SE, mean ± SD or median (IQR, quantile type 7). Checked for the three statistics at bin
# widths 1,000 µm² (the default, `PLOT_AREA_BIN_DEFAULT`) and 500 µm². The figure is the card at
# its defaults (mean ± SE, 1,000 µm²), without the display jitter. The app's exported columns
# keep their names `diam_bin` / `diam_mid`; they hold areas.

# %%
app_sm = pd.read_csv(REF / 'binned_summary_beta.csv')
def binned(df, w):
    lo = np.floor(df.area / w) * w
    g = df.assign(diam_mid=lo + w / 2).groupby(['donor_status', 'diam_mid']).value
    out = g.agg(n='count', mean='mean', sd='std', median='median',
                q1=lambda v: np.quantile(v, .25), q3=lambda v: np.quantile(v, .75)).reset_index()
    out['se'] = out.sd / np.sqrt(out.n)
    return out
worst = 0.0; same_bins = True
for (st, w), a in app_sm.groupby(['stat', 'binwidth']):
    b = binned(rows, w)
    j = a.merge(b, on=['donor_status', 'diam_mid'], suffixes=('_app', ''), how='outer', indicator=True)
    same_bins &= (j._merge == 'both').all()
    for c in ['n', 'mean', 'sd', 'se', 'median', 'q1', 'q3']:
        d = np.abs(j[c + '_app'] - j[c]).max(skipna=True)
        worst = max(worst, 0 if np.isnan(d) else d)
    if st == 'mean_se':
        ok = np.allclose(j.ymin, j['mean'] - j.se, equal_nan=True) and np.allclose(j.ymax, j['mean'] + j.se, equal_nan=True)
    elif st == 'mean_sd':
        ok = np.allclose(j.ymin, j['mean'] - j.sd, equal_nan=True)
    else:
        ok = np.allclose(j.y, j['median']) and np.allclose(j.ymin, j.q1)
    check('against area', f'{st}, {w:g} µm²: whiskers', st, ok)
check('against area', 'bins per status and width equal the app', f'{len(app_sm)} rows', bool(same_bins))
check('against area', 'n, mean, SD, SE, median, quartiles equal the app', f'max {worst:.1e}', worst < 1e-9)
sm = binned(rows, PLOT_AREA_BIN_DEFAULT)
note('against area', 'bins with one object (SE undefined)', int((sm.n == 1).sum()))
fig, axes = plt.subplots(1, 2, figsize=(15, 5))
for s in STATUSES:
    r = rows[rows.donor_status == s]
    axes[0].scatter(r.area, r.value, s=4, alpha=.25, color=STATUS_COLOR[s])
    b = sm[sm.donor_status == s]
    axes[0].errorbar(b.diam_mid, b['mean'], yerr=b.se, color=STATUS_COLOR[s], lw=2, marker='o', ms=4, capsize=3, label=s)
    axes[1].plot(b.diam_mid, b.n, color=STATUS_COLOR[s], marker='o', label=s)
axes[0].set(xlabel=AREA_LABEL, ylabel='intra Beta cell (%)', xscale='log',
            title=f'Against area: objects and mean ± SE per {PLOT_AREA_BIN_DEFAULT:,} µm² bin (log x for display)')
axes[0].legend()
axes[1].set(yscale='log', xlabel='bin centre (µm²)', ylabel='objects in the bin', title='objects behind each summary point')
axes[1].legend(); plt.tight_layout(); plt.show()

# %% [markdown]
# ## 2. Axis range ("Fit 99 % of objects")
#
# `plot_axis_upper()`: with ≥ 20 values, q = 99th percentile (or the median of the nonzero values
# when q = 0); if max ≤ 1.25·q no clipping, else the axis ends at 1.1·q (at least 1.05 × the largest
# summary value shown). Objects above are drawn as triangles at the edge.

# %%
def axis_upper(v, keep=None):
    v = np.asarray(v, float); v = v[np.isfinite(v)]
    if len(v) < 20: return None
    q = np.quantile(v, .99)
    if q <= 0:
        nz = v[v > 0]
        if not len(nz): return None
        q = np.median(nz)
    if v.max() <= q * 1.25: return None
    lim = q * 1.1
    if keep is not None and len(keep): lim = max(lim, np.nanmax(keep) * 1.05)
    return None if v.max() <= lim else lim
au = pd.read_csv(TYP / 'types_axis_upper.csv').iloc[0]
vu, du = axis_upper(rows.value), axis_upper(rows.area)
check('axis range', 'measure axis upper = app', f'{vu} vs {au.value_upper}', (vu is None) == pd.isna(au.value_upper))
check('axis range', 'area axis upper = app', f'{du:.1f} vs {au.area_upper:.1f}', du is not None and np.isclose(du, au.area_upper))
note('axis range', 'objects beyond the area axis of the density plot', int((rows.area > du).sum()))

# %% [markdown]
# ## 3. By subject status
#
# Violin and box of each status's objects (plotly's own violin; no statistic is printed on the
# card). Below: the box quantities and the share of objects per subject within each status.

# %%
bs = rows.groupby('donor_status').value.describe(percentiles=[.25, .5, .75]).loc[list(STATUSES)]
display(bs)
fig, axes = plt.subplots(1, 2, figsize=(15, 4.5), gridspec_kw=dict(width_ratios=[1, 1.6]))
parts = axes[0].violinplot([rows.loc[rows.donor_status == s, 'value'] for s in STATUSES], showmedians=True)
for b, s in zip(parts['bodies'], STATUSES): b.set_facecolor(STATUS_COLOR[s]); b.set_alpha(.5)
axes[0].set_xticks([1, 2, 3], STATUSES); axes[0].set(ylabel='intra Beta cell (%)', title='By subject status (objects)')
share = rows.groupby(['donor_status', 'case_id']).size().rename('n').reset_index()
share['pct'] = share.groupby('donor_status').n.transform(lambda n: 100 * n / n.sum())
left = {s: 0.0 for s in STATUSES}
for _, r in share.sort_values(['donor_status', 'n'], ascending=[True, False]).iterrows():
    axes[1].barh(r.donor_status, r.pct, left=left[r.donor_status], color=STATUS_COLOR[r.donor_status], edgecolor='white')
    if r.pct > 6: axes[1].text(left[r.donor_status] + r.pct / 2, r.donor_status, r.case_id, ha='center', va='center', color='white', fontsize=8)
    left[r.donor_status] += r.pct
axes[1].set(xlabel='% of the status\'s objects', title='each subject\'s share of the objects in a status')
plt.tight_layout(); plt.show()
note('by subject status', 'largest single-subject share of a status (%)',
     share.loc[share.groupby('donor_status').pct.idxmax(), ['donor_status', 'case_id', 'pct']].round(1).to_dict('records'))

# %% [markdown]
# ## 4. Subject medians
#
# One point per subject: median and quartiles (type 7) of its objects; the status line is the
# median of the subject medians. Kruskal-Wallis on the subject medians across the three statuses.

# %%
app_med = pd.read_csv(TYP / 'types_donor_medians.csv', dtype={'case_id': str})
med = rows.groupby(['case_id', 'donor_status']).value.agg(
    n_objects='count', median='median', q1=lambda v: np.quantile(v, .25), q3=lambda v: np.quantile(v, .75)).reset_index()
j = app_med.merge(med, on=['case_id', 'donor_status'], suffixes=('_app', ''))
check('subject medians', 'one row per subject, same subjects', f'{len(j)} of {len(app_med)}',
      len(j) == len(app_med) == rows.case_id.nunique())
check('subject medians', 'n, median, quartiles equal the app',
      f"{max(np.abs(j[c + '_app'] - j[c]).max() for c in ['n_objects', 'median', 'q1', 'q3']):.1e}",
      all(np.allclose(j[c + '_app'], j[c]) for c in ['n_objects', 'median', 'q1', 'q3']))
old = pd.read_csv(REF / 'donor_medians_beta.csv', dtype={'case_id': str})
check('subject medians', 'equal the plot export too', '', np.allclose(old.set_index('case_id').loc[med.case_id, 'median'], med['median']))
kw = stats.kruskal(*[med.loc[med.donor_status == s, 'median'] for s in STATUSES])
check('subject medians', 'Kruskal-Wallis p equals the app', f'{kw.pvalue:.6g} vs {app_med.kruskal_p.iloc[0]:.6g}',
      np.isclose(kw.pvalue, app_med.kruskal_p.iloc[0]))
note('subject medians', 'Kruskal-Wallis H, p', f'H = {kw.statistic:.3f}, p = {kw.pvalue:.4g}, {len(med)} subjects')
note('subject medians', 'median of subject medians', med.groupby('donor_status')['median'].median().round(2).to_dict())
fig, ax = plt.subplots(figsize=(9, 5))
for i, s in enumerate(STATUSES, 1):
    d = med[med.donor_status == s].sort_values('case_id', key=lambda c: c.astype(int))
    x = i + (np.linspace(-.28, .28, len(d)) if len(d) > 1 else np.zeros(1))
    ax.errorbar(x, d['median'], yerr=[d['median'] - d.q1, d.q3 - d['median']], fmt='o', color=STATUS_COLOR[s], ecolor='#9d9d9d', ms=8, mec='k')
    for xx, (_, r) in zip(x, d.iterrows()): ax.annotate(f'{r.case_id}\n{r.n_objects}', (xx, r.q3), fontsize=7, ha='center', va='bottom', color=MUTED)
    ax.hlines(d['median'].median(), i - .38, i + .38, color=STATUS_COLOR[s], lw=3)
ax.set_xticks([1, 2, 3], STATUSES); ax.set(ylabel='intra Beta cell (%), subject median',
                                          title=f'Subject medians (label: subject, objects); Kruskal-Wallis p = {kw.pvalue:.3g}')
plt.tight_layout(); plt.show()

# %% [markdown]
# ## 5. Cumulative distribution
#
# For each status, its sorted values and the proportion of its objects at or below each.

# %%
app_ec = pd.read_csv(TYP / 'types_ecdf.csv')
ok = True; worst = 0.0
fig, ax = plt.subplots(figsize=(9, 5))
for s in STATUSES:
    v = np.sort(rows.loc[rows.donor_status == s, 'value'].to_numpy())
    p = np.arange(1, len(v) + 1) / len(v)
    a = app_ec[app_ec.donor_status == s]
    ok &= len(a) == len(v)
    if len(a) == len(v): worst = max(worst, np.abs(a.value.to_numpy() - v).max(), np.abs(a.cum_prop.to_numpy() - p).max())
    ax.step(v, p, where='post', color=STATUS_COLOR[s], lw=2, label=f'{s} ({len(v)})')
check('cumulative', 'per-status ECDF equals the app', f'max {worst:.1e}', ok and worst < 1e-12)
ax.set(xlabel='intra Beta cell (%)', ylabel='proportion of objects ≤ value', title='Cumulative distribution'); ax.legend()
plt.tight_layout(); plt.show()

# %% [markdown]
# ## 6. One curve per subject
#
# Per subject with ≥ 3 objects and more than one distinct value: `stats::density(v, adjust = 0.5)`
# (Gaussian, bandwidth 0.5 × bw.nrd0) over the range of all subjects' values at 200 points, divided by
# its maximum. R's `density()` evaluates by FFT binning on 512 points and interpolates, so the exact
# Gaussian sum below differs from it slightly; the comparison reports that difference.

# %%
app_cv = pd.read_csv(TYP / 'types_donor_curves.csv', dtype={'case_id': str})
def bw_nrd0(v):
    v = np.asarray(v, float); lo = min(np.std(v, ddof=1), stats.iqr(v) / 1.34)
    if lo == 0: lo = np.std(v, ddof=1) or abs(v[0]) or 1.0
    return 0.9 * lo * len(v) ** -0.2
lim = (rows.value.min(), rows.value.max()); gx = np.linspace(*lim, 200)
diffs = []; no_curve = []
fig, axes = plt.subplots(1, 3, figsize=(17, 4.6), sharey=True)
for (cid, s), g in rows.groupby(['case_id', 'donor_status']):
    v = g.value.to_numpy()
    if len(v) < 3 or len(np.unique(v)) < 2:
        no_curve.append(cid); continue
    h = 0.5 * bw_nrd0(v)
    y = stats.norm.pdf((gx[:, None] - v[None, :]) / h).sum(1); y /= y.max()
    a = app_cv[app_cv.case_id == cid]
    if len(a) == 200: diffs.append(dict(case_id=cid, max_abs_diff=np.abs(a.y.to_numpy() - y).max()))
    axes[STATUSES.index(s)].plot(gx, y, color=STATUS_COLOR[s], alpha=.7)
    axes[STATUSES.index(s)].plot(a.x, a.y, color='k', lw=.6, ls=':')
D = pd.DataFrame(diffs)
check('subject curves', 'same subjects have a curve as in the app', f'{len(D)} curves, {app_cv.case_id.nunique()} in app',
      set(D.case_id) == set(app_cv.case_id))
check('subject curves', 'exact Gaussian sum within 0.02 of R density() (normalized)', f'max {D.max_abs_diff.max():.3g}',
      D.max_abs_diff.max() < 0.02)
note('subject curves', 'subjects drawn as points only (no curve)', no_curve)
for a, s in zip(axes, STATUSES): a.set(title=f'{s}: one curve per subject (dotted: app)', xlabel='intra Beta cell (%)')
axes[0].set_ylabel('density / max'); plt.tight_layout(); plt.show()

# %% [markdown]
# ## 7. Against another measure
#
# x values come from `plot_x_values()` (proportions in %; combined = pooled counts / pooled cells).
# Statistics: Spearman over objects, and Spearman over the subject medians (p from the t
# approximation, as `cor.test(..., exact = FALSE)`). Checked for the default x (object area, µm²)
# and three proportions.

# %%
app_xy = pd.read_csv(TYP / 'types_xy_spearman.csv')
app_xv = pd.read_csv(TYP / 'types_xy_values.csv', dtype={'case_id': str})
pairs = pd.read_csv(REF / 'combined_pairs.csv')
def xvals(col):
    if col == 'islet_area_um2': return rows.area.to_numpy()
    if col.startswith('combined_prop_'):
        p = pairs[pairs.stem == col[len('combined_prop_'):]].iloc[0]
        cp, pp = rows[p.core_col].fillna(0), rows[p.peri_col].fillna(0)
        ct, pt = rows.total_cells_core.fillna(0), rows.total_cells_peri.fillna(0)
        tot = ct + pt
        return np.where(tot > 0, 100 * (cp * ct + pp * pt) / tot.where(tot > 0), np.nan)
    return 100 * rows[col].to_numpy()
res = []
fig, axes = plt.subplots(1, len(app_xy), figsize=(5 * len(app_xy), 4.4))
for ax, (_, a) in zip(axes, app_xy.iterrows()):
    x = xvals(a.x_col); y = rows.value.to_numpy(); ok_ = np.isfinite(x) & np.isfinite(y)
    av = app_xv[app_xv.x_col == a.x_col].set_index(['case_id', 'islet_key']).x
    mine = pd.Series(x, index=pd.MultiIndex.from_arrays([rows.case_id, rows.islet_key]))
    dx = np.nanmax(np.abs(av.reindex(mine.index).to_numpy() - mine.to_numpy()))
    so = stats.spearmanr(x[ok_], y[ok_])
    t = pd.DataFrame(dict(case_id=rows.case_id, x=x, y=y))[ok_].groupby('case_id').median()
    sd = stats.spearmanr(t.x, t.y)
    res.append(dict(x_col=a.x_col, x_maxdiff=dx, rho_obj=so.statistic, rho_obj_app=a.rho_objects, rho_subj=sd.statistic,
                    rho_subj_app=a.rho_donors, p_subj=sd.pvalue, p_subj_app=a.p_donors, n_obj=int(ok_.sum()), n_obj_app=a.n_objects,
                    tied_subject_x_medians=sorted(t.index[t.x.round(9).duplicated(keep=False)].tolist())))
    for s in STATUSES:
        k = (rows.donor_status == s).to_numpy() & ok_
        ax.scatter(x[k], y[k], s=3, alpha=.2, color=STATUS_COLOR[s])
    tt = t.join(rows.groupby('case_id').donor_status.first())
    ax.scatter(tt.x, tt.y, marker='D', s=60, c=[STATUS_COLOR[s] for s in tt.donor_status], edgecolor='k')
    ax.set(xlabel=(AREA_LABEL if a.x_col == 'islet_area_um2' else a.x_col), ylabel='intra Beta cell (%)',
           title=f'ρ objects {so.statistic:.2f}; subjects {sd.statistic:.2f}')
    if a.x_col == 'islet_area_um2': ax.set_xscale('log')
plt.tight_layout(); plt.show()
X = pd.DataFrame(res); display(X)
check('against measure', 'x values equal the app', f'max {X.x_maxdiff.max():.1e}', (X.x_maxdiff < 1e-9).all())
check('against measure', 'object counts equal the app', '', (X.n_obj == X.n_obj_app).all())
check('against measure', 'Spearman ρ (objects, subjects) and subject p equal the app',
      f'{max(np.abs(X.rho_obj - X.rho_obj_app).max(), np.abs(X.rho_subj - X.rho_subj_app).max()):.1e}',
      np.allclose(X.rho_obj, X.rho_obj_app) and np.allclose(X.rho_subj, X.rho_subj_app) and np.allclose(X.p_subj, X.p_subj_app))
note('against measure', 'subjects whose x medians are equal (rank ties in the subject Spearman), per x',
     {r.x_col: r.tied_subject_x_medians for r in X.itertuples() if r.tied_subject_x_medians})

# %% [markdown]
# ## 8. Against a subject clinical value
#
# Each subject's median against one clinical value; Spearman over subjects with a recorded value
# (none when fewer than 4 subjects or fewer than 2 distinct values on either axis). HbA1c ≤ 0 is
# "not recorded". The clinical values here come from the subject table (`donor_metadata.csv`); the
# app reads the same columns from the per-object table, so they are also compared with each other.

# %%
dm = donor_metadata().assign(case_id=lambda d: d.case_id.astype(str)).set_index('case_id')
dm['age'] = dm.age_years_npod
app_cl = pd.read_csv(TYP / 'types_clinical_spearman.csv')
labels = pd.read_csv(TYP / 'types_clinical_choices.csv').set_index('column').label
res = []
for col in app_cl.column:
    v = dm[col].astype(float)
    if col == 'HbA1c_percent': v = v.where(v > 0)
    from_obj = kept.groupby('case_id')[f'clin_{col}'].first()
    agree = np.allclose(from_obj.reindex(v.index).astype(float), v, equal_nan=True)
    t = med.set_index('case_id').join(v.rename('clin'))
    t = t[np.isfinite(t.clin)]
    ok_ = len(t) >= 4 and t.clin.nunique() > 1 and t['median'].nunique() > 1
    r = stats.spearmanr(t.clin, t['median']) if ok_ else None
    res.append(dict(column=col, label=labels[col], metadata_equals_table=agree, n=len(t),
                    rho=r.statistic if r else np.nan, p=r.pvalue if r else np.nan))
CL = pd.DataFrame(res).merge(app_cl, on='column', suffixes=('', '_app'))
display(CL)
check('clinical', 'subject table equals the per-object clinical columns', '', CL.metadata_equals_table.all())
check('clinical', 'subjects with a value equal the app', '', (CL.n == CL.n_donors).all())
check('clinical', 'Spearman ρ and p equal the app (NA where the app has none)',
      f'{np.nanmax(np.abs(CL.rho - CL.rho_app)):.1e}',
      np.allclose(CL.rho, CL.rho_app, equal_nan=True) and np.allclose(CL.p, CL.p_app, equal_nan=True))
note('clinical', 'choices with no Spearman (too few subjects or values)', CL.loc[CL.rho.isna(), 'label'].tolist())
fig, axes = plt.subplots(3, 4, figsize=(18, 12)); axes = axes.ravel()
for ax, (_, r) in zip(axes, CL.iterrows()):
    t = med.set_index('case_id').join(dm[r.column].astype(float).rename('clin'))
    if r.column == 'HbA1c_percent': t.loc[t.clin <= 0, 'clin'] = np.nan
    t = t[np.isfinite(t.clin)]
    ax.errorbar(t.clin, t['median'], yerr=[t['median'] - t.q1, t.q3 - t['median']], fmt='none', ecolor='#9d9d9d')
    ax.scatter(t.clin, t['median'], marker='D', s=50, c=[STATUS_COLOR[s] for s in t.donor_status], edgecolor='k', zorder=3)
    ax.set(xlabel=r.label, ylabel='subject median (%)',
           title=(f'ρ = {r.rho:.2f}, p = {r.p:.3g}, n = {r.n}' if np.isfinite(r.rho) else f'no Spearman, n = {r.n}'))
for ax in axes[len(CL):]: ax.axis('off')
plt.tight_layout(); plt.show()

# %% [markdown]
# ## 9. Density against area
#
# Per status, a 2-D Gaussian KDE (each axis's bandwidth: Scott's rule from the SD, floored at 2 %
# of the span) on a 120 × 120 grid spanning the objects (area axis fitted to 99 %); contours at
# the density levels enclosing 25, 50, 75 and 90 % of that status's objects (density read at each
# object, quantile type 7).

# %%
app_th = pd.read_csv(TYP / 'types_density_thresholds.csv')
app_z = pd.read_csv(TYP / 'types_density_grid.csv')
lims = pd.read_csv(TYP / 'types_density_limits.csv').iloc[0]
def kde_bw(v):
    span = np.ptp(v); s = np.std(v, ddof=1)
    h = 1.06 * s * len(v) ** -0.2 if np.isfinite(s) and s > 0 else 0
    return max(h, 0.02 * span, (max(np.abs(v).max(), 1) * 0.05) if span == 0 else 0)
LEVELS = [.25, .5, .75, .9]
gx = np.linspace(lims.x_lo, lims.x_hi, 120); gy = np.linspace(lims.y_lo, lims.y_hi, 120)
check('density', 'grid limits = objects\' range with the fitted area axis',
      f'x {lims.x_lo:.1f}–{lims.x_hi:.1f} µm²', np.isclose(lims.x_lo, rows.area.min()) and np.isclose(lims.x_hi, du)
      and np.isclose(lims.y_lo, rows.value.min()) and np.isclose(lims.y_hi, rows.value.max()))
worst_th = worst_z = 0.0
fig, axes = plt.subplots(1, 3, figsize=(18, 5), sharey=True)
for ax, s in zip(axes, STATUSES):
    r = rows[rows.donor_status == s]; x, y = r.area.to_numpy(), r.value.to_numpy()
    hx, hy = kde_bw(x), kde_bw(y)
    ax_ = stats.norm.pdf((gx[:, None] - x[None]) / hx) / hx
    ay_ = stats.norm.pdf((gy[:, None] - y[None]) / hy) / hy
    z = ax_ @ ay_.T / len(x)
    at = np.array([(stats.norm.pdf((x[i:i + 2000, None] - x[None]) / hx) / hx *
                    stats.norm.pdf((y[i:i + 2000, None] - y[None]) / hy) / hy).sum(1) for i in range(0, len(x), 2000)],
                  dtype=object)
    at = np.concatenate(at) / len(x)
    th = np.quantile(at, [1 - l for l in LEVELS])
    a = app_th[app_th.donor_status == s]
    worst_th = max(worst_th, np.abs(a.threshold.to_numpy() / th - 1).max())
    za = app_z[app_z.donor_status == s].z.to_numpy().reshape(120, 120)  # R column-major: rows gy, cols gx
    worst_z = max(worst_z, np.abs(za - z.T).max() / z.max())
    ax.scatter(x, y, s=2, alpha=.12, color=STATUS_COLOR[s])
    cs = ax.contour(gx, gy, z.T, levels=np.sort(th), colors=STATUS_COLOR[s], linewidths=[2.6, 2.1, 1.5, 1.0][::-1])
    ax.set(xlim=(gx[0], gx[-1]), title=f'{s} ({len(x)} objects); bandwidth {hx:.0f} µm² × {hy:.1f} %', xlabel=AREA_LABEL)
axes[0].set_ylabel('intra Beta cell (%)'); plt.tight_layout(); plt.show()
check('density', 'HDR thresholds equal the app (relative)', f'{worst_th:.1e}', worst_th < 1e-9)
check('density', 'density grid equals the app (relative to max)', f'{worst_z:.1e}', worst_z < 1e-9)
display(app_th)

# %%
summarize_checks('21 Plot card types')
