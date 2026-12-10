# %% [markdown]
# # 32 · Spatial tab: phenotype composition & enrichment card
#
# The card shows, for each cell type it lists, **one value per subject**: the mean over the subject's served
# objects of one object-level measure. It also shows a summary of those subject means per subject status: either
# the median with the IQR or the mean ± SEM. The card lists established cell types only. The *Region / Measure*
# control picks the object measure:
#
# | setting | object measure | source |
# |---|---|---|
# | Peri, baseline *Cohort* | enrichment z = (k − f·n) / √(f·n), with f the cohort share of the cell type | `enrich_z_*` in `islets.parquet` |
# | Peri, baseline *Own tissue* | the same z, with f the subject's share of the cell type among its tissue cells | `own_tissue_enrich_z()` at run time |
# | Intra | intra proportion | `prop_*` |
# | Peri proportion | proportion of the 0–20 µm band | `peri_prop_*` |
#
# Here k is the cell type's cells in the object's band and n is all the band's cells. The card has two
# plots: a bar chart (summary bar, interval, one point per subject) and a subjects × cell types heatmap. The bar
# chart's "fit 99 %" axis and the heatmap's colour limit (the 95th percentile of |value|) are display rules and
# are checked here as well.
#
# App reference: `export_spatial.R` drives `enrich_donor_values()`, `enrich_summary()`,
# `enrichment_axis_limits()` and `enrichment_color_limit()` through `shiny::testServer` with every listed
# phenotype checked.

# %%
import sys; sys.path.insert(0, '.')
from pubapp_common import *
import duckdb
from scipy import stats
REF = app_reference('spatial')
opts = pd.read_csv(REF / 'sp_phenotype_options.csv')
labs = pd.read_csv(REF / 'sp_enrich_labels.csv').label.tolist()
text = dict(pd.read_csv(REF / 'sp_phenotype_text.csv').values)
app_dv = pd.read_csv(REF / 'sp_enrich_donor_values.csv', dtype={'case_id': str})
app_es = pd.read_csv(REF / 'sp_enrich_summary.csv')
app_lim = pd.read_csv(REF / 'sp_enrich_limits.csv')
comp = read_parquet('summary/islets.parquet'); comp['case_id'] = comp['Case ID'].astype(str)
CD = str(DATA / 'spatial' / 'cell_distance.parquet')
print(f'{len(comp):,} served objects, {comp.case_id.nunique()} subjects; {len(opts)} cell-type options, {len(labs)} on the card')

# %% [markdown]
# ## 1. Which cell types the card lists
#
# The options are the `enrich_z_*` columns of `islets.parquet`. The app's display filter removes the
# catch-all labels (the labels it shows as "Unclassified"). The card then leaves out `NON_IMMUNE_LABELS`
# (Beta, Alpha, Delta, CHGA+ hormone-negative and "Exocrine").

# %%
NON_IMMUNE = ['Beta cell', 'Alpha cell', 'Delta cell', 'CHGA+ hormone-negative', 'Exocrine']
ez = [c for c in comp.columns if c.startswith('enrich_z_')]
safe2label = {s: l for s, l in zip(opts.safe, opts.label)}
stored = sorted(c[len('enrich_z_'):].replace('plus', '+').replace('_', ' ') for c in ez)
stored = [{'Macrophage LGALS3+': 'Macrophage_LGALS3+', 'Macrophage LGALS3-': 'Macrophage_LGALS3-'}.get(m, m) for m in stored]
HIDDEN = sorted(m for m in stored if not is_established([m])[0])
check('options', 'enrich_z_* labels that are not established types are all catch-alls', HIDDEN, set(HIDDEN) <= set(CATCH_ALL_LABELS))
mine = [m for m in stored if m not in HIDDEN]
check('options', 'options = enrich_z_* columns minus the catch-all labels', f'{len(mine)} vs {len(opts)}',
      sorted(mine) == sorted(opts.label))
check('options', 'every option is an established type', '', is_established(opts.label).all())
check('options', 'card cell types = options minus NON_IMMUNE_LABELS', f'{len(labs)}',
      sorted(set(opts.label) - set(NON_IMMUNE)) == sorted(labs))
note('options', 'NON_IMMUNE_LABELS entries that match no cell type', [l for l in NON_IMMUNE if l not in set(opts.label)])
note('options', 'card cell types that are exocrine or stromal (not immune)',
     [l for l in labs if l in ('Acinar cell', 'Ductal cell', 'Fibroblast', 'Stromal', 'Neural',
                               'Endothelium Blood Vessel', 'Endothelium Lymphatic')])
print('card cell types:', ', '.join(f'{l} ("{text.get(l, l)}")' for l in labs))

# %% [markdown]
# ## 2. The stored band enrichment z and its cohort baseline
#
# For each cell type, solving z = (k − f·n)/√(f·n) for f on every object recovers the f the build used.
# The check confirms it is one constant, then compares it with the cell type's share of (a) all analysed cells
# (intra + band + tissue) and (b) tissue cells only, both from `cell_distance.parquet`. For (a), the numerator is
# computed two ways: every cell carrying the label, and every cell except the Neural and Stromal cells whose
# subtype is "undetermined" (`identity_resolution` = broad_lineage_only; counts printed below). The band
# proportion `peri_prop_*` is checked against k / n.

# %%
cnt = duckdb.sql(f"select phenotype, cell_region, subtype_status, count(*) as n from '{CD}' group by 1, 2, 3").df()
N_ALL = cnt.n.sum()
f_all = cnt.groupby('phenotype').n.sum() / N_ALL
drop = cnt.phenotype.isin(['Neural', 'Stromal']) & (cnt.subtype_status == 'undetermined')
f_asg = cnt[~drop].groupby('phenotype').n.sum() / N_ALL
und = cnt[(cnt.subtype_status == 'undetermined') & is_established(cnt.phenotype)]
print('subtype-undetermined cells of established labels, by label and region')
display(und.groupby(['phenotype', 'cell_region']).n.sum().unstack(fill_value=0).rename(columns={'core': 'intra'}))
tis = cnt[cnt.cell_region == 'tissue'].groupby('phenotype').n.sum(); f_tis = tis / tis.sum()
n = comp.total_cells_peri.astype(float)
rows = []
for _, o in opts.iterrows():
    k = comp[o.peri_count].astype(float); z = comp[o.enrich].astype(float)
    ok = z.notna() & (n > 0)
    s = (-z + np.sqrt(z ** 2 + 4 * k)) / 2
    fimp = (s ** 2 / n)[ok]
    pp = np.nanmax(np.abs(comp[o.peri_prop] - k / n.replace(0, np.nan)))
    rows.append(dict(phenotype=o.label, f_implied_min=fimp.min(), f_implied_max=fimp.max(),
                     share_all_cells=f_all.get(o.label, 0), share_all_assigned=f_asg.get(o.label, 0), share_tissue_cells=f_tis.get(o.label, 0),
                     z_missing=int(z.isna().sum()), peri_prop_vs_k_over_n=pp))
F = pd.DataFrame(rows).set_index('phenotype')
F['rel_diff_vs_all'] = (F.f_implied_max - F.share_all_cells).abs() / F.share_all_cells
F['rel_diff_vs_assigned'] = (F.f_implied_max - F.share_all_assigned).abs() / F.share_all_assigned
display(F.round(6))
check('cohort z', 'one implied cohort share per cell type (max/min − 1 < 1e-9)', '',
      ((F.f_implied_max / F.f_implied_min - 1) < 1e-9).all())
check('cohort z', 'cohort share = label cells, less undetermined-subtype Neural/Stromal, / all analysed cells (intra + band + tissue)',
      f'max rel. Δ {F.rel_diff_vs_assigned.max():.1e}', (F.rel_diff_vs_assigned < 1e-6).all())
note('cohort z', 'labels whose cohort share differs from (all cells carrying the label) / all cells',
     F.index[F.rel_diff_vs_all > 1e-6].tolist())
note('cohort z', 'undetermined-subtype Neural + Stromal cells: in the denominator, in no label\'s numerator', int(cnt[drop].n.sum()))
check('cohort z', 'peri_prop_* = peri_count_* / total_cells_peri', f'max |Δ| {F.peri_prop_vs_k_over_n.max():.1e}',
      (F.peri_prop_vs_k_over_n < 1e-12).all())
note('cohort z', 'objects with no band cells (z undefined)', int((n == 0).sum()))
note('cohort z', 'baselines: cohort = share of ALL cells (incl. objects and bands); own tissue = share of the subject\'s TISSUE cells',
     'see table: share_all_cells vs share_tissue_cells')

fig, ax = plt.subplots(figsize=(7, 6))
ax.scatter(F.share_tissue_cells * 100, F.share_all_cells * 100, color=INK)
for p, r in F.iterrows():
    ax.annotate(p, (r.share_tissue_cells * 100, r.share_all_cells * 100), fontsize=7, xytext=(3, 2), textcoords='offset points')
lim = [1e-3, 100]; ax.plot(lim, lim, ls='--', color=MUTED)
ax.set(xscale='log', yscale='log', xlabel='share of tissue cells, cohort (%)', ylabel='share of all analysed cells (%) = stored cohort baseline',
       title='Cohort baseline of enrich_z_* vs the tissue share')
plt.tight_layout(); plt.show()

# %% [markdown]
# ## 3. Subject means, recomputed
#
# For each setting: the object measure (stored, or the own-tissue z computed here from `cell_distance.parquet`'s
# tissue cells per subject), then the mean over each subject's objects with a finite value.

# %%
dtis = duckdb.sql(f"select cast(case_id as varchar) as case_id, phenotype, count(*) as n from '{CD}' "
                  "where cell_region = 'tissue' group by 1, 2").df()
dtot = dtis.groupby('case_id').n.sum()
def own_z(label, count_col):
    share = (dtis[dtis.phenotype == label].groupby('case_id').n.sum() / dtot).reindex(dtot.index).fillna(0)
    e = comp.case_id.map(share).astype(float) * n
    z = (comp[count_col] - e) / np.sqrt(e)
    return z.where(np.isfinite(z))

SETTINGS = {'peri_cohort': 'enrich', 'peri_own': 'own', 'core_cohort': 'prop_core', 'peri_prop_cohort': 'peri_prop'}
mine = []
for st, kind in SETTINGS.items():
    for _, o in opts[opts.label.isin(labs)].iterrows():
        v = own_z(o.label, o.peri_count) if kind == 'own' else comp[o[kind]].astype(float)
        d = pd.DataFrame({'case_id': comp.case_id, 'donor_status': comp['Donor Status'], 'v': v})
        d = d[np.isfinite(d.v)]
        m = d.groupby(['case_id', 'donor_status']).v.mean().rename('value').reset_index()
        m['cell_type'] = o.label; m['setting'] = st; mine.append(m)
mine = pd.concat(mine)
J = mine.merge(app_dv, on=['setting', 'cell_type', 'case_id'], how='outer', suffixes=('', '_app'), indicator=True)
check('subject means', 'same (setting, cell type, subject) rows as the app', J._merge.value_counts().to_dict(), (J._merge == 'both').all())
for st in SETTINGS:
    d = J[J.setting == st]; dd = np.nanmax(np.abs(d.value - d.value_app))
    check('subject means', f'{st}: subject means = app', f'max |Δ| {dd:.1e}, {len(d)} rows', dd < 1e-9)
check('subject means', 'subject status = app', '', (J.donor_status == J.donor_status_app).all())
note('subject means', 'objects per subject (min / median / max)', comp.groupby('case_id').size().describe()[['min', '50%', 'max']].tolist())

# %% [markdown]
# ## 4. Summaries and display limits
#
# Median with the 25th–75th percentiles (linear interpolation, R type 7), or the mean ± SEM, of each status's
# subject means. Bar-chart limits: `plot_axis_upper` (99th percentile, applied to both tails; ≥ 20 values,
# max > 1.25 × q, limit 1.1 × q or 1.05 × the largest summary). Heatmap colour limit: the 95th percentile of the values (of
# |value| for the peri settings). Values beyond the limit are drawn at full colour.

# %%
def summary(g, stat):
    v = g.value.values
    if stat == 'Median':
        s = np.median(v); lo, hi = np.percentile(v, [25, 75])
    else:
        s = v.mean(); se = v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else 0; lo, hi = s - se, s + se
    return pd.Series(dict(z_summary=s, z_lo=lo, z_hi=hi, n=len(v)))
def axis_upper(v, keep):
    v = v[np.isfinite(v)]
    if len(v) < 20: return None
    q = np.quantile(v, .99)
    if q <= 0:
        nz = v[v > 0]
        if not len(nz): return None
        q = np.median(nz)
    if v.max() <= q * 1.25: return None
    lim = q * 1.1; keep = keep[np.isfinite(keep)]
    if len(keep): lim = max(lim, keep.max() * 1.05)
    return None if v.max() <= lim else lim
def axis_limits(v, keep):
    up, lo = axis_upper(v, keep), axis_upper(-v, -keep)
    if up is None and lo is None: return None, None
    fin = np.r_[v[np.isfinite(v)], keep[np.isfinite(keep)], 0]
    return (fin.min() if lo is None else -lo), (fin.max() if up is None else up)

SUM = {}
for st in SETTINGS:
    for stat in ('Median', 'Mean'):
        d = mine[mine.setting == st]
        s = d.groupby(['cell_type', 'donor_status']).apply(summary, stat, include_groups=False).reset_index()
        a = app_es[(app_es.setting == st) & (app_es.stat == stat)]
        m = s.merge(a, on=['cell_type', 'donor_status'], suffixes=('', '_app'))
        dd = max(np.nanmax(np.abs(m[c] - m[c + '_app'])) for c in ('z_summary', 'z_lo', 'z_hi'))
        check('summary', f'{st} · {stat}: summary and interval = app', f'{len(m)}/{len(a)} rows, max |Δ| {dd:.1e}',
              len(m) == len(a) == len(s) and dd < 1e-9 and (m.n == m.n_app).all())
        SUM[st, stat] = s
        lo, hi = axis_limits(d.value.values, s[['z_summary', 'z_lo', 'z_hi']].values.ravel())
        mat = d.pivot(index='case_id', columns='cell_type', values='value').values.ravel()
        mat = mat[np.isfinite(mat)]; mat = np.abs(mat) if st.startswith('peri_') and st != 'peri_prop_cohort' else mat
        cl = np.quantile(mat, .95)
        r = app_lim[(app_lim.setting == st) & (app_lim.stat == stat)].iloc[0]
        same = lambda x, y: (x is None and pd.isna(y)) or (x is not None and abs(x - y) < 1e-9)
        check('limits', f'{st} · {stat}: bar-chart axis limits = app', f'{lo} – {hi}', same(lo, r.axis_lower) and same(hi, r.axis_upper))
        check('limits', f'{st} · {stat}: heatmap colour limit and clipped count = app', f'{cl:.4g}, {(mat > cl).sum()} clipped',
              abs(cl - r.color_limit) < 1e-9 and (mat > cl).sum() == r.color_clipped)

# %% [markdown]
# The exporter calls `enrichment_color_limit(symmetric = region == "peri")`. The *Peri proportion* setting
# is not symmetric there (`region` = `peri_prop`), so its limit is the 95th percentile of the raw proportions.
# The check above reproduces that rule.

# %% [markdown]
# ## 5. The card's plots, redrawn
#
# Bar = median of subject means; whisker = IQR; points = subjects. One panel per setting.

# %%
check('card', 'every card cell type is an established type', sorted(set(np.array(labs)[~is_established(labs)])), is_established(labs).all())
fig, axes = plt.subplots(4, 1, figsize=(16, 17))
ylab = {'peri_cohort': 'band enrichment z (cohort)', 'peri_own': 'band enrichment z (own tissue)',
        'core_cohort': 'intra proportion', 'peri_prop_cohort': 'band (0–20 µm) proportion'}
for ax, st in zip(axes, SETTINGS):
    s = SUM[st, 'Median']; d = mine[mine.setting == st]
    for i, lab in enumerate(labs):
        for j, stat in enumerate(STATUSES):
            x = i + (j - 1) * .27
            r = s[(s.cell_type == lab) & (s.donor_status == stat)]
            if r.empty: continue
            r = r.iloc[0]
            ax.bar(x, r.z_summary, width=.25, color=STATUS_COLOR[stat], alpha=.55)
            ax.vlines(x, r.z_lo, r.z_hi, color=INK, lw=1)
            v = d[(d.cell_type == lab) & (d.donor_status == stat)].value
            ax.scatter(np.full(len(v), x), v, s=10, color=STATUS_COLOR[stat], edgecolor=INK, lw=.3, zorder=3)
    r = app_lim[(app_lim.setting == st) & (app_lim.stat == 'Median')].iloc[0]
    if pd.notna(r.axis_upper):
        pad = .03 * (r.axis_upper - r.axis_lower); ax.set_ylim(r.axis_lower - pad, r.axis_upper + pad)
        off = ((d.value > r.axis_upper) | (d.value < r.axis_lower)).sum()
        ax.set_title(f'{ylab[st]} — axis fitted to 99 % of subject values ({off} subject values off scale)', fontsize=10)
    else:
        ax.set_title(f'{ylab[st]} — every subject value on scale', fontsize=10)
    ax.axhline(0, color=MUTED, lw=.8)
    ax.set_xticks(range(len(labs)), [text.get(l, l) for l in labs], rotation=20, ha='right', fontsize=8)
    ax.set_ylabel(ylab[st])
from matplotlib.patches import Patch
axes[0].legend(handles=[Patch(color=STATUS_COLOR[s], alpha=.55, label=s) for s in STATUSES], ncol=3, fontsize=8, loc='upper left'); plt.tight_layout(); plt.show()

# %% [markdown]
# ### Heatmap: subjects × cell types (band enrichment z, cohort and own tissue)
#
# Colour limit = the app's 95th-percentile limit; values beyond it are outlined.

# %%
status_of = mine.groupby('case_id').donor_status.first()
fig, axes = plt.subplots(1, 2, figsize=(17, 8))
for ax, st in zip(axes, ('peri_cohort', 'peri_own')):
    d = mine[mine.setting == st]
    M = d.pivot(index='case_id', columns='cell_type', values='value')[labs]
    order = sorted(M.index, key=lambda c: (STATUSES.index(status_of[c]), float(c)))
    M = M.loc[order]
    lim = app_lim[(app_lim.setting == st) & (app_lim.stat == 'Median')].color_limit.iloc[0]
    im = ax.imshow(M.values, cmap='RdBu_r', vmin=-lim, vmax=lim, aspect='auto')
    for i, j in zip(*np.where(np.abs(M.values) > lim)):
        ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, fill=False, ec=INK, lw=1.2))
    ax.set_xticks(range(len(labs)), [text.get(l, l) for l in labs], rotation=40, ha='right', fontsize=8)
    ax.set_yticks(range(len(M)), [f'{c} ({status_of[c]})' for c in M.index], fontsize=8); ax.grid(False)
    plt.colorbar(im, ax=ax, shrink=.6, label=f'subject mean z (colour limit ±{lim:.3g})')
    ax.set_title(f'{ylab[st]}: {int((np.abs(M.values) > lim).sum())} cells beyond the limit (outlined)', fontsize=10)
plt.tight_layout(); plt.show()

# %% [markdown]
# ### Cohort vs own-tissue baseline, per subject
#
# The two z values for each subject and cell type. They differ by the baseline share only (all analysed cells of
# the cohort vs the subject's tissue cells).

# %%
W = mine[mine.setting.isin(['peri_cohort', 'peri_own'])].pivot_table(index=['case_id', 'donor_status', 'cell_type'],
                                                                     columns='setting', values='value').reset_index()
nc = 5; nr = int(np.ceil(len(labs) / nc))
fig, axes = plt.subplots(nr, nc, figsize=(3.4 * nc, 3.1 * nr)); axes = axes.ravel()
for ax, lab in zip(axes, labs):
    d = W[W.cell_type == lab]
    for s in STATUSES:
        e = d[d.donor_status == s]
        ax.scatter(e.peri_cohort, e.peri_own, color=STATUS_COLOR[s], marker=STATUS_MARKER[s], s=22, label=s)
    lo = np.nanmin(d[['peri_cohort', 'peri_own']].values); hi = np.nanmax(d[['peri_cohort', 'peri_own']].values)
    ax.plot([lo, hi], [lo, hi], ls='--', color=MUTED, lw=.8)
    ax.set_title(text.get(lab, lab), fontsize=9); ax.set_xlabel('z, cohort', fontsize=8); ax.set_ylabel('z, own tissue', fontsize=8)
for ax in axes[len(labs):]: ax.axis('off')
axes[0].legend(fontsize=7); plt.tight_layout(); plt.show()

# %% [markdown]
# ## 6. Status comparison on the subject means (Kruskal–Wallis)
#
# The card itself reports no test. This is the Kruskal–Wallis p across ND / Aab+ / T1D on the subject means, per
# setting and cell type, with BH adjustment within each setting. Statistics only.

# %%
from statsmodels.stats.multitest import multipletests
KW = {}
for st in SETTINGS:
    d = mine[mine.setting == st]; ps = {}
    for lab in labs:
        g = [d[(d.cell_type == lab) & (d.donor_status == s)].value.values for s in STATUSES]
        ps[lab] = stats.kruskal(*g).pvalue if all(len(x) for x in g) and np.unique(np.concatenate(g)).size > 1 else np.nan
    p = pd.Series(ps); KW[st, 'p'] = p
    KW[st, 'p_BH'] = pd.Series(multipletests(p.fillna(1), method='fdr_bh')[1], index=p.index).where(p.notna())
KW = pd.DataFrame(KW); display(KW.round(4))
for st in SETTINGS:
    note('status test', f'{st}: cell types with KW p < 0.05 / p_BH < 0.05',
         f"{KW.index[KW[(st, 'p')] < .05].tolist()} / {KW.index[KW[(st, 'p_BH')] < .05].tolist()}")

# %%
summarize_checks('32 · spatial enrichment')
