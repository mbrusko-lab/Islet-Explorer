# %% [markdown]
# # 33 · Spatial tab: distance profile card
#
# Every analysed cell has a signed distance to the border of the nearest endocrine object. The distance is
# negative inside the object. `signed_dist_islet` measures to the nearest **Islet**; `signed_dist` measures to the
# nearest Islet **or Cluster**. The *Distance to* control picks one; the default is the nearest Islet. The card has
# two views:
#
# * **Density**: the distance distribution of the chosen cells (all cells, one cell type or one marker's positive
#   cells), per subject status. Bins are 160 equal steps of a symmetric-log axis T(x) = sign(x)·log10(1 + |x|/25),
#   from lo = min(0.1st percentile of the chosen cells, −50 µm) to 200 µm. Each bin is smoothed with a Gaussian of
#   sd 5 µm in physical distance, reflected at lo and 200 µm, and divided by the bin's width in µm. With
#   *Proportion*, it is also divided by the status's total analysed cells.
# * **Composition**: in zero-anchored 5 µm bins from lo = min(max(0.5th percentile of the chosen cells, −100), −30)
#   to 200 µm, each chosen cell type's (or marker's) cells as a share of **all** the bin's cells, per status.
#
# The cell types offered are established cell types only; the "all cells" setting and the bin totals count
# every analysed cell, as in the app. Cells are pooled across subjects; there is no per-subject weighting. App reference: `export_spatial.R` drives
# `dist_profile_data()` (DuckDB backend) for the ten settings listed in `sp_dist_settings.csv`.

# %%
import sys; sys.path.insert(0, '.')
from pubapp_common import *
import duckdb
from scipy.stats import norm as gauss
REF = app_reference('spatial')
S = pd.read_csv(REF / 'sp_dist_settings.csv').set_index('id')
H = pd.read_csv(REF / 'sp_dist_hist.csv'); C = pd.read_csv(REF / 'sp_dist_comp.csv')
items = pd.read_csv(REF / 'sp_dist_items.csv')
text = dict(pd.read_csv(REF / 'sp_phenotype_text.csv').values)
CD = str(DATA / 'spatial' / 'cell_distance.parquet')
POS = [c for c in duckdb.sql(f"select * from '{CD}' limit 0").columns if c.endswith('_pos')]
cells = duckdb.sql(f"select donor_status, phenotype, cell_region, signed_dist, signed_dist_islet, {', '.join('"' + p + '"' for p in POS)} from '{CD}'").df()
print(f'{len(cells):,} cells; {len(POS)} marker flags; settings: {", ".join(S.index)}')
display(S[['ptype', 'mode', 'item', 'norm', 'dist_col', 'statuses', 'lo']])

# %% [markdown]
# ## 1. The choices offered
#
# *Phenotype* mode lists the data's cell labels, less `NON_IMMUNE_LABELS` (the four endocrine classes and
# "Exocrine") and the catch-all labels the app hides. *Marker* mode lists every `*_pos` flag.

# %%
HIDDEN = {l for l in set(cells.phenotype) if not is_established([l])[0]}
check('choices', 'data labels that are not established types are all catch-alls', sorted(HIDDEN), HIDDEN <= set(CATCH_ALL_LABELS))
NON_IMMUNE = {'Beta cell', 'Alpha cell', 'Delta cell', 'CHGA+ hormone-negative', 'Exocrine'}
mine_ph = sorted(set(cells.phenotype) - HIDDEN - NON_IMMUNE)
check('choices', 'cell-type choices = data labels − catch-alls − NON_IMMUNE_LABELS', f'{len(mine_ph)}',
      mine_ph == sorted(items[items['mode'] == 'phenotype'].item))
check('choices', 'every cell-type choice is an established type', '', is_established(items[items['mode'] == 'phenotype'].item).all())
check('choices', 'marker choices = every *_pos flag', f'{len(POS)}',
      sorted(p[:-4] for p in POS) == sorted(items[items['mode'] == 'marker'].item))
note('choices', 'cell-type choices that are exocrine (NON_IMMUNE_LABELS has "Exocrine", which matches no label)',
     [p for p in mine_ph if p in ('Acinar cell', 'Ductal cell')])

# %% [markdown]
# ## 2. The two distances
#
# Measurements of the two distance columns against each cell's region (intra = inside an object, stored as
# `core`; peri = the 0–20 µm band; tissue = the rest). Every object is an Islet or a Cluster, so the distance to the nearest Islet can only be
# greater than or equal to the distance to the nearest Islet or Cluster.

# %%
check('distances', 'both distances finite for every cell', '', np.isfinite(cells[['signed_dist', 'signed_dist_islet']]).all().all())
# The app's queries keep only cells whose chosen distance is finite (`isfinite(<distance>)`); so does every recount below.
nf = cells.assign(**{c: ~np.isfinite(cells[c]) for c in ('signed_dist', 'signed_dist_islet')}).groupby('cell_region')[['signed_dist', 'signed_dist_islet']].sum()
note('distances', 'cells without a finite distance, by region (signed_dist, signed_dist_islet)',
     {('intra' if r == 'core' else r): tuple(int(v) for v in nf.loc[r]) for r in nf.index})
d = cells.signed_dist_islet - cells.signed_dist
d = d[np.isfinite(d)]                                     # cells with both distances finite
note('distances', 'signed_dist_islet − signed_dist: share < 0 / = 0 / > 0',
     [round(float((d < -1e-9).mean()), 4), round(float((d.abs() <= 1e-9).mean()), 4), round(float((d > 1e-9).mean()), 4)])
R = cells.groupby('cell_region')[['signed_dist', 'signed_dist_islet']].describe(percentiles=[.01, .5, .99]).T
display(R.round(2).rename(columns={'core': 'intra'}))
REGION_NAME = {'core': 'intra', 'peri': 'peri', 'tissue': 'tissue'}
for reg, lo_, hi_ in (('core', -np.inf, 0), ('peri', 0, 20), ('tissue', 20, np.inf)):
    x = cells.loc[cells.cell_region == reg, 'signed_dist']
    note('distances', f'{REGION_NAME[reg]}: share of cells with signed_dist in [{lo_}, {hi_}]', round(float(((x >= lo_) & (x <= hi_)).mean()), 5))

fig, axes = plt.subplots(1, 2, figsize=(15, 4.5))
T = lambda x: np.sign(x) * np.log10(1 + np.abs(x) / 25)
ticks = np.array([-500, -200, -100, -50, -20, -10, 0, 10, 20, 50, 100, 200, 500, 1000])
for ax, col in zip(axes, ('signed_dist', 'signed_dist_islet')):
    for reg, c in (('core', '#CC6633'), ('peri', '#4477AA'), ('tissue', '#999999')):
        x = cells.loc[cells.cell_region == reg, col]
        ax.hist(T(x), bins=200, histtype='step', color=c, lw=1.4, label=f'{REGION_NAME[reg]} ({len(x):,})', log=True)
    ax.set_xticks(T(ticks), ticks); ax.axvline(0, color=INK, lw=.8); ax.axvline(T(20), color=INK, lw=.8, ls=':')
    ax.set(xlabel=f'{col} (µm, symmetric-log axis)', ylabel='cells (log)', title=col); ax.legend(fontsize=8)
plt.tight_layout(); plt.show()

# %% [markdown]
# ## 3. Density view, recomputed
#
# For each exported density setting: the denominators (every cell of each status with a finite distance), the range,
# the 160 binned counts, the raw density and the smoothed density.

# %%
C_ = 25.0; NB = 160; BW = 5.0; HI = 200.0
def subset(df, mode, item):
    if item == '__all__': return df
    if mode == 'marker': return df[df[item + '_pos'] == 1]
    return df[df.phenotype == item]
def density(sid):
    s = S.loc[sid]; sts = s.statuses.split('|')
    base = cells[cells.donor_status.isin(sts)].rename(columns={s.dist_col: 'd'})
    base = base[np.isfinite(base.d)]                      # the app's isfinite(<distance>) predicate
    tot = base.groupby('donor_status').size()
    sub = subset(base, s['mode'], s['item'])
    lo = min(np.quantile(sub.d, .001), -50.0)
    sub = sub[(sub.d >= lo) & (sub.d <= HI)]
    tlo, thi = T(lo), T(HI); dt = (thi - tlo) / NB
    binx = np.clip(np.floor((T(sub.d.values) - tlo) / dt), 0, NB - 1).astype(int)
    te = np.linspace(tlo, thi, NB + 1); edges = np.sign(te) * C_ * (10 ** np.abs(te) - 1); width = np.diff(edges)
    xc = te[:-1] + np.diff(te) / 2; real = np.sign(xc) * C_ * (10 ** np.abs(xc) - 1)
    km = lambda centers: np.diff(gauss.cdf(edges[:, None] - centers[None, :], scale=BW), axis=0)
    Wt = km(real) + km(2 * lo - real) + km(2 * HI - real)
    out = []
    for st in sts:
        cnt = np.bincount(binx[sub.donor_status.values == st], minlength=NB).astype(float)
        den = tot[st] if s.norm == 'prop' else 1.0
        out.append(pd.DataFrame(dict(donor_status=st, binx=np.arange(NB), n=cnt, x=xc, real_x=real,
                                     raw_dens=cnt / width / den, dens=Wt @ cnt / width / den, width=width)))
    return lo, pd.concat(out), sub.groupby('donor_status').size()

DENS = {}
for sid in S.index[S.ptype == 'density']:
    lo, mine, nby = density(sid); DENS[sid] = (lo, mine)
    app = H[H.id == sid]
    m = mine.merge(app, on=['donor_status', 'binx'], suffixes=('', '_app'), how='left')
    app_n = dict(kv.split('=') for kv in S.loc[sid, 'n_by_status'].split('|'))
    dn = int(np.abs(m.n - m.n_app.fillna(0)).sum())
    rel = lambda a, b: np.nanmax(np.abs(a - b) / np.maximum(np.abs(b), 1e-300))
    check('density', f'{sid}: lo = app', f'{lo:.6g} vs {S.loc[sid, "lo"]:.6g}', abs(lo - S.loc[sid, 'lo']) < 1e-6)
    check('density', f'{sid}: cells in range per status = app', dict(nby), all(int(app_n[k]) == v for k, v in nby.items()))
    check('density', f'{sid}: binned counts = app', f'{dn} cells in a different bin', dn == 0)
    check('density', f'{sid}: raw and smoothed density = app', f'max rel. Δ {max(rel(m.raw_dens, m.raw_dens_app), rel(m.dens, m.dens_app)):.1e}',
          max(rel(m.raw_dens, m.raw_dens_app), rel(m.dens, m.dens_app)) < 1e-8)
    mass = (mine.dens * mine.width).groupby(mine.donor_status).sum() / (mine.n.groupby(mine.donor_status).sum() /
                                                                    (cells[cells.donor_status.isin(mine.donor_status.unique()) & np.isfinite(cells[S.loc[sid, 'dist_col']])].groupby('donor_status').size() if S.loc[sid, 'norm'] == 'prop' else 1))
    note('density', f'{sid}: smoothed area / binned area per status (kernel mass kept inside the range)', mass.round(6).to_dict())

# %% [markdown]
# ### The density curves
#
# Smoothed density (line) over the raw per-bin density (steps), per setting. Dotted line: 20 µm. Distances are
# measured from cell centroids, so the raw counts are near zero in the bins around 0 µm; the 5 µm kernel spreads
# counts across that gap. With `signed_dist_islet`, band cells of Clusters lie at any distance from the nearest
# Islet (section 2), so the 20 µm line is the Islet band edge only.
# With *Count*, the y-axis is cells per µm; with *Proportion*, the share of the status's cells per µm.

# %%
sids = list(DENS)
fig, axes = plt.subplots(int(np.ceil(len(sids) / 2)), 2, figsize=(16, 3.8 * np.ceil(len(sids) / 2))); axes = axes.ravel()
for ax, sid in zip(axes, sids):
    lo, mine = DENS[sid]; s = S.loc[sid]
    for st, g in mine.groupby('donor_status'):
        ax.step(g.x, g.raw_dens, where='mid', color=STATUS_COLOR[st], alpha=.35, lw=.8)
        ax.plot(g.x, g.dens, color=STATUS_COLOR[st], lw=2, label=f'{st} ({int(g.n.sum()):,} cells)')
    tk = ticks[(ticks >= lo) & (ticks <= HI)]
    ax.set_xticks(T(tk), tk); ax.axvline(0, color=INK, lw=.8); ax.axvline(T(20), color=INK, lw=.8, ls=':')
    item = s['item'] if s['item'] != '__all__' else 'all cells'
    ax.set(title=f'{sid}: {item} ({s["mode"]}), {s.norm}, {s.dist_col}', xlabel='distance to border (µm)',
           ylabel='cells per µm' if s.norm == 'count' else 'share of status cells per µm')
    ax.title.set_fontsize(9); ax.legend(fontsize=7)
for ax in axes[len(sids):]: ax.axis('off')
plt.tight_layout(); plt.show()

# %% [markdown]
# ## 4. Composition view, recomputed

# %%
def composition(sid):
    s = S.loc[sid]; sts = s.statuses.split('|'); its = s['item'].split('|')
    base = cells[cells.donor_status.isin(sts)].rename(columns={s.dist_col: 'd'})
    base = base[np.isfinite(base.d)]                      # the app's isfinite(<distance>) predicate
    sel = pd.concat([subset(base, s['mode'], it) for it in its])
    sel = sel[~sel.index.duplicated()]
    lo = min(max(np.quantile(sel.d, .005), -100.0), -30.0)
    base = base[(base.d >= lo) & (base.d < HI)].copy()
    base['binx'] = np.floor(base.d / 5.0).astype(int)
    tot = base.groupby(['donor_status', 'binx']).size().rename('total')
    rows = []
    for it in its:
        c = subset(base, s['mode'], it).groupby(['donor_status', 'binx']).size().rename('n').reset_index()
        c['item'] = it; rows.append(c)
    out = pd.concat(rows).merge(tot.reset_index(), on=['donor_status', 'binx'])
    out['x'] = (out.binx + .5) * 5
    out['val'] = out.n / out.total if s.norm == 'prop' else out.n.astype(float)
    return lo, out, base

COMP = {}
for sid in S.index[S.ptype == 'composition']:
    lo, mine, base = composition(sid); COMP[sid] = (lo, mine, base)
    app = C[C.id == sid]
    m = mine.merge(app, on=['donor_status', 'binx', 'item'], how='outer', suffixes=('', '_app'), indicator=True)
    check('composition', f'{sid}: lo = app', f'{lo:.6g} vs {S.loc[sid, "lo"]:.6g}', abs(lo - S.loc[sid, 'lo']) < 1e-6)
    check('composition', f'{sid}: same (status, bin, item) rows', m._merge.value_counts().to_dict(), (m._merge == 'both').all())
    check('composition', f'{sid}: counts, bin totals and values = app',
          f'max |Δ| n {np.abs(m.n - m.n_app).max():.0f}, total {np.abs(m.total - m.total_app).max():.0f}, val {np.abs(m.val - m.val_app).max():.1e}',
          (m.n == m.n_app).all() and (m.total == m.total_app).all() and np.allclose(m.val, m.val_app, rtol=1e-12, atol=0))
lo, mine, base = COMP['comp_pheno_prop']
shown = mine.groupby(['donor_status', 'binx']).n.sum() / mine.groupby(['donor_status', 'binx']).total.first()
note('composition', 'comp_pheno_prop: share of each bin\'s cells that belongs to a listed cell type (min / median / max over bins)',
     [round(float(shown.min()), 3), round(float(shown.median()), 3), round(float(shown.max()), 3)])
un = base.phenotype.isin(HIDDEN).groupby([base.donor_status, base.binx]).mean()
note('composition', f'share of each bin\'s cells with a catch-all label ({", ".join(sorted(HIDDEN))}), not drawn: min / median / max',
     [round(float(un.min()), 3), round(float(un.median()), 3), round(float(un.max()), 3)])
note('composition', 'cells with a catch-all label in the composition range, all statuses', f'{int(base.phenotype.isin(HIDDEN).sum()):,}')

# %% [markdown]
# ### Composition by distance, one panel per cell type or marker
#
# The app stacks each 5 µm bin's shares; here every cell type (or marker) has its own panel and its own
# y-scale, with one step line per subject status, so small shares stay readable. Bins where a status has
# no cell of the item are drawn at 0. Denominator: all cells in the bin, as in the app. For the cell-type
# setting, one more panel shows what the app does not draw: endocrine cells (any endocrine label; outside the
# border, at positive distances, they measure proximity to other endocrine objects and are not a cell type).
# Solid line: the Islet border; dotted line: the 20 µm band edge.

# %%
for sid in ('comp_pheno_prop', 'comp_marker_prop'):
    lo, mine, base = COMP[sid]; its = S.loc[sid, 'item'].split('|')
    is_pheno = S.loc[sid, 'mode'] != 'marker'
    bins = base.groupby('donor_status').binx.unique()
    if is_pheno:
        check('composition', f'{sid}: every item drawn is an established type', '', is_established(its).all())
    panels = its + (['endocrine cells'] if is_pheno else [])
    fig, axes = panel_grid(len(panels), ncols=5, w=4.2, h=2.9)
    for ax, it in zip(axes, panels):
        for st in STATUSES:
            if st not in bins.index: continue
            g = mine[mine.donor_status == st]
            idx = np.sort(bins[st])
            bs = base[base.donor_status == st]
            if it == 'endocrine cells':
                v = bs.phenotype.isin(ENDOCRINE_LABELS).groupby(bs.binx).mean().reindex(idx)
            else:
                v = g[g.item == it].set_index('binx').val.reindex(idx, fill_value=0)
            ax.step((idx + .5) * 5, 100 * v.to_numpy(), where='mid', color=STATUS_COLOR[st], lw=1.4)
        ax.axvline(0, color=INK, lw=.8); ax.axvline(20, color=INK, ls=':', lw=.8)
        ax.set_xlim(lo, HI); ax.set_ylim(bottom=0)
        ax.set_title(text.get(it, it) if is_pheno else it, fontsize=10)
        if it == 'endocrine cells':
            ax.set_xlim(0, HI); ax.relim(); ax.autoscale_view(scaley=True)
            out = 100 * base[(base.binx >= 0)].phenotype.isin(ENDOCRINE_LABELS).groupby([base.donor_status, base.binx]).mean()
            ax.set_ylim(0, 1.1 * out.max())
            ax.set_title('endocrine cells outside the border (0–200 µm):\nproximity to other endocrine objects, not a cell type', fontsize=8.5)
    for ax in axes[::5]: ax.set_ylabel('% of the bin\'s cells' if is_pheno else '% of the bin\'s cells positive')
    for ax in axes[-5:]: ax.set_xlabel('distance to nearest Islet border (µm)')
    status_legend(fig)
    fig.suptitle(f'{sid}: ' + ('cell-type composition by 5 µm bin' if is_pheno else 'marker-positive shares by 5 µm bin (a cell can be positive for several)')
                 + ' — each panel on its own scale', x=.01, ha='left', fontsize=11)
    plt.tight_layout(rect=(0, 0, 1, .96)); plt.show()

# %% [markdown]
# ## 5. Distance choice: nearest Islet vs nearest Islet or Cluster
#
# The same CD8a T-cell density under the two distance columns (settings `dens_cd8_prop` and
# `dens_cd8_prop_anyobj`).

# %%
fig, axes = plt.subplots(1, 3, figsize=(17, 4), sharey=True)
for ax, st in zip(axes, STATUSES):
    for sid, ls in (('dens_cd8_prop', '-'), ('dens_cd8_prop_anyobj', '--')):
        lo, mine = DENS[sid]; g = mine[mine.donor_status == st]
        ax.plot(g.x, g.dens, ls=ls, color=STATUS_COLOR[st], lw=1.8,
                label=f'{S.loc[sid, "dist_col"]}: {int(g.n.sum()):,} cells in range')
    tk = ticks[(ticks >= -50) & (ticks <= HI)]; ax.set_xticks(T(tk), tk)
    ax.axvline(0, color=INK, lw=.8); ax.axvline(T(20), color=INK, ls=':', lw=.8)
    ax.set(title=st, xlabel='distance to border (µm)'); ax.legend(fontsize=7)
axes[0].set_ylabel('share of status cells per µm'); plt.tight_layout(); plt.show()

# %%
summarize_checks('33 · spatial distance profile')
